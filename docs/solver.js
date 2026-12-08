// Cutting stock solver: Gilmore–Gomory column generation + integer master (price-and-branch).
// Works in browser and node. `highs` is an initialised highs-js instance.
const SCALE = 10; // work in 0.1 mm units

function boundedKnapsack(values, weights, bounds, cap) {
  // 0/1 knapsack over binary-split copies; returns {value, counts}
  const split = [];
  for (let i = 0; i < values.length; i++) {
    let b = bounds[i], k = 1;
    if (values[i] <= 1e-12 || weights[i] > cap) continue;
    while (b > 0) {
      const t = Math.min(k, b);
      split.push([i, t, values[i] * t, weights[i] * t]);
      b -= t; k *= 2;
    }
  }
  const best = new Float64Array(cap + 1);
  const take = split.map(() => new Uint8Array(cap + 1));
  split.forEach(([, , v, w], n) => {
    if (w > cap) return;
    for (let c = cap; c >= w; c--) {
      const cand = best[c - w] + v;
      if (cand > best[c] + 1e-12) { best[c] = cand; take[n][c] = 1; }
    }
  });
  const counts = new Array(values.length).fill(0);
  let c = cap;
  for (let n = split.length - 1; n >= 0; n--) {
    if (take[n][c]) { counts[split[n][0]] += split[n][1]; c -= split[n][3]; }
  }
  return { value: best[cap], counts };
}

function gcd(a, b) { a = Math.abs(a); b = Math.abs(b); while (b) [a, b] = [b, a % b]; return a; }

export function solveCuttingStock(highs, input) {
  const t0 = performance.now();
  const { kerf = 0, trim = 0, objective = 'cost' } = input;

  // merge duplicate piece lengths
  const pieceMap = new Map();
  for (const p of input.pieces) {
    const key = Math.round(p.length * SCALE);
    if (!pieceMap.has(key)) pieceMap.set(key, { length: p.length, qty: 0, labels: [] });
    const e = pieceMap.get(key);
    e.qty += p.qty;
    for (let k = 0; k < p.qty; k++) e.labels.push(p.label || '');
  }
  const items = [...pieceMap.values()].sort((a, b) => b.length - a.length);
  const stock = input.stock.map((s, idx) => ({ ...s, idx }));

  if (!items.length) throw new Error('Add at least one piece to cut.');
  if (!stock.length) throw new Error('Add at least one stock length.');
  if (objective === 'cost' && stock.some(s => !(s.price > 0)))
    throw new Error('Every stock length needs a price to minimise cost.');

  const capOf = s => Math.floor((s.length - trim + kerf) * SCALE + 1e-9);
  const w = items.map(it => Math.ceil((it.length + kerf) * SCALE - 1e-9));
  const tooLong = items.filter((it, i) => !stock.some(s => w[i] <= capOf(s)));
  if (tooLong.length)
    throw new Error(`No stock is long enough for: ${tooLong.map(t => t.length + ' mm').join(', ')}`);

  const costOf = s => objective === 'cost' ? s.price : objective === 'length' ? s.length : 1;
  const d = items.map(it => it.qty);
  const m = items.length;
  const bigM = Math.max(...stock.map(costOf)) * (d.reduce((a, b) => a + b, 0) + 1) * 10;

  const cols = [], seen = new Set();
  const addCol = (si, a) => {
    const key = si + ':' + a.join(',');
    if (seen.has(key) || a.every(v => v === 0)) return false;
    seen.add(key); cols.push({ si, a }); return true;
  };
  // seed: homogeneous + first-fit-decreasing patterns per stock length
  stock.forEach((s, si) => {
    const cap = capOf(s);
    items.forEach((_, i) => {
      const a = new Array(m).fill(0);
      a[i] = Math.min(d[i], Math.floor(cap / w[i]));
      addCol(si, a);
    });
    const left = [...d];
    for (let guard = 0; guard < 1000 && left.some(v => v > 0); guard++) {
      let rem = cap; const a = new Array(m).fill(0);
      for (let i = 0; i < m; i++) while (left[i] > 0 && w[i] <= rem) { a[i]++; left[i]--; rem -= w[i]; }
      if (!addCol(si, a) && a.every(v => v === 0)) break;
    }
  });

  const fmt = x => (Math.round(x * 1e6) / 1e6).toString();
  const buildLP = integer => {
    let obj = 'Minimize\n obj:';
    cols.forEach((c, j) => { obj += ` + ${fmt(costOf(stock[c.si]))} x${j}`; });
    for (let i = 0; i < m; i++) obj += ` + ${fmt(bigM)} u${i}`;
    let st = '\nSubject To\n';
    for (let i = 0; i < m; i++) {
      let row = ` d${i}: u${i}`;
      cols.forEach((c, j) => { if (c.a[i]) row += ` + ${c.a[i]} x${j}`; });
      st += row + ` >= ${d[i]}\n`;
    }
    const limited = [];
    stock.forEach((s, si) => {
      if (s.qty == null) return;
      const js = cols.map((c, j) => c.si === si ? j : -1).filter(j => j >= 0);
      if (!js.length) return;
      limited.push(si);
      st += ` a${si}: ${js.map(j => `x${j}`).join(' + ')} <= ${s.qty}\n`;
    });
    let tail = '';
    if (integer) tail = '\nGeneral\n ' + cols.map((_, j) => `x${j}`).join(' ') + ' ' + items.map((_, i) => `u${i}`).join(' ') + '\n';
    return { lp: obj + st + tail + 'End\n', limited };
  };

  // ---- column generation on the LP relaxation ----
  let lpObj = null, iters = 0, pi = [], mu = {};
  for (; iters < 500; iters++) {
    const { lp, limited } = buildLP(false);
    const r = highs.solve(lp, { output_flag: false });
    if (r.Status !== 'Optimal') throw new Error('LP solve failed: ' + r.Status);
    lpObj = r.ObjectiveValue;
    pi = r.Rows.slice(0, m).map(row => Math.max(0, row.Dual));
    mu = {};
    limited.forEach((si, k) => { mu[si] = Math.min(0, r.Rows[m + k].Dual); });
    let added = 0;
    stock.forEach((s, si) => {
      const { value, counts } = boundedKnapsack(pi, w, d, capOf(s));
      const reduced = costOf(s) - (mu[si] || 0) - value;
      if (reduced < -1e-7 * Math.max(1, costOf(s)) && addCol(si, counts)) added++;
    });
    if (!added) break;
  }

  // lattice step of the objective (e.g. prices in 50c steps) for the optimality certificate
  const unit = objective === 'cost' ? 100 : objective === 'length' ? SCALE : 1;
  const g = stock.map(s => Math.round(costOf(s) * unit)).reduce(gcd, 0) / unit;
  let bound = Math.ceil(lpObj / g - 1e-6) * g;

  // Tighter bound: the objective must be a sum of actual board costs whose total capacity holds
  // every piece. DP over objective value (in steps of g) of the max capacity reachable.
  const strengthen = upTo => {
    const steps = Math.round(upTo / g);
    if (steps > 4e6) return;
    const need = w.reduce((t, wi, i) => t + wi * d[i], 0);
    const best = new Float64Array(steps + 1).fill(-1); best[0] = 0;
    stock.forEach(s => {
      const v = Math.round(costOf(s) / g), cap = capOf(s);
      if (v <= 0) return;
      let n = s.qty == null ? Infinity : s.qty;
      if (n === Infinity) {
        for (let c = v; c <= steps; c++) if (best[c - v] >= 0 && best[c - v] + cap > best[c]) best[c] = best[c - v] + cap;
      } else {
        for (let k = 1; n > 0; k *= 2) {
          const t = Math.min(k, n); n -= t;
          for (let c = steps; c >= v * t; c--) if (best[c - v * t] >= 0 && best[c - v * t] + cap * t > best[c]) best[c] = best[c - v * t] + cap * t;
        }
      }
    });
    for (let c = Math.ceil(lpObj / g - 1e-6); c <= steps; c++) if (best[c] >= need) { bound = Math.max(bound, c * g); return; }
    bound = Math.max(bound, (steps + 1) * g);
  };

  // ---- integer master over generated patterns ----
  const solveMIP = () => {
    const r = highs.solve(buildLP(true).lp, { output_flag: false, time_limit: input.timeLimit ?? 8, mip_rel_gap: 0 });
    if (!['Optimal', 'Time limit reached'].includes(r.Status) || !r.Columns.x0)
      throw new Error('Integer solve failed: ' + r.Status);
    return r;
  };
  const mipObj = r => cols.reduce((t, c, j) => t + costOf(stock[c.si]) * Math.round(r.Columns['x' + j].Primal), 0)
    + items.reduce((t, _, i) => t + bigM * Math.round(r.Columns['u' + i]?.Primal || 0), 0);
  let r = solveMIP();
  if (mipObj(r) < bigM) strengthen(mipObj(r));
  let proven = r.Status === 'Optimal' && mipObj(r) <= bound + 1e-6, method = 'column generation';

  // ---- close the gap exactly: a strictly better plan can only use patterns whose
  // LP reduced cost is below (incumbent - step - LP bound). Enumerate all of them. ----
  if (!proven && r.Status === 'Optimal') {
    // only patterns that could appear in a plan strictly better than the incumbent
    const prevObj = mipObj(r), prevCols = cols.length;
    const thr = prevObj - g - lpObj + 1e-7;
    // budget: beyond this many candidates (or this long) the exact step is skipped and the
    // plan is reported with its gap instead of proven
    const LIMIT = input.enumLimit ?? 6000, deadline = performance.now() + (input.enumMs ?? 2000);
    let found = 0, truncated = false, nodes = 0;
    const maxRatio = new Array(m + 1).fill(0);
    for (let i = m - 1; i >= 0; i--) maxRatio[i] = Math.max(maxRatio[i + 1], pi[i] / w[i]);
    stock.forEach((s, si) => {
      const base = costOf(s) - (mu[si] || 0), cap = capOf(s), a = new Array(m).fill(0);
      const rec = (i, rem, val) => {
        if (truncated || base - (val + rem * maxRatio[i]) >= thr) return;
        if ((++nodes & 4095) === 0 && performance.now() > deadline) { truncated = true; return; }
        if (i === m) {
          for (let j = 0; j < m; j++) if (a[j] < d[j] && w[j] <= rem) return; // not maximal
          if (addCol(si, [...a]) && ++found > LIMIT) truncated = true;
          return;
        }
        for (let c = Math.min(d[i], Math.floor(rem / w[i])); c >= 0; c--) {
          a[i] = c; rec(i + 1, rem - c * w[i], val + c * pi[i]);
        }
        a[i] = 0;
      };
      rec(0, cap, 0);
    });
    const r2 = truncated ? null : solveMIP();
    if (r2 && r2.Status === 'Optimal') {
      r = r2; proven = true;
      method = `column generation + exact gap closure (${found} extra patterns)`;
    } else if (r2 && mipObj(r2) < prevObj - 1e-9) {
      r = r2; // better plan found, but the solver ran out of time before proving it
      method = 'column generation + partial gap closure (time limit)';
    } else {
      cols.length = prevCols; // drop the candidates so the earlier solution still lines up
      method = truncated
        ? 'column generation (gap closure skipped: too many candidate patterns)'
        : 'column generation (gap closure ran out of time)';
    }
  }
  const shortfall = items.map((_, i) => Math.round(r.Columns['u' + i]?.Primal || 0));
  if (shortfall.some(v => v > 0)) {
    const missing = items.map((it, i) => shortfall[i] ? `${shortfall[i]} × ${it.length} mm` : '').filter(Boolean);
    throw new Error(`Not enough stock available. Short: ${missing.join(', ')}`);
  }

  // expand into individual boards, trimming any over-production
  const surplus = items.map((_, i) => -d[i]);
  const boards = [];
  cols.forEach((c, j) => {
    const n = Math.round(r.Columns['x' + j].Primal);
    for (let k = 0; k < n; k++) { boards.push({ si: c.si, a: [...c.a] }); c.a.forEach((v, i) => surplus[i] += v); }
  });
  for (const b of boards) for (let i = 0; i < m; i++) while (surplus[i] > 0 && b.a[i] > 0) { b.a[i]--; surplus[i]--; }
  const labelQueues = items.map(it => [...it.labels]);
  const used = boards.filter(b => b.a.some(v => v > 0)).map(b => {
    const s = stock[b.si];
    const cuts = [];
    b.a.forEach((v, i) => { for (let k = 0; k < v; k++) cuts.push({ length: items[i].length, label: labelQueues[i].shift() || '' }); });
    cuts.sort((x, y) => y.length - x.length);
    // what's left after the last piece; separating it costs one more kerf
    const rem = s.length - trim - cuts.reduce((t, c) => t + c.length, 0) - (cuts.length - 1) * kerf;
    return { stock: s, cuts, offcut: Math.max(0, rem - kerf) };
  });

  const intObj = used.reduce((t, b) => t + costOf(b.stock), 0);
  proven = proven || intObj <= bound + 1e-6;

  const demand = items.reduce((t, it) => t + it.length * it.qty, 0);
  const timber = used.reduce((t, b) => t + b.stock.length, 0);
  return {
    boards: used,
    totals: {
      boards: used.length, timber, demand,
      cost: stock.every(s => s.price > 0) ? used.reduce((t, b) => t + b.stock.price, 0) : null,
      waste: timber - demand,
      offcut: used.reduce((t, b) => t + b.offcut, 0),
    },
    objective, intObj, lpBound: lpObj, bound,
    proven, method,
    patterns: cols.length, iterations: iters + 1,
    ms: performance.now() - t0,
  };
}
