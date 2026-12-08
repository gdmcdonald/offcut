# Offcut 🪚

A 1D stock cutting optimiser for timber, pipe and bar. Enter the pieces you need and the stock lengths you can buy (with prices and optional quantity limits). Offcut finds the cheapest, least-timber or fewest-board cutting plan and proves it optimal. Everything runs in your browser.

![Offcut.jpeg](Offcut.jpeg)

- `index.html`: the interface (Pico.css pumpkin theme). Loads Pico from jsdelivr.
- `worker.js`: runs the solver in a background thread. It loads HiGHS 1.16.0 (WebAssembly) from jsdelivr.
- `solver.js`: the solver. It takes an initialised highs-js instance and has no other dependencies.

The plan re-solves 400 ms after you stop typing. If you change something while a solve is still running, that solve is cancelled and the newest input is used.

## Links to a problem

The address bar always holds the current problem, so any URL opens straight to its plan. **Share this cutting pattern** copies it.

```
?pieces=1800x4:bed+side,1164x4:bed+end,400x4&stock=2400@12,3600@18x5&kerf=3&trim=0&opt=cost
```

| Parameter | Format | Example |
|---|---|---|
| `pieces` | `length[xQty][:label]`, comma-separated | `1800x4:bed+side,400x4` |
| `stock` | `length[@price][xQty]`, comma-separated; no `xQty` = unlimited | `2400@12,3600@18x5` |
| `kerf` | saw kerf, mm | `3` |
| `trim` | end trim per board, mm | `0` |
| `opt` | `cost`, `timber` or `boards` | `cost` |

Lengths are in mm. Spaces in labels can be `+` or `%20`; a comma inside a label must be `%2C`. Any parameter you leave out takes its value from the built-in example. A link takes precedence over inputs remembered in the browser. Items that can't be read are skipped, with a message saying which ones.

## Publishing on GitHub Pages

1. Put `index.html`, `worker.js` and `solver.js` at the repo root or in `docs/`.
2. Settings → Pages → Deploy from a branch → choose that branch and folder.
3. Analytics: in `index.html`, replace `MYCODE` in the GoatCounter `<script>` tag with your GoatCounter site code.

ES modules don't load from `file://`, so test locally with a server:

```
python3 -m http.server 8000   # then open http://localhost:8000
```

## Method

1. Identical piece lengths are merged, so the model scales with distinct lengths, not piece count.
2. **Column generation** (Gilmore & Gomory, *Operations Research* 9(6), 1961, doi:10.1287/opre.9.6.849): an LP over cutting patterns. A bounded-knapsack DP (0.1 mm resolution) adds the pattern with the most negative reduced cost per stock length until none remain. Stock availability limits are rows whose duals feed the pricing.
3. **Integer master** over the generated patterns (HiGHS MIP, demand as ≥ rows; over-production is trimmed afterwards).
4. **Optimality proof**:
   - The LP value is rounded up to the next total that an actual mix of boards can reach and that has enough capacity for every piece. A DP over board costs gives this.
   - If the plan still isn't proven, every pattern with LP reduced cost below (incumbent − step − LP bound) is enumerated, and the MIP is re-solved. A better plan could only use those patterns, so the result is proven optimal. This step stops after 6,000 candidate patterns or 2 s. If it hits either limit, the page shows the best plan with its gap to the lower bound instead.

Kerf rule: `sum(pieces) + (n−1)·kerf + end trim ≤ stock length`.
