// Runs the solver off the main thread so typing never freezes.
// Messages in:  { id, input }         Messages out: { type: 'ready' } | { type: 'fatal', error }
//                                                   | { id, r } | { id, error }
import Highs from 'https://cdn.jsdelivr.net/npm/highs@1.16.0/build/highs.mjs';
import { solveCuttingStock } from './solver.js';

const ready = Highs();
ready.then(() => self.postMessage({ type: 'ready' }), e => self.postMessage({ type: 'fatal', error: String(e) }));

self.onmessage = async ({ data: { id, input } }) => {
  let highs;
  try { highs = await ready; } catch { return; } // already reported as fatal
  try { self.postMessage({ id, r: solveCuttingStock(highs, input) }); }
  catch (err) { self.postMessage({ id, error: err.message }); }
};
