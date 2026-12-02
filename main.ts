// Nonogram solver: exact line solving (forward/backward DP over block placements),
// single-cell probing, and depth-first search branching on a whole line's placements.
// Written from scratch. Deterministic: fixed iteration order, budgets counted in
// line solves / search nodes, no clock, no randomness, no environment-based decisions.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const UNKNOWN = 0;
const FILLED = 1;
const EMPTY = 2;
const STUCK = 0;
const SOLVED = 1;
const CONTRA = 2;
const BUDGET = 3;

// ---------------------------------------------------------------------------
// Line solver: exact forced-cell computation for one line against its clue.
// Uses boolean forward/backward DP (never enumerates placements), so it stays
// fast even when a 70-cell line has astronomically many placements.
// ---------------------------------------------------------------------------
class LineSolver {
  constructor(maxL, maxK) {
    this.maxL = maxL;
    this.maxK = maxK;
    this.fwd = new Uint8Array((maxK + 1) * (maxL + 1));
    this.bwd = new Uint8Array((maxK + 1) * (maxL + 2));
    this.fwdC = new Float64Array((maxK + 1) * (maxL + 1));
    this.filledBefore = new Int32Array(maxL + 1);
    this.emptyBefore = new Int32Array(maxL + 1);
    this.canEmpty = new Uint8Array(maxL);
    this.diff = new Int32Array(maxL + 1);
    this.out = new Int8Array(maxL);
  }

  prefix(line, L) {
    const fb = this.filledBefore;
    const eb = this.emptyBefore;
    fb[0] = 0;
    eb[0] = 0;
    for (let i = 0; i < L; i++) {
      fb[i + 1] = fb[i] + (line[i] === FILLED ? 1 : 0);
      eb[i + 1] = eb[i] + (line[i] === EMPTY ? 1 : 0);
    }
  }

  // Computes this.out[0..L): the cells every placement consistent with the
  // current line agrees on (UNKNOWN where placements disagree).
  // Returns false when no placement fits (contradiction).
  solveLineInto(line, clue) {
    const L = line.length;
    const k = clue.length;
    const fb = this.filledBefore;
    const eb = this.emptyBefore;
    this.prefix(line, L);
    const W1 = L + 1;
    const W2 = L + 2;
    const fwd = this.fwd;
    const bwd = this.bwd;
    for (let i = 0; i <= L; i++) fwd[i] = fb[i] === 0 ? 1 : 0;
    for (let j = 1; j <= k; j++) {
      const len = clue[j - 1];
      const base = j * W1;
      const prev = (j - 1) * W1;
      fwd[base] = 0; // no block fits in zero cells (buffers are reused)
      for (let i = 1; i <= L; i++) {
        let ok = 0;
        if (line[i - 1] !== FILLED && fwd[base + i - 1]) {
          ok = 1;
        } else {
          const s = i - len;
          if (s >= 0 && eb[i] - eb[s] === 0) {
            if (j === 1) {
              if (fwd[s]) ok = 1;
            } else if (s >= 1 && line[s - 1] !== FILLED && fwd[prev + s - 1]) {
              ok = 1;
            }
          }
        }
        fwd[base + i] = ok;
      }
    }
    if (!fwd[k * W1 + L]) return false;
    for (let i = 0; i <= L; i++) bwd[k * W2 + i] = fb[L] - fb[i] === 0 ? 1 : 0;
    for (let j = k - 1; j >= 0; j--) {
      const len = clue[j];
      const base = j * W2;
      const next = (j + 1) * W2;
      bwd[base + L] = 0; // blocks cannot fit in an empty suffix (reused buffers)
      for (let i = L - 1; i >= 0; i--) {
        let ok = 0;
        if (line[i] !== FILLED && bwd[base + i + 1]) {
          ok = 1;
        } else {
          const e = i + len;
          if (e <= L && eb[e] - eb[i] === 0) {
            if (j === k - 1) {
              if (bwd[k * W2 + e]) ok = 1;
            } else if (e < L && line[e] !== FILLED && bwd[next + e + 1]) {
              ok = 1;
            }
          }
        }
        bwd[base + i] = ok;
      }
    }
    const ce = this.canEmpty;
    for (let c = 0; c < L; c++) {
      let e = 0;
      for (let j = 0; j <= k; j++) {
        if (fwd[j * W1 + c] && bwd[j * W2 + c + 1]) {
          e = 1;
          break;
        }
      }
      ce[c] = e;
    }
    const diff = this.diff;
    for (let i = 0; i <= L; i++) diff[i] = 0;
    for (let j = 0; j < k; j++) {
      const len = clue[j];
      for (let s = 0; s + len <= L; s++) {
        if (eb[s + len] - eb[s] !== 0) continue;
        let left;
        if (j === 0) left = fwd[s];
        else left = s >= 1 && line[s - 1] !== FILLED && fwd[j * W1 + s - 1] ? 1 : 0;
        if (!left) continue;
        const e = s + len;
        let right;
        if (j === k - 1) right = bwd[k * W2 + e];
        else right = e < L && line[e] !== FILLED && bwd[(j + 1) * W2 + e + 1] ? 1 : 0;
        if (!right) continue;
        diff[s]++;
        diff[e]--;
      }
    }
    const out = this.out;
    let run = 0;
    for (let c = 0; c < L; c++) {
      run += diff[c];
      if (line[c] !== UNKNOWN) {
        out[c] = line[c];
        continue;
      }
      const f = run > 0;
      const e = ce[c] === 1;
      if (!f && !e) return false;
      out[c] = f && e ? UNKNOWN : f ? FILLED : EMPTY;
    }
    return true;
  }

  // Number of placements consistent with the line, capped at cap.
  countPlacements(line, clue, cap) {
    const L = line.length;
    const k = clue.length;
    const fb = this.filledBefore;
    const eb = this.emptyBefore;
    this.prefix(line, L);
    const W1 = L + 1;
    const fc = this.fwdC;
    for (let i = 0; i <= L; i++) fc[i] = fb[i] === 0 ? 1 : 0;
    for (let j = 1; j <= k; j++) {
      const len = clue[j - 1];
      const base = j * W1;
      const prev = (j - 1) * W1;
      fc[base] = 0; // reused buffers: no block fits in zero cells
      for (let i = 1; i <= L; i++) {
        let v = 0;
        if (line[i - 1] !== FILLED) v += fc[base + i - 1];
        const s = i - len;
        if (s >= 0 && eb[i] - eb[s] === 0) {
          if (j === 1) v += fc[s];
          else if (s >= 1 && line[s - 1] !== FILLED) v += fc[prev + s - 1];
        }
        fc[base + i] = v > cap ? cap : v;
      }
    }
    return fc[k * W1 + L];
  }

  // Enumerates up to maxN placements (each a full line pattern: FILLED in
  // blocks, EMPTY elsewhere), in order of increasing block starts.
  // Returns the patterns plus a flag when more than maxN exist.
  enumPlacements(line, clue, maxN) {
    const L = line.length;
    const k = clue.length;
    const fb = this.filledBefore;
    const eb = this.emptyBefore;
    this.prefix(line, L);
    const rem = new Int32Array(k + 1);
    for (let j = k - 1; j >= 0; j--) rem[j] = rem[j + 1] + clue[j] + (j + 1 < k ? 1 : 0);
    const pats = [];
    const starts = new Int32Array(k);
    let overflow = false;
    const rec = (j, pos) => {
      if (overflow || pats.length >= maxN) {
        if (pats.length >= maxN) overflow = true;
        return;
      }
      if (j === k) {
        if (fb[L] - fb[pos - 1] === 0 || k === 0) {
          const pat = new Int8Array(L).fill(EMPTY);
          for (let b = 0; b < k; b++) {
            for (let t = 0; t < clue[b]; t++) pat[starts[b] + t] = FILLED;
          }
          pats.push(pat);
        }
        return;
      }
      const len = clue[j];
      const lastS = L - rem[j];
      for (let s = pos; s <= lastS; s++) {
        if (j === 0) {
          if (fb[s] !== 0) continue;
        } else if (fb[s] - fb[pos - 1] !== 0) {
          continue;
        }
        const e = s + len;
        if (eb[e] - eb[s] !== 0) continue;
        starts[j] = s;
        if (j === k - 1) {
          if (fb[L] - fb[e] !== 0) continue;
          const pat = new Int8Array(L).fill(EMPTY);
          for (let b = 0; b < k; b++) {
            for (let t = 0; t < clue[b]; t++) pat[starts[b] + t] = FILLED;
          }
          pats.push(pat);
          if (pats.length >= maxN) {
            overflow = true;
            return;
          }
        } else {
          rec(j + 1, e + 1);
          if (overflow) return;
        }
      }
    };
    rec(0, 0);
    return { pats, overflow };
  }
}

// Whether a fully known line matches its clue.
function lineMatches(line, clue) {
  let bi = 0;
  let run = 0;
  for (let i = 0; i < line.length; i++) {
    if (line[i] === FILLED) run++;
    else if (run > 0) {
      if (bi >= clue.length || clue[bi] !== run) return false;
      bi++;
      run = 0;
    }
  }
  if (run > 0) {
    if (bi >= clue.length || clue[bi] !== run) return false;
    bi++;
  }
  return bi === clue.length;
}

// Work budget for one puzzle, by its larger side.
function puzzleBudget(W, H) {
  const side = Math.max(W, H);
  if (side <= 30) return 30000;
  if (side <= 50) return 400000;
  return 40000;
}

function solvePuzzle(W, H, rows, cols) {
  const N = W * H;
  let grid = new Int8Array(N);
  const maxK = Math.max(0, ...rows.map((r) => r.length), ...cols.map((c) => c.length));
  const ls = new LineSolver(Math.max(W, H), maxK);
  const colBuf = new Int8Array(H);
  const rowView = new Int8Array(W);
  const work = { n: 0, nodes: 0, budget: puzzleBudget(W, H), nodeBudget: 60000 };

  function solveRow(y, cd) {
    const base = y * W;
    let unk = 0;
    for (let x = 0; x < W; x++) if (grid[base + x] === UNKNOWN) unk++;
    if (unk === 0) {
      for (let x = 0; x < W; x++) rowView[x] = grid[base + x];
      return lineMatches(rowView, rows[y]) ? 0 : CONTRA;
    }
    const line = grid.subarray(base, base + W);
    if (!ls.solveLineInto(line, rows[y])) return CONTRA;
    const out = ls.out;
    let changed = 0;
    for (let x = 0; x < W; x++) {
      if (out[x] !== line[x]) {
        grid[base + x] = out[x];
        cd[x] = 1;
        changed = 1;
      }
    }
    return changed;
  }

  function solveCol(x, rd) {
    let unk = 0;
    for (let y = 0; y < H; y++) {
      colBuf[y] = grid[y * W + x];
      if (colBuf[y] === UNKNOWN) unk++;
    }
    if (unk === 0) return lineMatches(colBuf, cols[x]) ? 0 : CONTRA;
    if (!ls.solveLineInto(colBuf, cols[x])) return CONTRA;
    const out = ls.out;
    let changed = 0;
    for (let y = 0; y < H; y++) {
      if (out[y] !== colBuf[y]) {
        grid[y * W + x] = out[y];
        rd[y] = 1;
        changed = 1;
      }
    }
    return changed;
  }

  // Propagate dirty lines to a fixed point. rd/cd are the dirty flags.
  function propagate(rd, cd) {
    let changed = true;
    while (changed) {
      changed = false;
      for (let y = 0; y < H; y++) {
        if (!rd[y]) continue;
        rd[y] = 0;
        if (work.n >= work.budget) return BUDGET;
        work.n++;
        const r = solveRow(y, cd);
        if (r === CONTRA) return CONTRA;
        if (r) changed = true;
      }
      for (let x = 0; x < W; x++) {
        if (!cd[x]) continue;
        cd[x] = 0;
        if (work.n >= work.budget) return BUDGET;
        work.n++;
        const r = solveCol(x, rd);
        if (r === CONTRA) return CONTRA;
        if (r) changed = true;
      }
    }
    for (let i = 0; i < N; i++) if (grid[i] === UNKNOWN) return STUCK;
    return SOLVED;
  }

  function dirtyForCell(y, x) {
    const rd = new Uint8Array(H);
    const cd = new Uint8Array(W);
    rd[y] = 1;
    cd[x] = 1;
    return [rd, cd];
  }

  // Single-cell probing: try both values for each unknown cell, propagate,
  // and keep what both trials agree on. Runs until a full round moves nothing.
  function probe() {
    const probeBudget = Math.min(work.budget * 0.5, 200000);
    for (let round = 0; round < 10; round++) {
      let moved = false;
      for (let cell = 0; cell < N; cell++) {
        if (grid[cell] !== UNKNOWN) continue;
        if (work.n >= probeBudget || work.n >= work.budget) return work.n >= work.budget ? BUDGET : STUCK;
        const y = (cell / W) | 0;
        const x = cell % W;
        const saved = grid;
        const tA = grid.slice();
        tA[cell] = FILLED;
        grid = tA;
        let [rdA, cdA] = dirtyForCell(y, x);
        const sA = propagate(rdA, cdA);
        grid = saved;
        if (sA === SOLVED) {
          grid.set(tA);
          return SOLVED;
        }
        if (sA === BUDGET) return BUDGET;
        const tB = grid.slice();
        tB[cell] = EMPTY;
        grid = tB;
        let [rdB, cdB] = dirtyForCell(y, x);
        const sB = propagate(rdB, cdB);
        grid = saved;
        if (sB === SOLVED) {
          grid.set(tB);
          return SOLVED;
        }
        if (sB === BUDGET) return BUDGET;
        if (sA === CONTRA && sB === CONTRA) return CONTRA;
        if (sA === CONTRA || sB === CONTRA) {
          grid[cell] = sA === CONTRA ? EMPTY : FILLED;
          moved = true;
          const [rd, cd] = dirtyForCell(y, x);
          const s = propagate(rd, cd);
          if (s !== STUCK) return s;
          continue;
        }
        let any = false;
        const rd = new Uint8Array(H);
        const cd = new Uint8Array(W);
        for (let i = 0; i < N; i++) {
          if (grid[i] === UNKNOWN && tA[i] !== UNKNOWN && tA[i] === tB[i]) {
            grid[i] = tA[i];
            rd[(i / W) | 0] = 1;
            cd[i % W] = 1;
            any = true;
          }
        }
        if (any) {
          moved = true;
          const s = propagate(rd, cd);
          if (s !== STUCK) return s;
        }
        if (work.n >= work.budget) return BUDGET;
      }
      if (!moved) return STUCK;
    }
    return STUCK;
  }

  // Pick the line with the fewest unknown cells, then fewest placements.
  function chooseBranch() {
    let bestU = Infinity;
    for (let y = 0; y < H; y++) {
      let u = 0;
      for (let x = 0; x < W; x++) if (grid[y * W + x] === UNKNOWN) u++;
      if (u > 0 && u < bestU) bestU = u;
    }
    for (let x = 0; x < W; x++) {
      let u = 0;
      for (let y = 0; y < H; y++) if (grid[y * W + x] === UNKNOWN) u++;
      if (u > 0 && u < bestU) bestU = u;
    }
    if (bestU === Infinity) return null;
    let best = null;
    const consider = (isRow, idx, line, clue) => {
      let u = 0;
      for (let i = 0; i < line.length; i++) if (line[i] === UNKNOWN) u++;
      if (u !== bestU) return;
      const cnt = ls.countPlacements(line, clue, 1000000);
      if (best === null || cnt < best.count) {
        best = { isRow, idx, line: line.slice(), clue, count: cnt };
      }
    };
    for (let y = 0; y < H; y++) consider(true, y, grid.subarray(y * W, (y + 1) * W), rows[y]);
    for (let x = 0; x < W; x++) {
      for (let y = 0; y < H; y++) colBuf[y] = grid[y * W + x];
      consider(false, x, colBuf, cols[x]);
    }
    if (best === null) return null;
    if (best.count <= 256) {
      const { pats, overflow } = ls.enumPlacements(best.line, best.clue, 257);
      if (!overflow && pats.length > 0) {
        return { line: true, isRow: best.isRow, idx: best.idx, pats };
      }
    }
    // Fall back to a single cell: the first unknown cell of the best line.
    let cell = -1;
    if (best.isRow) {
      for (let x = 0; x < W; x++) {
        if (grid[best.idx * W + x] === UNKNOWN) {
          cell = best.idx * W + x;
          break;
        }
      }
    } else {
      for (let y = 0; y < H; y++) {
        if (grid[y * W + best.idx] === UNKNOWN) {
          cell = y * W + best.idx;
          break;
        }
      }
    }
    return { line: false, cell };
  }

  function applyLine(g2, br, pat) {
    const changed = [];
    if (br.isRow) {
      const base = br.idx * W;
      for (let x = 0; x < W; x++) {
        if (g2[base + x] === UNKNOWN) {
          g2[base + x] = pat[x];
          changed.push(x);
        }
      }
    } else {
      for (let y = 0; y < H; y++) {
        if (g2[y * W + br.idx] === UNKNOWN) {
          g2[y * W + br.idx] = pat[y];
          changed.push(y);
        }
      }
    }
    return changed;
  }

  function dfs(rd, cd, depth) {
    if (depth > 1000) return BUDGET;
    const st = propagate(rd, cd);
    if (st !== STUCK) return st;
    if (work.nodes >= work.nodeBudget || work.n >= work.budget) return BUDGET;
    work.nodes++;
    const br = chooseBranch();
    if (br === null) return CONTRA;
    if (br.line) {
      for (let pi = 0; pi < br.pats.length; pi++) {
        if (work.n >= work.budget) return BUDGET;
        const g2 = grid.slice();
        const changed = applyLine(g2, br, br.pats[pi]);
        const saved = grid;
        grid = g2;
        const rd2 = new Uint8Array(H);
        const cd2 = new Uint8Array(W);
        if (br.isRow) {
          rd2[br.idx] = 1;
          for (const x of changed) cd2[x] = 1;
        } else {
          cd2[br.idx] = 1;
          for (const y of changed) rd2[y] = 1;
        }
        const r = dfs(rd2, cd2, depth + 1);
        grid = saved;
        if (r === SOLVED) {
          grid.set(g2);
          return SOLVED;
        }
        if (r === BUDGET) return BUDGET;
      }
      return CONTRA;
    }
    for (const v of [FILLED, EMPTY]) {
      if (work.n >= work.budget) return BUDGET;
      const g2 = grid.slice();
      g2[br.cell] = v;
      const saved = grid;
      grid = g2;
      const [rd2, cd2] = dirtyForCell((br.cell / W) | 0, br.cell % W);
      const r = dfs(rd2, cd2, depth + 1);
      grid = saved;
      if (r === SOLVED) {
        grid.set(g2);
        return SOLVED;
      }
      if (r === BUDGET) return BUDGET;
    }
    return CONTRA;
  }

  const rd0 = new Uint8Array(H).fill(1);
  const cd0 = new Uint8Array(W).fill(1);
  let status = propagate(rd0, cd0);
  if (status === STUCK) status = probe();
  if (status === STUCK) {
    const rd = new Uint8Array(H).fill(1);
    const cd = new Uint8Array(W).fill(1);
    status = dfs(rd, cd, 0);
  }
  // Fallback: any cell still unknown is written empty, so the answer is
  // always in the required format (it simply earns no points).
  for (let i = 0; i < N; i++) if (grid[i] === UNKNOWN) grid[i] = EMPTY;
  return grid;
}

function readPuzzle(text) {
  const lines = text.trim().split('\n');
  const [width, height] = lines[0].split(' ').map(Number);
  const clue = (l) => (l.trim() === '0' ? [] : l.trim().split(/\s+/).map(Number));
  const rows = lines.slice(1, 1 + height).map(clue);
  const cols = lines.slice(1 + height, 1 + height + width).map(clue);
  return { width, height, rows, cols };
}

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
for (const id of readdirSync(I).sort()) {
  const p = readPuzzle(readFileSync(join(I, id, 'puzzle.txt'), 'utf8'));
  const grid = solvePuzzle(p.width, p.height, p.rows, p.cols);
  const out = [];
  for (let y = 0; y < p.height; y++) {
    let row = '';
    for (let x = 0; x < p.width; x++) row += grid[y * p.width + x] === FILLED ? '#' : '.';
    out.push(row);
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), out.join('\n') + '\n');
}
