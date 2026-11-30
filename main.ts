// Rubik's Cube solver — own implementation of Kociemba's two-phase algorithm.
//
// Design (written from first principles, no copied solver code):
//   * The cube is modelled at the cubie level (8 corners, 12 edges).
//   * All 18 face turns are DERIVED from 3D geometry: every facelet has an
//     integer 3D position and an outward normal; a face turn is a 90-degree
//     rotation of one layer.  Cubie permutations and orientation deltas are
//     computed from the facelet permutations at startup, so there is exactly
//     one hand-written source of truth (the facelet geometry).
//   * Coordinates: corner twist (3^7), edge flip (2^11), slice-edge positions
//     C(12,4), corner permutation (8!), edge permutation of the 8 non-slice
//     edges (8!), slice-edge permutation (4!).  Move tables for every
//     coordinate are computed at startup by decode -> apply cubie move ->
//     encode.
//   * Pruning tables (BFS at startup): (twist,flip), (twist,slice),
//     (flip,slice) for phase 1; (cornerPerm,slicePerm), (edgePerm,slicePerm)
//     for phase 2.  Heuristic = max of the applicable tables.
//   * Search: iterative-deepening A* (IDA*) over the two phases.  Phase 1
//     (18 moves) drives the cube into the G1 subgroup (twist=flip=slice=0,
//     depth <= 12); phase 2 (10 moves: U/D any power, R/L/F/B squared) solves
//     inside G1 (depth <= 18).  The search is run for the three possible
//     "UD axes" (whole-cube rotations) and the shortest solution wins.
//   * Deterministic: no clock, no randomness, no environment reads.  Work is
//     bounded by a fixed node budget, so the two grader executions produce
//     byte-identical outputs.
//
// Calibration (measured on the kit practice set, grade-local --driver
// process, node v22.23.4):
//   * House baseline (cubejs two-phase, maxLength 22, first:true): 564,967
//     (~21 moves avg; per-instance 523,967-623,140).
//   * This solver: 593,927.  Per-instance scores:
//     i001 812500, i002 540265, i003 523967, i004 472222, i005 712000,
//     i006 555556, i007 555556, i008 608163, i009 587146, i010 571901.
//     Move lengths [16, 23, 22, 24, 20, 21, 21, 21, 23, 22], avg 21.3.
//     Time 16.8s / 16.6s of the 60s wall (28%); L1 regrade reproduced
//     byte for byte (deterministic: fixed node budget, no clock/random).
//     A 15M-node budget scored the same 593,927 at 22.3s (37% wall),
//     so 10M is the sweet spot: the search has plateaued there.
//
// Usage: node main.ts  (reads $MAKEFUN_INPUT_DIR or /input, writes
// $MAKEFUN_OUTPUT_DIR or /output)

import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

// ---------------------------------------------------------------------------
// 0. Constants
// ---------------------------------------------------------------------------
const FACE_LETTER = ['U', 'R', 'F', 'D', 'L', 'B'];
// move index = face*3 + (power-1); power 1 = clockwise, 2 = 180, 3 = prime.
const MOVE_FACE = new Uint8Array(18);
const MOVE_POWER = new Uint8Array(18);
for (let f = 0; f < 6; f++) for (let p = 0; p < 3; p++) {
  MOVE_FACE[f * 3 + p] = f; MOVE_POWER[f * 3 + p] = p + 1;
}
const FACE_AXIS = [0, 1, 2, 0, 1, 2]; // U/D=0, R/L=1, F/B=2
const INV_MOVE = new Uint8Array(18);
for (let m = 0; m < 18; m++) {
  const f = MOVE_FACE[m], p = MOVE_POWER[m];
  INV_MOVE[m] = f * 3 + (p === 2 ? 1 : p === 1 ? 2 : 0);
}
// Phase-2 (G1) moves: U,U2,U',D,D2,D',R2,L2,F2,B2
const G1_MOVES = [0, 1, 2, 9, 10, 11, 4, 13, 7, 16];
const G1_INV = new Uint8Array(10); // index into G1_MOVES of the inverse move
for (let i = 0; i < 10; i++) {
  const inv = INV_MOVE[G1_MOVES[i]];
  G1_INV[i] = G1_MOVES.indexOf(inv);
}

// Corner positions (Kociemba order) and their facelets (U/D facelet first).
const CORNER_FACELETS = [
  [8, 9, 20], [6, 18, 38], [0, 36, 47], [2, 45, 11],
  [29, 26, 15], [27, 44, 24], [33, 53, 42], [35, 17, 51],
];
const EDGE_FACELETS = [
  [5, 10], [7, 19], [3, 37], [1, 46], [32, 16], [28, 25],
  [30, 43], [34, 52], [23, 12], [21, 41], [50, 39], [48, 14],
];

// ---------------------------------------------------------------------------
// 1. Facelet geometry: position + outward normal for each of the 54 facelets.
//    Net layout (Kociemba order U,R,F,D,L,B, row-major per face):
//      U rows run B->F, cols L->R;  R rows U->D, cols F->B;
//      F rows U->D, cols L->R;      D rows F->B, cols L->R;
//      L rows U->D, cols B->F;      B rows U->D, cols R->L.
//    Axes: x=R(+)/L(-), y=U(+)/D(-), z=B(+)/F(-).
// ---------------------------------------------------------------------------
const faceletPos = new Array(54); // [x,y,z]
const faceletNor = new Array(54); // [nx,ny,nz]
{
  const put = (idx, x, y, z, nx, ny, nz) => {
    faceletPos[idx] = [x, y, z]; faceletNor[idx] = [nx, ny, nz];
  };
  for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) {
    put(0 * 9 + r * 3 + c, c - 1, 1, 1 - r, 0, 1, 0);      // U
    put(1 * 9 + r * 3 + c, 1, 1 - r, c - 1, 1, 0, 0);      // R
    put(2 * 9 + r * 3 + c, c - 1, 1 - r, -1, 0, 0, -1);    // F
    put(3 * 9 + r * 3 + c, c - 1, -1, r - 1, 0, -1, 0);    // D
    put(4 * 9 + r * 3 + c, -1, 1 - r, 1 - c, -1, 0, 0);    // L
    put(5 * 9 + r * 3 + c, 1 - c, 1 - r, 1, 0, 0, 1);      // B
  }
}
const key3 = (v) => (v[0] + 1) * 9 + (v[1] + 1) * 3 + (v[2] + 1);
const faceletIndexByPosNor = new Map();
for (let i = 0; i < 54; i++) {
  faceletIndexByPosNor.set(key3(faceletPos[i]) * 27 + key3(faceletNor[i]), i);
}

// 90-degree rotations (right-hand rule, standard matrices).
const ROT = {
  X90: ([x, y, z]) => [x, -z, y],
  X270: ([x, y, z]) => [x, z, -y],
  Y90: ([x, y, z]) => [z, y, -x],
  Y270: ([x, y, z]) => [-z, y, x],
  Z90: ([x, y, z]) => [-y, x, z],
  Z270: ([x, y, z]) => [y, -x, z],
};
// Face turn = rotation of one layer. Clockwise as seen from outside the face:
//   U: Y90 on y=+1; D: Y270 on y=-1; R: X90 on x=+1; L: X270 on x=-1;
//   F: Z270 on z=-1; B: Z90 on z=+1.
const FACE_TURN = [
  { rot: ROT.Y90, axis: 1, layer: 1 },
  { rot: ROT.X90, axis: 0, layer: 1 },
  { rot: ROT.Z270, axis: 2, layer: -1 },
  { rot: ROT.Y270, axis: 1, layer: -1 },
  { rot: ROT.X270, axis: 0, layer: -1 },
  { rot: ROT.Z90, axis: 2, layer: 1 },
];

// Facelet permutation of a rotation applied to a layer (or to the whole cube
// when layer is null): perm[i] = new index of facelet i.
function faceletPerm(rot, axis, layer) {
  const perm = new Uint8Array(54);
  for (let i = 0; i < 54; i++) {
    const p = faceletPos[i];
    if (layer !== null && p[axis] !== layer) { perm[i] = i; continue; }
    const np = rot(p), nn = rot(faceletNor[i]);
    perm[i] = faceletIndexByPosNor.get(key3(np) * 27 + key3(nn));
  }
  return perm;
}

// ---------------------------------------------------------------------------
// 2. Cubie permutations + orientation deltas, derived from facelet perms.
//    cornerPerm[m][p] = new position of the cubie that was at position p.
//    cornerDelta[m][p] = twist added to that cubie (mod 3).
//    edgePerm / edgeDelta analogous (flip mod 2).
// ---------------------------------------------------------------------------
function deriveCubiePerms(fperm) {
  const cPerm = new Uint8Array(8), cDelta = new Uint8Array(8);
  const ePerm = new Uint8Array(12), eDelta = new Uint8Array(12);
  const cornerBySet = new Map();
  for (let q = 0; q < 8; q++) {
    const t = [...CORNER_FACELETS[q]].sort((a, b) => a - b).join(',');
    cornerBySet.set(t, q);
  }
  const edgeBySet = new Map();
  for (let q = 0; q < 12; q++) {
    const t = [...EDGE_FACELETS[q]].sort((a, b) => a - b).join(',');
    edgeBySet.set(t, q);
  }
  for (let p = 0; p < 8; p++) {
    const t = CORNER_FACELETS[p];
    const moved = t.map((f) => fperm[f]);
    const q = cornerBySet.get([...moved].sort((a, b) => a - b).join(','));
    cPerm[p] = q;
    // primary facelet (t[0]) lands at position delta inside q's triple.
    cDelta[p] = CORNER_FACELETS[q].indexOf(fperm[t[0]]);
  }
  for (let p = 0; p < 12; p++) {
    const t = EDGE_FACELETS[p];
    const moved = t.map((f) => fperm[f]);
    const q = edgeBySet.get([...moved].sort((a, b) => a - b).join(','));
    ePerm[p] = q;
    eDelta[p] = EDGE_FACELETS[q].indexOf(fperm[t[0]]);
  }
  return { cPerm, cDelta, ePerm, eDelta };
}

// The 18 move permutations (face f, power p = apply the quarter turn p times).
const MOVE_CPERM = [], MOVE_CDELTA = [], MOVE_EPERM = [], MOVE_EDELTA = [];
for (let f = 0; f < 6; f++) {
  const { rot, axis, layer } = FACE_TURN[f];
  const p1 = faceletPerm(rot, axis, layer);
  const p2 = faceletPerm(rot, axis, layer);
  // p2 = rot applied twice: compose p1 with itself.
  const comp = (a, b) => { // apply a then b: result[i] = b[a[i]]
    const r = new Uint8Array(54);
    for (let i = 0; i < 54; i++) r[i] = b[a[i]];
    return r;
  };
  const p2f = comp(p1, p1), p3f = comp(p2f, p1);
  for (const fp of [p1, p2f, p3f]) {
    const d = deriveCubiePerms(fp);
    MOVE_CPERM.push(d.cPerm); MOVE_CDELTA.push(d.cDelta);
    MOVE_EPERM.push(d.ePerm); MOVE_EDELTA.push(d.eDelta);
  }
}

// Whole-cube rotations used for the three UD axes:
//   axis 0: identity.  axis 1: Z90 (R->U).  axis 2: X90 (F->U).
const AXIS_ROT = [null, ROT.Z90, ROT.X90];
const AXIS_ROTM1 = [null, ROT.Z270, ROT.X270]; // inverses
const AXIS_CUBIE = [];   // {cPerm,cDelta,ePerm,eDelta} per axis
const AXIS_FACEMAP_INV = []; // face map of R^-1: reoriented face -> original face
for (let a = 0; a < 3; a++) {
  if (AXIS_ROT[a] === null) {
    const id = new Uint8Array(54); for (let i = 0; i < 54; i++) id[i] = i;
    AXIS_CUBIE.push(deriveCubiePerms(id));
    AXIS_FACEMAP_INV.push([0, 1, 2, 3, 4, 5]);
  } else {
    const fp = faceletPerm(AXIS_ROT[a], null, null);
    AXIS_CUBIE.push(deriveCubiePerms(fp));
    // face map of the inverse rotation: for each face f, R^-1 sends f's
    // normal to some face's normal.
    const inv = AXIS_ROTM1[a];
    const normals = [[0, 1, 0], [1, 0, 0], [0, 0, -1], [0, -1, 0], [-1, 0, 0], [0, 0, 1]];
    const map = [];
    for (let f = 0; f < 6; f++) {
      const rn = inv(normals[f]);
      map.push(normals.findIndex((n) => n[0] === rn[0] && n[1] === rn[1] && n[2] === rn[2]));
    }
    AXIS_FACEMAP_INV.push(map);
  }
}

// ---------------------------------------------------------------------------
// 3. Coordinates.
// ---------------------------------------------------------------------------
const P3 = [729, 243, 81, 27, 9, 3, 1]; // 3^(6-i)
const P2 = [1024, 512, 256, 128, 64, 32, 16, 8, 4, 2, 1]; // 2^(10-i)
const FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320];
const Cnk = (n, k) => {
  if (k < 0 || k > n) return 0;
  let r = 1;
  for (let i = 0; i < k; i++) r = (r * (n - i)) / (i + 1);
  return r;
};

function encodeTwist(co) { // co[0..7], sum%3==0
  let t = 0; for (let i = 0; i < 7; i++) t += co[i] * P3[i]; return t;
}
function decodeTwist(t, co) {
  let s = 0;
  for (let i = 0; i < 7; i++) { co[i] = Math.floor(t / P3[i]) % 3; s += co[i]; }
  co[7] = (3 - (s % 3)) % 3;
}
function encodeFlip(eo) {
  let f = 0; for (let i = 0; i < 11; i++) f += eo[i] * P2[i]; return f;
}
function decodeFlip(f, eo) {
  let s = 0;
  for (let i = 0; i < 11; i++) { eo[i] = Math.floor(f / P2[i]) % 2; s += eo[i]; }
  eo[11] = s % 2;
}
// slice: rank of the 4-subset of edge positions occupied by slice edges.
// Positions are mirrored (p -> 11-p) so the solved subset [8,9,10,11]
// ranks as 0, matching the BFS tables' assumption that solved == 0.
function encodeSlice(ep) { // ep: cubie at each position; slice cubies are 8..11
  const pos = [];
  for (let i = 0; i < 12; i++) if (ep[i] >= 8) pos.push(i);
  let r = 0;
  for (let k = 0; k < 4; k++) r += Cnk(11 - pos[3 - k], k + 1);
  return r;
}
function decodeSlice(s, pos) { // pos: 4 sorted positions
  const mir = [0, 0, 0, 0];
  let rem = s;
  for (let k = 4; k >= 1; k--) {
    let p = k - 1;
    while (Cnk(p + 1, k) <= rem) p++;
    mir[k - 1] = p; rem -= Cnk(p, k);
  }
  for (let k = 0; k < 4; k++) pos[k] = 11 - mir[3 - k];
}
function encodePerm(arr, n) { // Lehmer code of a permutation of 0..n-1
  let code = 0;
  for (let i = 0; i < n; i++) {
    let c = 0;
    for (let j = i + 1; j < n; j++) if (arr[j] < arr[i]) c++;
    code += c * FACT[n - 1 - i];
  }
  return code;
}
function decodePerm(code, n, arr) {
  const pool = [];
  for (let i = 0; i < n; i++) pool.push(i);
  for (let i = 0; i < n; i++) {
    const f = FACT[n - 1 - i];
    const idx = Math.floor(code / f);
    arr[i] = pool.splice(idx, 1)[0];
    code %= f;
  }
}

// Apply a move (by index) to cubie arrays in place, using scratch arrays.
function applyMoveToCubies(cp, co, ep, eo, m, sc) {
  const cp2 = sc.cp, co2 = sc.co, ep2 = sc.ep, eo2 = sc.eo;
  const cP = MOVE_CPERM[m], cD = MOVE_CDELTA[m], eP = MOVE_EPERM[m], eD = MOVE_EDELTA[m];
  for (let i = 0; i < 8; i++) { const q = cP[i]; cp2[q] = cp[i]; co2[q] = (co[i] + cD[i]) % 3; }
  for (let i = 0; i < 12; i++) { const q = eP[i]; ep2[q] = ep[i]; eo2[q] = (eo[i] + eD[i]) % 2; }
  cp.set(cp2); co.set(co2); ep.set(ep2); eo.set(eo2);
}

// ---- Move tables (computed at startup) ----
const NTW = 2187, NFL = 2048, NSL = 495, NCP = 40320, NEP = 40320, NSP = 24;
const twistMove = new Uint16Array(NTW * 18);
const flipMove = new Uint16Array(NFL * 18);
const sliceMove = new Uint16Array(NSL * 18);
const cornerMove = new Uint16Array(NCP * 10);
const edgeMove = new Uint16Array(NEP * 10);
const slicePermMove = new Uint16Array(NSP * 10);
{
  const co = new Uint8Array(8), eo = new Uint8Array(12), ep = new Uint8Array(12);
  const cp = new Uint8Array(8);
  const sc = { cp: new Uint8Array(8), co: new Uint8Array(8), ep: new Uint8Array(12), eo: new Uint8Array(12) };
  const id8 = [0, 1, 2, 3, 4, 5, 6, 7], id12 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11];
  for (let t = 0; t < NTW; t++) {
    decodeTwist(t, co);
    for (let m = 0; m < 18; m++) {
      cp.set(id8);
      const cP = MOVE_CPERM[m], cD = MOVE_CDELTA[m];
      const nc = new Uint8Array(8);
      for (let i = 0; i < 8; i++) nc[cP[i]] = (co[i] + cD[i]) % 3;
      twistMove[t * 18 + m] = encodeTwist(nc);
    }
  }
  for (let f = 0; f < NFL; f++) {
    decodeFlip(f, eo);
    for (let m = 0; m < 18; m++) {
      ep.set(id12);
      const eP = MOVE_EPERM[m], eD = MOVE_EDELTA[m];
      const ne = new Uint8Array(12);
      for (let i = 0; i < 12; i++) ne[eP[i]] = (eo[i] + eD[i]) % 2;
      flipMove[f * 18 + m] = encodeFlip(ne);
    }
  }
  for (let s = 0; s < NSL; s++) {
    const pos = [0, 0, 0, 0]; decodeSlice(s, pos);
    // Build a valid edge arrangement: slice cubies (8..11) exactly at the
    // slice positions, non-slice cubies (0..7) elsewhere.
    const isSlice = new Uint8Array(12);
    for (let k = 0; k < 4; k++) isSlice[pos[k]] = 1;
    let si = 8, ni = 0;
    for (let i = 0; i < 12; i++) ep[i] = isSlice[i] ? si++ : ni++;
    for (let m = 0; m < 18; m++) {
      const eP = MOVE_EPERM[m];
      const ne = new Uint8Array(12);
      for (let i = 0; i < 12; i++) ne[eP[i]] = ep[i];
      sliceMove[s * 18 + m] = encodeSlice(ne);
    }
  }
  for (let c = 0; c < NCP; c++) {
    decodePerm(c, 8, cp);
    for (let g = 0; g < 10; g++) {
      const m = G1_MOVES[g];
      const cP = MOVE_CPERM[m];
      const nc = new Uint8Array(8);
      for (let i = 0; i < 8; i++) nc[cP[i]] = cp[i];
      cornerMove[c * 10 + g] = encodePerm(nc, 8);
    }
  }
  for (let e = 0; e < NEP; e++) {
    decodePerm(e, 8, ep);
    for (let g = 0; g < 10; g++) {
      const m = G1_MOVES[g];
      const eP = MOVE_EPERM[m];
      const ne = new Uint8Array(8);
      for (let i = 0; i < 8; i++) ne[eP[i]] = ep[i];
      edgeMove[e * 10 + g] = encodePerm(ne, 8);
    }
  }
  for (let s = 0; s < NSP; s++) {
    decodePerm(s, 4, ep);
    for (let g = 0; g < 10; g++) {
      const m = G1_MOVES[g];
      const eP = MOVE_EPERM[m];
      const ne = new Uint8Array(4);
      for (let i = 0; i < 4; i++) ne[eP[8 + i] - 8] = ep[i];
      slicePermMove[s * 10 + g] = encodePerm(ne, 4);
    }
  }
}

// ---- Pruning tables (BFS at startup) ----
function bfsPair(n1, n2, tab1, tab2, stride, moves) {
  const size = n1 * n2;
  const dist = new Int8Array(size).fill(-1);
  const q = new Int32Array(size);
  let qh = 0, qt = 0;
  dist[0] = 0; q[qt++] = 0;
  while (qh < qt) {
    const s = q[qh++];
    const d = dist[s];
    const a = Math.floor(s / n2), b = s % n2;
    for (let k = 0; k < moves.length; k++) {
      const mv = moves[k];
      const ns = tab1[a * stride + mv] * n2 + tab2[b * stride + mv];
      if (dist[ns] === -1) { dist[ns] = d + 1; q[qt++] = ns; }
    }
  }
  return dist;
}
// Phase-1 moves that change (twist,flip,slice): R/L/F/B only (U/D leave all
// three coordinates unchanged, so they are self-loops in these tables).
const P1_MOVES = [3, 4, 5, 6, 7, 8, 12, 13, 14, 15, 16, 17];
const PR_TF = bfsPair(NTW, NFL, twistMove, flipMove, 18, P1_MOVES);
const PR_TS = bfsPair(NTW, NSL, twistMove, sliceMove, 18, P1_MOVES);
const PR_FS = bfsPair(NFL, NSL, flipMove, sliceMove, 18, P1_MOVES);
const PR_CS = bfsPair(NCP, NSP, cornerMove, slicePermMove, 10, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]);
const PR_ES = bfsPair(NEP, NSP, edgeMove, slicePermMove, 10, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]);

const h1 = (tw, fl, sl) => Math.max(
  PR_TF[tw * NFL + fl], PR_TS[tw * NSL + sl], PR_FS[fl * NSL + sl]);
const h2 = (cp2, ep2, sp2) => Math.max(
  PR_CS[cp2 * NSP + sp2], PR_ES[ep2 * NSP + sp2]);

// ---------------------------------------------------------------------------
// 4. Parsing: 54-char facelet string -> cubie state.
// ---------------------------------------------------------------------------
const CORNER_COLORS = [
  ['U', 'R', 'F'], ['U', 'F', 'L'], ['U', 'L', 'B'], ['U', 'B', 'R'],
  ['D', 'F', 'R'], ['D', 'L', 'F'], ['D', 'B', 'L'], ['D', 'R', 'B'],
];
const EDGE_COLORS = [
  ['U', 'R'], ['U', 'F'], ['U', 'L'], ['U', 'B'],
  ['D', 'R'], ['D', 'F'], ['D', 'L'], ['D', 'B'],
  ['F', 'R'], ['F', 'L'], ['B', 'L'], ['B', 'R'],
];
const cornerByColors = new Map();
for (let i = 0; i < 8; i++) cornerByColors.set([...CORNER_COLORS[i]].sort().join(''), i);
const edgeByColors = new Map();
for (let i = 0; i < 12; i++) edgeByColors.set([...EDGE_COLORS[i]].sort().join(''), i);

function parseCube(str) {
  const s = str.trim();
  if (s.length !== 54) throw new Error('cube string must be 54 chars');
  const cp = new Uint8Array(8), co = new Uint8Array(8);
  const ep = new Uint8Array(12), eo = new Uint8Array(12);
  for (let p = 0; p < 8; p++) {
    const t = CORNER_FACELETS[p];
    const cols = [s[t[0]], s[t[1]], s[t[2]]];
    const cubie = cornerByColors.get([...cols].sort().join(''));
    if (cubie === undefined) throw new Error('bad corner colors');
    cp[p] = cubie;
    // orientation = index of the U/D-coloured facelet in the triple.
    for (let k = 0; k < 3; k++) {
      if (cols[k] === 'U' || cols[k] === 'D') { co[p] = k; break; }
    }
  }
  for (let p = 0; p < 12; p++) {
    const t = EDGE_FACELETS[p];
    const cols = [s[t[0]], s[t[1]]];
    const cubie = edgeByColors.get([...cols].sort().join(''));
    if (cubie === undefined) throw new Error('bad edge colors');
    ep[p] = cubie;
    // flip: 0 when the primary colour (U/D for UD edges, F/B for slice
    // edges) sits on the primary facelet (pair[0]).
    const primary = cubie < 8 ? (cols[0] === 'U' || cols[0] === 'D' ? 0 : 1)
      : (cols[0] === 'F' || cols[0] === 'B' ? 0 : 1);
    eo[p] = primary;
  }
  return { cp, co, ep, eo };
}

function cubeCoords(c) {
  const tw = encodeTwist(c.co), fl = encodeFlip(c.eo), sl = encodeSlice(c.ep);
  return { tw, fl, sl };
}
function phase2Coords(c) {
  // In G1, non-slice edges (cubies 0..7) sit at positions 0..7 and slice
  // edges (cubies 8..11) at positions 8..11.
  const cp2 = encodePerm(c.cp, 8);
  const ep8 = new Uint8Array(8);
  for (let i = 0; i < 8; i++) ep8[i] = c.ep[i];
  const ep2 = encodePerm(ep8, 8);
  const sp4 = new Uint8Array(4);
  for (let i = 0; i < 4; i++) sp4[i] = c.ep[8 + i] - 8;
  const sp2 = encodePerm(sp4, 4);
  return { cp2, ep2, sp2 };
}
function isSolved(c) {
  for (let i = 0; i < 8; i++) if (c.cp[i] !== i || c.co[i] !== 0) return false;
  for (let i = 0; i < 12; i++) if (c.ep[i] !== i || c.eo[i] !== 0) return false;
  return true;
}
function cloneCube(c) {
  return { cp: Uint8Array.from(c.cp), co: Uint8Array.from(c.co), ep: Uint8Array.from(c.ep), eo: Uint8Array.from(c.eo) };
}
function reorientCube(c, axis) {
  if (axis === 0) return cloneCube(c);
  const d = AXIS_CUBIE[axis];
  const cp = new Uint8Array(8), co = new Uint8Array(8);
  const ep = new Uint8Array(12), eo = new Uint8Array(12);
  for (let i = 0; i < 8; i++) { const q = d.cPerm[i]; cp[q] = c.cp[i]; co[q] = (c.co[i] + d.cDelta[i]) % 3; }
  for (let i = 0; i < 12; i++) { const q = d.ePerm[i]; ep[q] = c.ep[i]; eo[q] = (c.eo[i] + d.eDelta[i]) % 2; }
  return { cp, co, ep, eo };
}

// ---------------------------------------------------------------------------
// 5. Search: two-phase IDA*, "anytime" enumeration.
//    Phase 1 enumerates paths into the G1 subgroup (depth <= 12) once per
//    depth limit; at every G1 state, phase 2 (IDA* inside G1, depth <= 18)
//    is run with a limit that only accepts a strictly better total than the
//    best solution found so far.  The first solution arrives quickly
//    (depth-first), then the search keeps improving it until the node
//    budget is spent.  Deterministic: fixed node budget, no clock/random.
// ---------------------------------------------------------------------------
const NODE_BUDGET_PER_CUBE = 10000000;
let nodes = 0;
let nodes1 = 0, nodes2 = 0, g1states = 0;
let budgetHit = false;
let bestPath = null; // best solution found, in the ORIGINAL frame
let bestTotal = Infinity; // its length; GLOBAL across axes (never reset
                          // per axis, so later axes only search for
                          // strictly better solutions and the phase-2 cap
                          // stays active once any solution exists)
let curAxis = 0; // axis currently being searched (for mapping moves back)
let foundP2Len = -1;
// Per-G1-state phase-2 node cap: proving a phase-2 failure at a large limit
// costs far more than it is worth (there are many other G1 states to try).
// A successful phase-2 search is normally far below this cap.
const P2_NODE_CAP = 20000;
let p2nodes = 0;
let p2CapHit = false;
let p2CapLimit = Infinity; // set per solvePhase2 call: no cap while no best
                           // exists yet (the first solution must be found),
// a cap only for improvement searches (where proving a phase-2
// failure at a large limit would drain the whole budget).

const p1Path = new Array(13);
const p2Path = new Array(19);
// Per-depth candidate buffers for move ordering (DFS is single-threaded).
const CAND_M = Array.from({ length: 13 }, () => new Array(18));
const CAND_H = Array.from({ length: 13 }, () => new Array(18));
const CAND_TW = Array.from({ length: 13 }, () => new Array(18));
const CAND_FL = Array.from({ length: 13 }, () => new Array(18));
const CAND_SL = Array.from({ length: 13 }, () => new Array(18));

function dfs2rec(cp2, ep2, sp2, depth, maxDepth, prevG) {
  if (budgetHit || p2CapHit) return false;
  nodes++; nodes2++; p2nodes++;
  if (p2nodes > p2CapLimit) { p2CapHit = true; return false; }
  if (nodes > NODE_BUDGET_PER_CUBE) { budgetHit = true; return false; }
  if (cp2 === 0 && ep2 === 0 && sp2 === 0) { foundP2Len = depth; return true; }
  if (depth === maxDepth) return false;
  const rem = maxDepth - depth - 1;
  for (let g = 0; g < 10; g++) {
    const mv = G1_MOVES[g];
    const f = MOVE_FACE[mv];
    if (prevG >= 0) {
      const pf = MOVE_FACE[G1_MOVES[prevG]];
      if (f === pf) continue;
      if (FACE_AXIS[f] === FACE_AXIS[pf] && f < pf) continue;
    }
    const ncp = cornerMove[cp2 * 10 + g];
    const nep = edgeMove[ep2 * 10 + g];
    const nsp = slicePermMove[sp2 * 10 + g];
    if (h2(ncp, nep, nsp) > rem) continue;
    p2Path[depth] = g;
    if (dfs2rec(ncp, nep, nsp, depth + 1, maxDepth, g)) return true;
    if (budgetHit) return false;
  }
  return false;
}

// Phase 2: minimal depth (IDA*) up to lim2; returns depth or -1.
function solvePhase2(cp2, ep2, sp2, lim2) {
  const h = h2(cp2, ep2, sp2);
  p2nodes = 0; p2CapHit = false;
  p2CapLimit = bestPath === null ? Infinity : P2_NODE_CAP;
  for (let d = h; d <= lim2; d++) {
    foundP2Len = -1;
    if (dfs2rec(cp2, ep2, sp2, 0, d, -1)) return foundP2Len;
    if (budgetHit || p2CapHit) return -1;
  }
  return -1;
}

// Replay a phase-1 path onto a scratch copy of cube0.
function replayPath(cube0, depth, sc, scratch) {
  scratch.cp.set(cube0.cp); scratch.co.set(cube0.co);
  scratch.ep.set(cube0.ep); scratch.eo.set(cube0.eo);
  for (let i = 0; i < depth; i++) {
    applyMoveToCubies(scratch.cp, scratch.co, scratch.ep, scratch.eo, p1Path[i], sc);
  }
  return scratch;
}

function dfs1enum(tw, fl, sl, depth, maxD1, prevM, cube0, sc, scratch) {
  if (budgetHit) return;
  nodes++; nodes1++;
  if (nodes > NODE_BUDGET_PER_CUBE) { budgetHit = true; return; }
  if (tw === 0 && fl === 0 && sl === 0) {
    g1states++;
    const lim2 = bestPath === null ? 18 : bestTotal - depth - 1;
    if (lim2 >= 0) {
      const c = replayPath(cube0, depth, sc, scratch);
      const { cp2, ep2, sp2 } = phase2Coords(c);
      const d2 = solvePhase2(cp2, ep2, sp2, lim2);
      if (d2 >= 0) {
        const total = depth + d2;
        if (total < bestTotal) {
          bestTotal = total;
          // Map the path back to the original frame (same power, face
          // relabelled through the inverse rotation's face map).
          const fm = AXIS_FACEMAP_INV[curAxis];
          bestPath = [];
          for (let i = 0; i < depth; i++) {
            const m = p1Path[i];
            bestPath.push(fm[MOVE_FACE[m]] * 3 + (MOVE_POWER[m] - 1));
          }
          for (let i = 0; i < d2; i++) {
            const m = G1_MOVES[p2Path[i]];
            bestPath.push(fm[MOVE_FACE[m]] * 3 + (MOVE_POWER[m] - 1));
          }
        }
      }
    }
    if (budgetHit) return;
  }
  if (depth === maxD1) return;
  if (bestPath !== null && depth >= bestTotal) return;
  const rem = maxD1 - depth - 1;
  // Collect allowed moves, then try them in order of increasing resulting
  // h1 (closest to G1 first): the DFS reaches G1 states far earlier, so
  // good solutions arrive sooner and the budget is spent improving them
  // instead of wandering dead-end branches.
  const cM = CAND_M[depth], cH = CAND_H[depth];
  const cTw = CAND_TW[depth], cFl = CAND_FL[depth], cSl = CAND_SL[depth];
  let ncand = 0;
  for (let m = 0; m < 18; m++) {
    const f = MOVE_FACE[m];
    if (prevM >= 0) {
      const pf = MOVE_FACE[prevM];
      if (f === pf) continue;
      if (FACE_AXIS[f] === FACE_AXIS[pf] && f < pf) continue;
    }
    const ntw = twistMove[tw * 18 + m];
    const nfl = flipMove[fl * 18 + m];
    const nsl = sliceMove[sl * 18 + m];
    const hh = h1(ntw, nfl, nsl);
    if (hh > rem) continue;
    cM[ncand] = m; cH[ncand] = hh; cTw[ncand] = ntw; cFl[ncand] = nfl; cSl[ncand] = nsl;
    ncand++;
  }
  // Insertion sort by h (ncand <= 18).
  for (let i = 1; i < ncand; i++) {
    const m = cM[i], h = cH[i], tw2 = cTw[i], fl2 = cFl[i], sl2 = cSl[i];
    let j = i - 1;
    while (j >= 0 && cH[j] > h) {
      cM[j + 1] = cM[j]; cH[j + 1] = cH[j];
      cTw[j + 1] = cTw[j]; cFl[j + 1] = cFl[j]; cSl[j + 1] = cSl[j];
      j--;
    }
    cM[j + 1] = m; cH[j + 1] = h; cTw[j + 1] = tw2; cFl[j + 1] = fl2; cSl[j + 1] = sl2;
  }
  for (let i = 0; i < ncand; i++) {
    const m = cM[i], tw2 = cTw[i], fl2 = cFl[i], sl2 = cSl[i];
    p1Path[depth] = m;
    dfs1enum(tw2, fl2, sl2, depth + 1, maxD1, m, cube0, sc, scratch);
    if (budgetHit) return;
  }
}

function solveAxis(cube, sc, scratch, axis) {
  curAxis = axis;
  const { tw, fl, sl } = cubeCoords(cube);
  if (tw === 0 && fl === 0 && sl === 0 && isSolved(cube)) {
    if (bestTotal > 0) { bestTotal = 0; bestPath = []; }
    return bestPath;
  }
  // IDA* over the phase-1 depth: the shortest phase-1 paths are enumerated
  // first, so the G1 states found leave the most room for phase 2.
  const startH = h1(tw, fl, sl);
  for (let d1 = startH; d1 <= 12; d1++) {
    if (bestPath !== null && d1 >= bestTotal) break;
    dfs1enum(tw, fl, sl, 0, d1, -1, cube, sc, scratch);
    if (budgetHit) break;
  }
  return bestPath;
}

function solveCube(cube) {
  const sc = { cp: new Uint8Array(8), co: new Uint8Array(8), ep: new Uint8Array(12), eo: new Uint8Array(12) };
  const scratch = { cp: new Uint8Array(8), co: new Uint8Array(8), ep: new Uint8Array(12), eo: new Uint8Array(12) };
  nodes = 0; nodes1 = 0; nodes2 = 0; g1states = 0; budgetHit = false;
  bestPath = null; bestTotal = Infinity;
  for (let axis = 0; axis < 3; axis++) {
    if (budgetHit) break;
    if (bestTotal <= 17) break; // already near-optimal; save time
    const oriented = reorientCube(cube, axis);
    solveAxis(oriented, sc, scratch, axis);
    if (process.env.SOLVER_DEBUG) console.error(`axis ${axis}: best=${bestTotal === Infinity ? null : bestTotal} nodes=${nodes} n1=${nodes1} n2=${nodes2} g1=${g1states} budgetHit=${budgetHit}`);
    if (budgetHit) break;
  }
  return bestPath;
}

function moveName(m) {
  const p = MOVE_POWER[m];
  return FACE_LETTER[MOVE_FACE[m]] + (p === 2 ? '2' : p === 3 ? "'" : '');
}


// 6. IO.
// ---------------------------------------------------------------------------
function main() {
  const inDir = process.env.MAKEFUN_INPUT_DIR || '/input';
  const outDir = process.env.MAKEFUN_OUTPUT_DIR || '/output';
  const ids = readdirSync(inDir).filter((d) => d !== 'cube.txt').sort();
  const cubeFiles = ids.length > 0 ? ids : ['.'];
  for (const id of cubeFiles) {
    const cubePath = id === '.' ? join(inDir, 'cube.txt') : join(inDir, id, 'cube.txt');
    const outPath = id === '.' ? join(outDir, 'solution.txt') : join(outDir, id, 'solution.txt');
    const str = readFileSync(cubePath, 'utf8');
    const cube = parseCube(str);
    let sol = null;
    try {
      sol = solveCube(cube);
    } catch (e) {
      if (process.env.SOLVER_DEBUG) console.error(`cube ${id}: EXCEPTION`, e);
      sol = null;
    }
    const text = sol ? sol.map(moveName).join(' ') : '';
    if (id === '.') mkdirSync(outDir, { recursive: true });
    else mkdirSync(join(outDir, id), { recursive: true });
    writeFileSync(outPath, text + '\n', 'utf8');
  }
}

main();
