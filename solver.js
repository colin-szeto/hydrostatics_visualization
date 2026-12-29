/* Catamaran hydrostatics solver. SI units throughout (m, kg, N, rad).
   Body axes: x forward from the aft end, y to port from the centreplane, z up from the keel. */
(function (root) {
'use strict';
const G = 9.80665, RHO_AIR = 1.225, NU = { 1025: 1.19e-6, 1000: 1.14e-6 };
const rad = Math.PI / 180;

/* ---------- mesh preparation ---------- */

// Weld coincident vertices so neighbouring CAD faces share edges.
function weld(P, I) {
  let min = [1e99, 1e99, 1e99], max = [-1e99, -1e99, -1e99];
  for (let i = 0; i < P.length; i++) { const k = i % 3; if (P[i] < min[k]) min[k] = P[i]; if (P[i] > max[k]) max[k] = P[i]; }
  const tol = Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2]) * 2e-6 || 1e-9;
  const map = new Map(), V = [], remap = new Uint32Array(P.length / 3);
  for (let i = 0; i < P.length; i += 3) {
    const key = Math.round((P[i] - min[0]) / tol) + ',' + Math.round((P[i + 1] - min[1]) / tol) + ',' + Math.round((P[i + 2] - min[2]) / tol);
    let j = map.get(key);
    if (j === undefined) { j = V.length / 3; map.set(key, j); V.push(P[i], P[i + 1], P[i + 2]); }
    remap[i / 3] = j;
  }
  const T = [];
  for (let i = 0; i < I.length; i += 3) {
    const a = remap[I[i]], b = remap[I[i + 1]], c = remap[I[i + 2]];
    if (a !== b && b !== c && a !== c) T.push(a, b, c);
  }
  return { P: Float64Array.from(V), I: Uint32Array.from(T) };
}

// Make triangle windings consistent within each connected shell, then point them outward.
function orient(mesh) {
  const { P, I } = mesh, n = I.length / 3, nv = P.length / 3, edges = new Map();
  for (let t = 0; t < n; t++) for (let e = 0; e < 3; e++) {
    const a = I[3 * t + e], b = I[3 * t + (e + 1) % 3], k = a < b ? a * nv + b : b * nv + a;
    const l = edges.get(k); if (l) l.push(t); else edges.set(k, [t]);
  }
  const dirOf = (t, a, b) => { for (let e = 0; e < 3; e++) if (I[3 * t + e] === a && I[3 * t + (e + 1) % 3] === b) return 1; return -1; };
  const comp = new Int32Array(n).fill(-1), flip = new Int8Array(n), comps = [];
  for (let s = 0; s < n; s++) {
    if (comp[s] >= 0) continue;
    const id = comps.length, list = [s]; comp[s] = id; flip[s] = 1;
    for (let q = 0; q < list.length; q++) {
      const t = list[q];
      for (let e = 0; e < 3; e++) {
        const a = I[3 * t + e], b = I[3 * t + (e + 1) % 3], l = edges.get(a < b ? a * nv + b : b * nv + a);
        if (l.length !== 2) continue;
        const u = l[0] === t ? l[1] : l[0];
        if (comp[u] >= 0) continue;
        comp[u] = id; flip[u] = dirOf(u, a, b) === 1 ? -flip[t] : flip[t]; list.push(u);
      }
    }
    let pos = 0; for (const t of list) pos += flip[t];
    if (pos < 0) for (const t of list) flip[t] = -flip[t];           // keep the file's majority winding
    const bb = [1e99, 1e99, 1e99, -1e99, -1e99, -1e99];
    for (const t of list) for (let k = 0; k < 9; k++) { const c = P[3 * I[3 * t + (k / 3 | 0)] + k % 3], m = k % 3; if (c < bb[m]) bb[m] = c; if (c > bb[m + 3]) bb[m + 3] = c; }
    let v = 0;                                                        // volume below the shell's own top
    for (const t of list) {
      const [a, b, c] = [I[3 * t] * 3, I[3 * t + 1] * 3, I[3 * t + 2] * 3];
      const az = ((P[b] - P[a]) * (P[c + 1] - P[a + 1]) - (P[c] - P[a]) * (P[b + 1] - P[a + 1])) / 2 * flip[t];
      v += az * ((P[a + 2] + P[b + 2] + P[c + 2]) / 3 - bb[5]);
    }
    comps.push({ list, bb, v });
  }
  const inside = (a, b) => a.bb[0] >= b.bb[0] && a.bb[1] >= b.bb[1] && a.bb[2] >= b.bb[2] && a.bb[3] <= b.bb[3] && a.bb[4] <= b.bb[4] && a.bb[5] <= b.bb[5];
  const total = comps.reduce((s, c) => s + c.v, 0), all = total < 0 ? -1 : 1;
  for (const c of comps) {
    let f = all;
    if (c.v * all < 0 && !comps.some(o => o !== c && o.list.length > 3 && Math.abs(o.v) > Math.abs(c.v) && inside(c, o))) f = -all;
    for (const t of c.list) if (flip[t] * f < 0) { const x = I[3 * t + 1]; I[3 * t + 1] = I[3 * t + 2]; I[3 * t + 2] = x; }
  }
  let open = 0, openZ = Infinity;
  for (const [k, l] of edges) if (l.length === 1) { open++; const b = k % nv, a = (k - b) / nv; openZ = Math.min(openZ, P[3 * a + 2], P[3 * b + 2]); }
  mesh.openEdges = open; mesh.openZ = open ? openZ : null; mesh.shells = comps.length;
  return mesh;
}

// Small bounding-volume tree for "can this face see open water?" tests.
function buildTree(P, I) {
  const n = I.length / 3, cen = new Float64Array(n * 3), ids = Uint32Array.from({ length: n }, (_, i) => i), nodes = [];
  for (let t = 0; t < n; t++) for (let k = 0; k < 3; k++) cen[3 * t + k] = (P[3 * I[3 * t] + k] + P[3 * I[3 * t + 1] + k] + P[3 * I[3 * t + 2] + k]) / 3;
  (function split(lo, hi) {
    const bb = [1e99, 1e99, 1e99, -1e99, -1e99, -1e99], node = { bb, lo, hi, l: null, r: null };
    for (let i = lo; i < hi; i++) for (let v = 0; v < 3; v++) for (let k = 0; k < 3; k++) { const c = P[3 * I[3 * ids[i] + v] + k]; if (c < bb[k]) bb[k] = c; if (c > bb[k + 3]) bb[k + 3] = c; }
    nodes.push(node);
    if (hi - lo > 6) {
      const d = [bb[3] - bb[0], bb[4] - bb[1], bb[5] - bb[2]], ax = d[0] > d[1] ? (d[0] > d[2] ? 0 : 2) : (d[1] > d[2] ? 1 : 2);
      ids.subarray(lo, hi).sort((a, b) => cen[3 * a + ax] - cen[3 * b + ax]);
      const m = (lo + hi) >> 1; node.l = split(lo, m); node.r = split(m, hi);
    }
    return node;
  })(0, n);
  const hit = (ox, oy, oz, dx, dy, dz, self) => {
    const st = [nodes[0]], ix = 1 / dx, iy = 1 / dy, iz = 1 / dz;
    while (st.length) {
      const N = st.pop(), b = N.bb;
      const x1 = (b[0] - ox) * ix, x2 = (b[3] - ox) * ix, y1 = (b[1] - oy) * iy, y2 = (b[4] - oy) * iy, z1 = (b[2] - oz) * iz, z2 = (b[5] - oz) * iz;
      if (Math.min(Math.max(x1, x2), Math.max(y1, y2), Math.max(z1, z2)) < Math.max(0, Math.min(x1, x2), Math.min(y1, y2), Math.min(z1, z2))) continue;
      if (N.l) { st.push(N.l, N.r); continue; }
      for (let i = N.lo; i < N.hi; i++) {
        const t = ids[i]; if (t === self) continue;
        const a = 3 * I[3 * t], c = 3 * I[3 * t + 1], e = 3 * I[3 * t + 2];
        const e1x = P[c] - P[a], e1y = P[c + 1] - P[a + 1], e1z = P[c + 2] - P[a + 2], e2x = P[e] - P[a], e2y = P[e + 1] - P[a + 1], e2z = P[e + 2] - P[a + 2];
        const px = dy * e2z - dz * e2y, py = dz * e2x - dx * e2z, pz = dx * e2y - dy * e2x, det = e1x * px + e1y * py + e1z * pz;
        if (Math.abs(det) < 1e-14) continue;
        const f = 1 / det, tx = ox - P[a], ty = oy - P[a + 1], tz = oz - P[a + 2], u = f * (tx * px + ty * py + tz * pz);
        if (u < 0 || u > 1) continue;
        const qx = ty * e1z - tz * e1y, qy = tz * e1x - tx * e1z, qz = tx * e1y - ty * e1x, v = f * (dx * qx + dy * qy + dz * qz);
        if (v < 0 || u + v > 1) continue;
        if (f * (e2x * qx + e2y * qy + e2z * qz) > 1e-7) return true;
      }
    }
    return false;
  };
  return { cen, hit };
}

const DIRS = (() => { const d = [], n = 46; for (let i = 0; i < n; i++) { const z = 1 - (2 * i + 1) / n, r = Math.sqrt(1 - z * z), a = i * 2.399963 + 0.123; d.push([r * Math.cos(a), r * Math.sin(a), z]); } return d; })();
// Keep only the outer skin. belowOnly also drops faces that can be seen only from above (inside of an open hull).
function outerSkin(mesh, belowOnly) {
  const { P, I } = mesh, tree = buildTree(P, I), keep = [], eps = 1e-5 * bounds(P)[3];
  for (let t = 0; t < I.length / 3; t++) {
    const a = 3 * I[3 * t], b = 3 * I[3 * t + 1], c = 3 * I[3 * t + 2];
    const ux = P[b] - P[a], uy = P[b + 1] - P[a + 1], uz = P[b + 2] - P[a + 2], vx = P[c] - P[a], vy = P[c + 1] - P[a + 1], vz = P[c + 2] - P[a + 2];
    let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx; const l = Math.hypot(nx, ny, nz) || 1; nx /= l; ny /= l; nz /= l;
    const ox = tree.cen[3 * t] + nx * eps, oy = tree.cen[3 * t + 1] + ny * eps, oz = tree.cen[3 * t + 2] + nz * eps;
    let vis = false;
    for (const d of DIRS) {
      if (belowOnly && d[2] > 0) continue;
      if (d[0] * nx + d[1] * ny + d[2] * nz < 0.03) continue;
      if (!tree.hit(ox, oy, oz, d[0], d[1], d[2], t)) { vis = true; break; }
    }
    if (vis) keep.push(I[3 * t], I[3 * t + 1], I[3 * t + 2]);
  }
  return { ...mesh, I: Uint32Array.from(keep) };
}

function bounds(P) {
  const b = [1e99, 1e99, 1e99, -1e99, -1e99, -1e99];
  for (let i = 0; i < P.length; i++) { const k = i % 3; if (P[i] < b[k]) b[k] = P[i]; if (P[i] > b[k + 3]) b[k + 3] = P[i]; }
  return [b[0], b[1], b[2], b[3] - b[0], b[4] - b[1], b[5] - b[2]];
}

// Guess which model axis is length, breadth and height: longest is length, best mirror symmetry is breadth.
function guessAxes(P, I) {
  const b = bounds(P), ext = b.slice(3), L = ext.indexOf(Math.max(...ext)), rest = [0, 1, 2].filter(k => k !== L);
  const score = rest.map(k => {
    const h = new Float64Array(40); let tot = 0;
    for (let t = 0; t < I.length; t += 3) {
      const p = [0, 1, 2].map(v => [0, 1, 2].map(m => P[3 * I[t + v] + m]));
      const u = p[1].map((x, m) => x - p[0][m]), w = p[2].map((x, m) => x - p[0][m]);
      const A = Math.hypot(u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]);
      const lo = Math.min(p[0][k], p[1][k], p[2][k]), hi = Math.max(p[0][k], p[1][k], p[2][k]);
      const u0 = (lo - b[k]) / ext[k] * 40 - 0.01, w0 = Math.max(0.02, (hi - lo) / ext[k] * 40 + 0.02);   // share the area out by overlap
      for (let i = Math.floor(u0); i < u0 + w0; i++) h[Math.max(0, Math.min(39, i))] += A * (Math.min(i + 1, u0 + w0) - Math.max(i, u0)) / w0;
      tot += A;
    }
    let d = 0; for (let i = 0; i < 20; i++) d += Math.abs(h[i] - h[39 - i]);
    return d / tot;
  });
  let B;
  if (Math.abs(score[0] - score[1]) > 0.06) B = rest[score[0] < score[1] ? 0 : 1]; else B = rest.includes(2) ? rest.find(k => k !== 2) : rest[ext[rest[0]] > ext[rest[1]] ? 0 : 1];
  const U = [0, 1, 2].find(k => k !== L && k !== B);
  // The bow is the finer end: less volume-like area near it.
  let lo = 0, hi = 0;
  for (let t = 0; t < I.length; t += 3) {
    const q = [0, 1, 2].map(v => 3 * I[t + v]), c = (P[q[0] + L] + P[q[1] + L] + P[q[2] + L]) / 3, r = (c - b[L]) / ext[L];
    const m = (L + 1) % 3, n = (L + 2) % 3, A = Math.abs((P[q[1] + m] - P[q[0] + m]) * (P[q[2] + n] - P[q[0] + n]) - (P[q[2] + m] - P[q[0] + m]) * (P[q[1] + n] - P[q[0] + n]));
    if (r < 0.04) lo += A; else if (r > 0.96) hi += A;
  }
  return { fwd: (lo >= hi ? '+' : '-') + 'xyz'[L], up: '+' + 'xyz'[U] };
}

/* raw: {P,I} in metres, model axes. o: {fwd,up,scale,mirror,spacing,skin} */
function prepare(raw, o) {
  const ax = s => { const v = [0, 0, 0]; v['xyz'.indexOf(s[1])] = s[0] === '-' ? -1 : 1; return v; };
  const X = ax(o.fwd), Z = ax(o.up);
  if (o.fwd[1] === o.up[1]) throw new Error('Forward and up cannot be the same axis.');
  const Y = [Z[1] * X[2] - Z[2] * X[1], Z[2] * X[0] - Z[0] * X[2], Z[0] * X[1] - Z[1] * X[0]], s = o.scale || 1, n = raw.P.length / 3;
  let P = new Float64Array(raw.P.length), I = raw.I;
  for (let i = 0; i < n; i++) { const p = [raw.P[3 * i], raw.P[3 * i + 1], raw.P[3 * i + 2]]; [X, Y, Z].forEach((e, k) => P[3 * i + k] = s * (e[0] * p[0] + e[1] * p[1] + e[2] * p[2])); }
  let b = bounds(P);
  if (o.mirror) {                                   // one demihull in the file: centre it at +spacing/2, copy to -spacing/2
    const off = o.spacing / 2 - (b[1] + b[4] / 2), Q = new Float64Array(P.length * 2), J = new Uint32Array(I.length * 2);
    for (let i = 0; i < n; i++) { const y = P[3 * i + 1] + off; Q.set([P[3 * i], y, P[3 * i + 2]], 3 * i); Q.set([P[3 * i], -y, P[3 * i + 2]], 3 * (n + i)); }
    for (let t = 0; t < I.length; t += 3) { J.set([I[t], I[t + 1], I[t + 2]], t); J.set([I[t] + n, I[t + 2] + n, I[t + 1] + n], I.length + t); }
    P = Q; I = J; b = bounds(P);
  }
  for (let i = 0; i < P.length; i += 3) { P[i] -= b[0]; P[i + 1] -= b[1] + b[4] / 2; P[i + 2] -= b[2]; }
  let mesh = orient(weld(P, I)); const notes = [];
  if (!mesh.I.length) throw new Error('No surfaces were found in this file.');
  const H = b[5], vol = m => hydro(m, 0, 0, H * 1.0001).V, v0 = vol(mesh);
  let skin = o.skin || 'auto', used = 'drawn';
  if (skin === 'auto' && mesh.I.length / 3 <= 250000) {
    const outer = outerSkin(mesh, false), v1 = vol(outer);
    if (v1 > v0 * 1.03 && closure(outer) < 0.03) { mesh = outer; used = 'outer'; notes.push('Internal faces were found and ignored, so buoyancy uses the outer skin only.'); }
    if (mesh.openEdges === 0 || used === 'drawn') {
      const op = outerSkin(mesh, true), v2 = vol(op);
      if (v2 > vol(mesh) * 2) { mesh = op; used = 'open'; notes.push('The hull looks like an open-topped shell, so only its outside surface is used.'); }
    }
  } else if (skin === 'outer') { mesh = outerSkin(mesh, false); used = 'outer'; }
  else if (skin === 'open') { mesh = outerSkin(mesh, true); used = 'open'; }
  if (skin === 'auto' && mesh.I.length / 3 > 250000) notes.push('Very detailed mesh: the check for internal faces was skipped.');
  if (used !== 'drawn') { const m = edgesOpen(mesh); mesh.openEdges = m.n; mesh.openZ = m.z; }
  // Only holes low in the model matter for buoyancy.
  mesh.bounds = [0, -b[4] / 2, 0, b[3], b[4], H];
  mesh.notes = notes; mesh.used = used; mesh.volume = vol(mesh);
  if (!(mesh.volume > 0)) throw new Error('The surfaces do not enclose a volume. Check the up direction, or export the hull as a solid.');
  mesh.wetDeck = wetDeck(mesh);
  mesh.sections = sections(mesh, 61);
  return mesh;
}
function edgesOpen(mesh) {
  const { P, I } = mesh, nv = P.length / 3, m = new Map(); let n = 0, z = Infinity;
  for (let t = 0; t < I.length; t += 3) for (let e = 0; e < 3; e++) { const a = I[t + e], b = I[t + (e + 1) % 3], k = a < b ? a * nv + b : b * nv + a; m.set(k, (m.get(k) || 0) + 1); }
  for (const [k, c] of m) if (c === 1) { n++; const b = k % nv, a = (k - b) / nv; z = Math.min(z, P[3 * a + 2], P[3 * b + 2]); }
  return { n, z: n ? z : null };
}
function closure(mesh) {
  const { P, I } = mesh; let s = 0, t = 0;
  for (let k = 0; k < I.length; k += 3) { const a = 3 * I[k], b = 3 * I[k + 1], c = 3 * I[k + 2], A = (P[b] - P[a]) * (P[c + 1] - P[a + 1]) - (P[c] - P[a]) * (P[b + 1] - P[a + 1]); s += A; t += Math.abs(A); }
  return Math.abs(s) / (t || 1);
}
// Lowest point of the structure on the centreline, and how far forward it reaches.
function wetDeck(mesh) {
  const { P, I, bounds: b } = mesh, L = b[3], y0 = 1.234e-4 * b[4], hits = [];
  for (let s = 0; s < 80; s++) {
    const x = L * (s + 0.5) / 80; let zmin = Infinity;
    for (let t = 0; t < I.length; t += 3) {
      const a = 3 * I[t], c = 3 * I[t + 1], e = 3 * I[t + 2];
      if (Math.min(P[a], P[c], P[e]) > x || Math.max(P[a], P[c], P[e]) < x || Math.min(P[a + 1], P[c + 1], P[e + 1]) > y0 || Math.max(P[a + 1], P[c + 1], P[e + 1]) < y0) continue;
      const D = (P[c + 1] - P[e + 1]) * (P[a] - P[e]) + (P[e] - P[c]) * (P[a + 1] - P[e + 1]); if (Math.abs(D) < 1e-14) continue;
      const u = ((P[c + 1] - P[e + 1]) * (x - P[e]) + (P[e] - P[c]) * (y0 - P[e + 1])) / D, v = ((P[e + 1] - P[a + 1]) * (x - P[e]) + (P[a] - P[e]) * (y0 - P[e + 1])) / D;
      if (u < -1e-9 || v < -1e-9 || u + v > 1 + 1e-9) continue;
      zmin = Math.min(zmin, u * P[a + 2] + v * P[c + 2] + (1 - u - v) * P[e + 2]);
    }
    if (zmin < Infinity) hits.push([x, zmin]);
  }
  if (hits.length < 4) return null;
  return { z: Math.min(...hits.map(h => h[1])), xFwd: hits[hits.length - 1][0] };
}

// True when the forward end is clearly the fuller one, so the model is probably back to front.
function backwards(mesh) {
  // Compare hull width near each end, at several heights below the bridge deck: a bow is narrow even where it is deep, a stern is wide even where it is shallow.
  const wd = mesh.wetDeck, H = mesh.bounds[5], ref = wd && wd.z > 0.15 * H ? wd.z : 0.8 * H, n = mesh.sections.length, m = Math.round(n * 0.15); let aft = 0, fore = 0;
  for (const u of [0.45, 0.6, 0.75, 0.9]) for (let i = 0; i < m; i++) { aft += cut(mesh.sections[i], u * ref).b; fore += cut(mesh.sections[n - 1 - i], u * ref).b; }
  return fore > aft * 1.05;
}

/* ---------- hydrostatics by surface integrals over the wetted skin ----------
   Heights are measured from the water surface, so the waterplane cap contributes nothing
   and hulls without a deck still integrate correctly until water reaches an open edge. */
function axes(phi, th) {
  const sp = Math.sin(phi), cp = Math.cos(phi), st = Math.sin(th), ct = Math.cos(th);
  const n = [-st, sp * ct, cp * ct], e1 = [ct, st * sp, st * cp];
  return { n, e1, e2: [n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]] };
}
function project(mesh, phi, th) {
  const { P } = mesh, A = axes(phi, th), n = P.length / 3, Q = new Float64Array(P.length);
  for (let i = 0; i < n; i++) { const x = P[3 * i], y = P[3 * i + 1], z = P[3 * i + 2]; Q[3 * i] = A.e1[0] * x + A.e1[1] * y + A.e1[2] * z; Q[3 * i + 1] = A.e2[0] * x + A.e2[1] * y + A.e2[2] * z; Q[3 * i + 2] = A.n[0] * x + A.n[1] * y + A.n[2] * z; }
  return Q;
}
const buf = new Float64Array(12);
function integrate(Q, I, d) {
  let V = 0, Ma = 0, Mb = 0, Ms = 0, A = 0, Fa = 0, Fb = 0, Iaa = 0, Ibb = 0, S = 0, amin = 1e99, amax = -1e99, bmin = 1e99, bmax = -1e99;
  const tri = (a0, b0, s0, a1, b1, s1, a2, b2, s2) => {
    const ua = a1 - a0, ub = b1 - b0, us = s1 - s0, va = a2 - a0, vb = b2 - b0, vs = s2 - s0;
    const nz = ua * vb - ub * va, w = nz / 2, sa = a0 + a1 + a2, sb = b0 + b1 + b2, ss = s0 + s1 + s2;
    S += Math.sqrt((ub * vs - us * vb) ** 2 + (us * va - ua * vs) ** 2 + nz * nz) / 2;
    V += w * ss / 3; Ma += w * (sa * ss + a0 * s0 + a1 * s1 + a2 * s2) / 12; Mb += w * (sb * ss + b0 * s0 + b1 * s1 + b2 * s2) / 12;
    Ms += w * (ss * ss + s0 * s0 + s1 * s1 + s2 * s2) / 24;
    A -= w; Fa -= w * sa / 3; Fb -= w * sb / 3; Iaa -= w * (sa * sa + a0 * a0 + a1 * a1 + a2 * a2) / 12; Ibb -= w * (sb * sb + b0 * b0 + b1 * b1 + b2 * b2) / 12;
  };
  const touch = v => { const a = Q[v], b = Q[v + 1]; if (a < amin) amin = a; if (a > amax) amax = a; if (b < bmin) bmin = b; if (b > bmax) bmax = b; };
  for (let t = 0; t < I.length; t += 3) {
    const i = 3 * I[t], j = 3 * I[t + 1], k = 3 * I[t + 2], s0 = Q[i + 2] - d, s1 = Q[j + 2] - d, s2 = Q[k + 2] - d;
    if (s0 >= 0 && s1 >= 0 && s2 >= 0) continue;
    if (s0 === 0) touch(i); if (s1 === 0) touch(j); if (s2 === 0) touch(k);
    if (s0 <= 0 && s1 <= 0 && s2 <= 0) { tri(Q[i], Q[i + 1], s0, Q[j], Q[j + 1], s1, Q[k], Q[k + 1], s2); continue; }
    let m = 0;
    for (let e = 0; e < 3; e++) {
      const p = e === 0 ? i : e === 1 ? j : k, q = e === 0 ? j : e === 1 ? k : i, sp = e === 0 ? s0 : e === 1 ? s1 : s2, sq = e === 0 ? s1 : e === 1 ? s2 : s0;
      if (sp <= 0) { buf[m++] = Q[p]; buf[m++] = Q[p + 1]; buf[m++] = sp; }
      if (sp * sq < 0) {
        const f = sp / (sp - sq), a = Q[p] + f * (Q[q] - Q[p]), b = Q[p + 1] + f * (Q[q + 1] - Q[p + 1]);
        buf[m++] = a; buf[m++] = b; buf[m++] = 0;
        if (a < amin) amin = a; if (a > amax) amax = a; if (b < bmin) bmin = b; if (b > bmax) bmax = b;
      }
    }
    for (let v = 6; v < m; v += 3) tri(buf[0], buf[1], buf[2], buf[v - 3], buf[v - 2], buf[v - 1], buf[v], buf[v + 1], buf[v + 2]);
  }
  const af = A > 1e-12 ? Fa / A : 0, bf = A > 1e-12 ? Fb / A : 0;
  return { V, a: Ma / V, b: Mb / V, s: Ms / V, A, af, bf, IL: Iaa - A * af * af, IT: Ibb - A * bf * bf, S, amin, amax, bmin, bmax };
}
function hydro(mesh, phi, th, d) { return integrate(project(mesh, phi, th), mesh.I, d); }

function solveDepth(Q, I, V0, guess) {
  let lo = 1e99, hi = -1e99; for (let i = 2; i < Q.length; i += 3) { if (Q[i] < lo) lo = Q[i]; if (Q[i] > hi) hi = Q[i]; }
  let d = guess > lo && guess < hi ? guess : (lo + hi) / 2, h;
  for (let it = 0; it < 60; it++) {
    h = integrate(Q, I, d); const e = h.V - V0;
    if (Math.abs(e) < 1e-8 * V0 || hi - lo < 1e-10) break;
    if (e > 0) hi = d; else lo = d;
    let nd = h.A > 1e-9 ? d - e / h.A : (lo + hi) / 2;
    if (!(nd > lo && nd < hi)) nd = (lo + hi) / 2;
    d = nd;
  }
  return { d, h };
}
// Float the hull at a fixed heel: match displacement, then trim until buoyancy sits under the weight.
function floatAt(mesh, phi, V0, cg, freeTrim, g0) {
  let th = g0 ? g0.th : 0, d = g0 ? g0.d : NaN, last = null, r;
  const at = th => {
    const Q = project(mesh, phi, th), s = solveDepth(Q, mesh.I, V0, d), A = axes(phi, th), dot = e => e[0] * cg[0] + e[1] * cg[1] + e[2] * cg[2];
    d = s.d; return { th, d: s.d, h: s.h, f: s.h.a - dot(A.e1), GZ: dot(A.e2) - s.h.b, gs: dot(A.n) - s.d };
  };
  r = at(th);
  if (!freeTrim) return { ...r, ok: true };
  const L = mesh.bounds[3]; let a = null, b = null;
  for (let it = 0; it < 30 && Math.abs(r.f) > 1e-6 * L; it++) {
    if (r.f < 0) a = r; else b = r;
    const GML = r.h.IL / r.h.V + r.h.s - r.gs; let step = GML > 0.02 * L ? -r.f / GML : -Math.sign(r.f) * 0.05;
    step = Math.max(-0.12, Math.min(0.12, step)); let nt = r.th + step;
    if (a && b && !(nt > Math.min(a.th, b.th) && nt < Math.max(a.th, b.th))) nt = (a.th + b.th) / 2;
    if (Math.abs(nt) > 1.2) return { ...r, ok: false };
    r = at(nt);
  }
  return { ...r, ok: Math.abs(r.f) < 1e-3 * L };
}

/* ---------- sections (even keel) ---------- */
function sections(mesh, n) {
  const { P, I, bounds: b } = mesh, L = b[3], out = [];
  for (let s = 0; s < n; s++) {
    const x = L * Math.min(0.99999, Math.max(0.00001, s / (n - 1))) + 1.7e-7 * L, seg = [];
    for (let t = 0; t < I.length; t += 3) {
      const q = [3 * I[t], 3 * I[t + 1], 3 * I[t + 2]], w = [P[q[0]] - x, P[q[1]] - x, P[q[2]] - x];
      if ((w[0] > 0 && w[1] > 0 && w[2] > 0) || (w[0] < 0 && w[1] < 0 && w[2] < 0)) continue;
      const pts = [];
      for (let e = 0; e < 3; e++) { const f = (e + 1) % 3; if (w[e] * w[f] < 0) { const u = w[e] / (w[e] - w[f]); pts.push(P[q[e] + 1] + u * (P[q[f] + 1] - P[q[e] + 1]), P[q[e] + 2] + u * (P[q[f] + 2] - P[q[e] + 2])); } }
      if (pts.length !== 4) continue;
      const nz = (P[q[1]] - P[q[0]]) * (P[q[2] + 1] - P[q[0] + 1]) - (P[q[2]] - P[q[0]]) * (P[q[1] + 1] - P[q[0] + 1]);
      pts.push(Math.sign(nz)); seg.push(pts);
    }
    out.push({ x, seg });
  }
  return out;
}
// Port-side immersed section at waterline z = d.
function cut(sec, d) {
  d += 1.37e-7;                                     // keeps the plane off mesh vertices
  let A = 0, yA = 0, lo = 1e99, hi = -1e99, zmin = 1e99, all = 0;
  for (let [y0, z0, y1, z1, sg] of sec.seg) {
    z0 -= d; z1 -= d;
    if (z0 >= 0 && z1 >= 0) continue;
    if (z0 * z1 < 0) { const f = z0 / (z0 - z1), y = y0 + f * (y1 - y0); if (y > 0) { if (y < lo) lo = y; if (y > hi) hi = y; } if (z0 > 0) { y0 = y; z0 = 0; } else { y1 = y; z1 = 0; } }
    const a = -(z0 + z1) / 2 * Math.abs(y1 - y0) * -sg; all += a;
    if (y0 + y1 > 0) { A += a; yA += a * (y0 + y1) / 2; zmin = Math.min(zmin, z0, z1); }
  }
  if (hi > 0 && !(hi > lo)) lo = 0;                 // this section crosses the centreline
  return { A: Math.max(0, A), all: Math.max(0, all), y: A > 0 ? yA / A : 0, b: hi > lo ? hi - lo : 0, yi: lo, yo: hi, T: zmin < 1e98 ? -zmin : 0 };
}

function coefficients(mesh, d, h) {
  const c = mesh.sections.map(s => cut(s, d)), Am = Math.max(...c.map(s => s.all)), bw = Math.max(...c.map(s => s.b)), L = h.amax - h.amin;
  const T = Math.max(...c.map(s => s.T));
  return { L, bw, T, Am, Cb: h.V / (L * 2 * bw * T), Cm: Am / (2 * bw * T), Cp: h.V / (L * Am), Cw: h.A / (L * 2 * bw) };
}

/* ---------- resistance ---------- */
function resistance(mesh, up, o) {
  const { P, I } = mesh, { d, h, co } = up, rho = o.rho, nu = NU[rho] || 1.17e-6, L = co.L;
  // Source strength of one demihull on a centreplane grid (Michell thin-ship theory).
  const nx = 160, nz = 16, x0 = h.amin, dx = L / nx, dz = d / nz, src = new Float64Array(nx * nz), tr = new Float64Array(nz);
  let At = 0, Tt = 0;
  const put = (x, s, w, transom) => {
    const w0 = Math.min(nz - 1.001, Math.max(0, -s / dz - 0.5)), k = w0 | 0, fz = w0 - k;
    if (transom) { tr[k] += w * (1 - fz); tr[k + 1] += w * fz; return; }
    const u0 = Math.min(nx - 1.001, Math.max(0, (x - x0) / dx - 0.5)), i = u0 | 0, fx = u0 - i;
    src[k * nx + i] += w * (1 - fx) * (1 - fz); src[k * nx + i + 1] += w * fx * (1 - fz); src[(k + 1) * nx + i] += w * (1 - fx) * fz; src[(k + 1) * nx + i + 1] += w * fx * fz;
  };
  const rec = (p, q, r, w, tm, lv) => {
    const ex = Math.max(p[0], q[0], r[0]) - Math.min(p[0], q[0], r[0]), ez = Math.max(p[1], q[1], r[1]) - Math.min(p[1], q[1], r[1]);
    if (lv > 11 || (ex < dx && ez < dz)) return put((p[0] + q[0] + r[0]) / 3, (p[1] + q[1] + r[1]) / 3, w, tm);
    const m = (u, v) => [(u[0] + v[0]) / 2, (u[1] + v[1]) / 2], len = (u, v) => ((u[0] - v[0]) / dx) ** 2 + ((u[1] - v[1]) / dz) ** 2, a = len(p, q), b = len(q, r), c = len(r, p);
    if (a >= b && a >= c) { const k = m(p, q); rec(p, k, r, w / 2, tm, lv + 1); rec(k, q, r, w / 2, tm, lv + 1); }
    else if (b >= c) { const k = m(q, r); rec(p, q, k, w / 2, tm, lv + 1); rec(p, k, r, w / 2, tm, lv + 1); }
    else { const k = m(r, p); rec(p, q, k, w / 2, tm, lv + 1); rec(k, q, r, w / 2, tm, lv + 1); }
  };
  for (let t = 0; t < I.length; t += 3) {
    const v = [0, 1, 2].map(k => [P[3 * I[t + k]], P[3 * I[t + k] + 1], P[3 * I[t + k] + 2] - d]);
    if (v[0][1] + v[1][1] + v[2][1] <= 0 || (v[0][2] >= 0 && v[1][2] >= 0 && v[2][2] >= 0)) continue;
    const poly = [];
    for (let e = 0; e < 3; e++) { const p = v[e], q = v[(e + 1) % 3]; if (p[2] <= 0) poly.push(p); if (p[2] * q[2] < 0) { const f = p[2] / (p[2] - q[2]); poly.push(p.map((c, k) => k === 2 ? 0 : c + f * (q[k] - c))); } }
    for (let k = 2; k < poly.length; k++) {
      const [p, q, r] = [poly[0], poly[k - 1], poly[k]], u = q.map((c, m) => c - p[m]), w = r.map((c, m) => c - p[m]);
      const Nx = (u[1] * w[2] - u[2] * w[1]) / 2, Ny = (u[2] * w[0] - u[0] * w[2]) / 2, Nz = (u[0] * w[1] - u[1] * w[0]) / 2, A = Math.hypot(Nx, Ny, Nz); if (!A) continue;
      const tm = Nx / A < -0.85 && (p[0] + q[0] + r[0]) / 3 < x0 + 0.04 * L;
      if (tm) { At -= Nx; Tt = Math.max(Tt, -p[2], -q[2], -r[2]); }
      if (Math.abs(Nx) > 1e-12) rec([p[0], p[2]], [q[0], q[2]], [r[0], r[2]], Nx / 2, tm, 0);
    }
  }
  if (At < 0.02 * co.Am / 2) At = 0;
  const sep = 2 * up.yh, Vd = h.V / 2, form = Math.max(1, 3.03 * Math.pow(L / Math.cbrt(Vd), -0.4)), Aair = frontal(mesh, d);
  const at = U => {
    if (U < 1e-6) return { U, Rf: 0, Rw: 0, Rt: 0, Ra: 0, hull: 0, total: 0, Pe: 0, Fn: 0, Rn: 0 };
    const k0 = G / (U * U), Fn = U / Math.sqrt(G * L); let sum = 0;
    const FnT = At ? U / Math.sqrt(G * Tt) : 0, hol = At ? Math.SQRT2 * FnT * Tt : 0;
    // Sum over wave directions with sec(th) = cosh(u). Steps shrink where the waves along the hull change quickly, so the sum stays smooth from speed to speed.
    const col = new Float64Array(nx);
    for (let u = 0; u < 9;) {
      const du = Math.min(0.025, 0.5 / (k0 * L * Math.sinh(u + 0.0125) + 1e-9)), m = u + du / 2, sc = Math.cosh(m), sh = Math.sinh(m), kx = k0 * sc, kz = k0 * sc * sc; u += du;
      const taper = Math.exp(-((kx * dx / 1.4) ** 6)); if (taper < 1e-4 || kz * dz * 0.5 > 16) break;      // waves too short for the hull grid fade out instead of stopping dead
      let re = 0, im = 0; const cs = Math.cos(kx * dx), sn = Math.sin(kx * dx), qh = kx * hol / 2, si = qh > 1e-6 ? Math.sin(qh) / qh : 1, ph = -kx * hol / 2 - kx * dx / 2, cp = Math.cos(ph) * si, sp = Math.sin(ph) * si; col.fill(0);
      for (let k = 0; k < nz; k++) { const e = Math.exp(-kz * (k + 0.5) * dz); if (e < 1e-9) break; const o = k * nx; for (let j = 0; j < nx; j++) col[j] += src[o + j] * e; if (At) { re += tr[k] * e * cp; im += tr[k] * e * sp; } }
      let c = 1, s = 0; for (let j = 0; j < nx; j++) { re += col[j] * c; im += col[j] * s; const c2 = c * cs - s * sn; s = s * cs + c * sn; c = c2; }
      const half = k0 * sep * (sc * sc + sh * sh) * du / 2, avg = half > 1e-6 ? Math.sin(half) / half : 1;        // twin-hull interference, averaged exactly over the step
      sum += (re * re + im * im) * 2 * (1 + Math.cos(k0 * sep * sc * sh) * avg) * taper * sc * sc * du;
    }
    const Rw = 4 * rho * G * G / (Math.PI * U * U) * sum;
    const Rn = U * L / nu, Cf = 0.075 / (Math.log10(Rn) - 2) ** 2, q = 0.5 * rho * U * U;
    const Rf = q * h.S * (Cf * form + o.ca);
    let Rt = 0; if (At) { const FT = U / Math.sqrt(2 * G * At / (co.bw * (1 + co.Cw))); Rt = FT < 5 ? 2 * q * At * 0.2 * (1 - 0.2 * FT) : 0; }
    const Ra = 0.5 * RHO_AIR * o.cd * Aair * (U + o.wind) ** 2, hull = Rf + Rw + Rt;
    return { U, Fn, Rn, Rf, Rw, Rt, Ra, hull, total: hull + Ra, Pe: (hull + Ra) * U };
  };
  return { at, form, Aair, At: 2 * At, S: h.S, wake: { src, tr, nx, nz, x0, dx, dz, L, yh: up.yh, b: co.bw, Tt: At ? Tt : 0 } };
}
/* Steady wave pattern behind the hull at speed U, from the same sources as the wave resistance.
   Each strip of hull trails free waves of every direction th; the small non-wave rise right beside the hull is left out.
   Returns heights on a half plane (y >= 0), rows along y, x running from ahead of the bow to astern. */
function waveField(w, U, n) {
  const { nx: gx, ny: gy } = n, k0 = G / (U * U), X0 = w.x0 + w.L * 1.35, dX = 3.05 * w.L / (gx - 1), dY = 1.45 * w.L / (gy - 1), Z = new Float32Array(gx * gy), prof = new Float64Array(gx), NT = 240, tm = 1.52, cell = Math.max(dX, dY);
  const step = 2, xs = [], ks = []; for (let j = 0; j < w.nx; j += step) xs.push(w.x0 + (j + step / 2) * w.dx);
  const nh = 10, hol = w.Tt ? Math.max(w.dx * 4, Math.SQRT2 * U * Math.sqrt(w.Tt / G)) : 0; if (hol) for (let i = 0; i < nh; i++) xs.push(w.x0 - (i + 0.5) / nh * hol);
  const yp = w.yh + w.b / 2 + 0.01 * w.L;
  for (let i = 0; i < NT; i++) {
    const th = (i + 0.5) / NT * tm, sc = 1 / Math.cos(th), kx = k0 * sc, kt = k0 * sc * sc, ky = kt * Math.sin(th), taper = Math.exp(-((kt * cell / 1.1) ** 4)); if (taper < 1e-3) break;
    const s = new Float64Array(xs.length), m = w.nx / step; let trS = 0;
    for (let k = 0; k < w.nz; k++) { const e = Math.exp(-kt * (k + 0.5) * w.dz); if (e < 1e-8) break; for (let j = 0; j < m; j++) s[j] += e * (w.src[k * w.nx + 2 * j] + w.src[k * w.nx + 2 * j + 1]); trS += e * w.tr[k]; }
    for (let j = m; j < xs.length; j++) s[j] = trS / nh;
    const wt = 4 * k0 / Math.PI * sc * sc * sc * taper * Math.min(1, (tm - th) / 0.3) ** 2 * tm / NT, cy = new Float64Array(gy); for (let r = 0; r < gy; r++) cy[r] = Math.cos(ky * (r * dY - w.yh)) + Math.cos(ky * (r * dY + w.yh)); const cp = Math.cos(ky * (yp - w.yh)) + Math.cos(ky * (yp + w.yh));
    for (let c = 0; c < gx; c++) {
      const x = X0 - c * dX; let v = 0;
      for (let j = 0; j < xs.length; j++) { const u = kx * (xs[j] - x); if (u < -1.6 || !s[j]) continue; v += s[j] * Math.cos(u) * (u > 1.6 ? 1 : 0.5 + 0.5 * Math.sin(u * Math.PI / 3.2)); }   // eased in over a short distance at each source
      v *= wt; prof[c] += v * cp; for (let r = 0; r < gy; r++) Z[r * gx + c] += v * cy[r];
    }
  }
  return { Z, prof: Float32Array.from(prof), X0, dX, dY, gx, gy, U, lambda: 2 * Math.PI / k0 };
}
// Silhouette area above water seen from ahead.
function frontal(mesh, d) {
  const { P, I, bounds: b } = mesh, ny = 240, H = b[5] - d, nz = Math.max(8, Math.min(200, Math.round(ny * H / b[4]))), g = new Uint8Array(ny * nz), hy = b[4] / ny, hz = H / nz;
  for (let t = 0; t < I.length; t += 3) {
    const q = [0, 1, 2].map(k => [(P[3 * I[t + k] + 1] - b[1]) / hy, (P[3 * I[t + k] + 2] - d) / hz]);
    const D = (q[1][0] - q[0][0]) * (q[2][1] - q[0][1]) - (q[2][0] - q[0][0]) * (q[1][1] - q[0][1]); if (Math.abs(D) < 1e-9) continue;
    const i0 = Math.max(0, Math.floor(Math.min(q[0][0], q[1][0], q[2][0]))), i1 = Math.min(ny - 1, Math.ceil(Math.max(q[0][0], q[1][0], q[2][0]))), j0 = Math.max(0, Math.floor(Math.min(q[0][1], q[1][1], q[2][1]))), j1 = Math.min(nz - 1, Math.ceil(Math.max(q[0][1], q[1][1], q[2][1])));
    for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { if (g[j * ny + i]) continue; const x = i + 0.5 - q[0][0], y = j + 0.5 - q[0][1], u = (x * (q[2][1] - q[0][1]) - (q[2][0] - q[0][0]) * y) / D, v = ((q[1][0] - q[0][0]) * y - x * (q[1][1] - q[0][1])) / D; if (u >= 0 && v >= 0 && u + v <= 1) g[j * ny + i] = 1; }
  }
  let n = 0; for (const c of g) n += c; return n * hy * hz;
}

/* ---------- wave motions: 3-degree strip model, each demihull at its own transverse position ---------- */
const cx = { m: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], a: (a, b) => [a[0] + b[0], a[1] + b[1]], s: (a, k) => [a[0] * k, a[1] * k], d: (a, b) => { const n = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n]; } };
function solve3(M, r) {
  M = M.map((row, i) => [...row, r[i]]);
  for (let i = 0; i < 3; i++) {
    let p = i; for (let k = i + 1; k < 3; k++) if (Math.hypot(...M[k][i]) > Math.hypot(...M[p][i])) p = k; [M[i], M[p]] = [M[p], M[i]];
    for (let k = 0; k < 3; k++) if (k !== i) { const f = cx.d(M[k][i], M[i][i]); for (let j = i; j < 4; j++) M[k][j] = cx.a(M[k][j], cx.s(cx.m(f, M[i][j]), -1)); }
  }
  return M.map((row, i) => cx.d(row[3], row[i]));
}
function seakeeping(mesh, up, o) {
  const { d, h, V0, cg, GMt, GMl } = up, rho = o.rho, yh = up.yh, strips = [], m = rho * V0;
  const secs = mesh.sections.map(s => ({ x: s.x, ...cut(s, d) })), dx = secs[1].x - secs[0].x;
  for (const s of secs) if (s.b > 1e-4 && s.A > 1e-6) {
    const H0 = s.b / (2 * s.T), sg = Math.min(1.2, Math.max(0.3, s.A / (s.b * s.T))), r = (H0 - 1) / (H0 + 1), c1 = 3 + 4 * sg / Math.PI + (1 - 4 * sg / Math.PI) * r * r;
    const a3 = (-c1 + 3 + Math.sqrt(Math.max(0, 9 - 2 * c1))) / c1, a1 = r * (a3 + 1), C = ((1 + a1) ** 2 + 3 * a3 * a3) / (1 + a1 + a3) ** 2;   // Lewis-form added mass
    strips.push({ x: s.x - cg[0], b: s.b, t: s.A / s.b, a: rho * Math.PI / 8 * s.b * s.b * Math.min(3, C) });
  }
  if (strips.length < 3) throw new Error('Too little of the hull is under water at this loading.');
  const kxx = o.kxx * mesh.bounds[4], kyy = o.kyy * mesh.bounds[3], M = [m, m * kxx * kxx, m * kyy * kyy];
  let c44 = 0, c55 = 0, a33 = 0, a44 = 0, a55 = 0, c33 = 0;
  for (const s of strips) { const k = rho * G * s.b * dx * 2; c33 += k; c44 += k * yh * yh; c55 += k * s.x * s.x; a33 += 2 * s.a * dx; a44 += 2 * s.a * dx * yh * yh; a55 += 2 * s.a * dx * s.x * s.x; }
  const C = [rho * G * h.A, m * G * GMt, m * G * GMl], fix = [C[0] - c33, C[1] - c44, C[2] - c55], In = [M[0] + a33, M[1] + a44, M[2] + a55];
  const Tn = In.map((v, i) => C[i] > 0 ? 2 * Math.PI * Math.sqrt(v / C[i]) : Infinity), extra = In.map((v, i) => C[i] > 0 ? 2 * o.damp * Math.sqrt(v * C[i]) : 0);
  const rao = (w, beta, U) => {
    const k = w * w / G, we = w - k * U * Math.cos(beta), ae = Math.max(1e-3, Math.abs(we));
    const K = [0, 1, 2].map(() => [0, 1, 2].map(() => [0, 0])), F = [[0, 0], [0, 0], [0, 0]];
    const add = (s, y, wt, end) => {
      const g = [1, y, -s.x], gp = [0, 0, -1], Ab = 2 * Math.sin(Math.min(Math.PI / 2, ae * ae * s.b / (2 * G))) * Math.exp(-ae * ae * s.t / G), N = rho * G * G * Ab * Ab / (ae ** 3);
      const ph = -k * (s.x * Math.cos(beta) + y * Math.sin(beta)), e = Math.exp(-k * s.t), z = [e * Math.cos(ph), e * Math.sin(ph)], vw = [-w * z[1], w * z[0]];
      for (let i = 0; i < 3; i++) {
        // operator acting on relative velocity v: N g v + D/Dt(a v), integrated by parts along the hull
        const op = v => end ? cx.s(v, U * g[i] * s.a) : cx.a(cx.s(v, wt * (N * g[i] + U * gp[i] * s.a)), cx.m([0, we * wt * g[i] * s.a], v));
        for (let j = 0; j < 3; j++) { K[i][j] = cx.a(K[i][j], op([-U * gp[j], we * g[j]])); if (!end) K[i][j][0] += rho * G * s.b * wt * g[i] * g[j]; }
        F[i] = cx.a(F[i], op(vw)); if (!end) F[i] = cx.a(F[i], cx.s(z, rho * G * s.b * wt * g[i]));
      }
    };
    for (const y of [yh, -yh]) { for (const s of strips) add(s, y, dx, false); add(strips[0], y, 1, true); }
    for (let i = 0; i < 3; i++) { K[i][i][0] += fix[i] - we * we * M[i]; K[i][i][1] += we * extra[i]; }
    return { we, eta: solve3(K, F), k };
  };
  const mag = z => Math.hypot(z[0], z[1]);
  const wd = mesh.wetDeck && mesh.wetDeck.z > d ? { x: mesh.wetDeck.xFwd - cg[0], c: mesh.wetDeck.z - d } : null;
  // Bretschneider sea: significant single amplitudes.
  const sea = (Hs, Tp, beta, U) => {
    const wp = 2 * Math.PI / Tp, n = 140, m0 = [0, 0, 0], m2 = [0, 0, 0]; let rel = 0, acc = 0; const w0 = 0.45 * wp, dw = 4.2 * wp / n;
    for (let i = 0; i < n; i++) {
      const w = w0 + (i + 0.5) * dw, S = 5 / 16 * Hs * Hs * wp ** 4 / w ** 5 * Math.exp(-1.25 * (wp / w) ** 4) * dw, r = rao(w, beta, U);
      for (let j = 0; j < 3; j++) { const q = mag(r.eta[j]) ** 2 * S; m0[j] += q; m2[j] += q * r.we * r.we; }
      acc += mag(r.eta[0]) ** 2 * S * r.we ** 4;
      if (wd) { const ph = -r.k * wd.x * Math.cos(beta), v = cx.a(cx.a(r.eta[0], cx.s(r.eta[2], -wd.x)), [-Math.cos(ph), -Math.sin(ph)]); rel += mag(v) ** 2 * S; }
    }
    const sig = v => 2 * Math.sqrt(v);
    return { heave: sig(m0[0]), roll: sig(m0[1]) / rad, pitch: sig(m0[2]) / rad, vHeave: sig(m2[0]), vRoll: sig(m2[1]) / rad, vPitch: sig(m2[2]) / rad, acc: sig(acc), rel };
  };
  // One hull's added mass, and its wave-making damping at frequency w, for the time simulation.
  const hullC = w => strips.reduce((t, s) => { const A = 2 * Math.sin(Math.min(Math.PI / 2, w * w * s.b / (2 * G))) * Math.exp(-w * w * s.t / G); return t + rho * G * G * A * A / w ** 3 * dx; }, 0);
  return { rao, sea, Tn, wd, mag, hullA: a33 / 2, hullC, Ixx: M[1] };
}

/* ---------- everything for one set of inputs ---------- */
function analyse(mesh, o) {
  const [, , , LOA, BOA, H] = mesh.bounds, rho = o.rho, Vtot = mesh.volume, warn = [...mesh.notes];
  let V0;
  if (o.mode === 'draft') { if (!(o.draft > 0 && o.draft < H)) throw new Error(`Draft must be between 0 and the hull height, ${H.toFixed(2)} m.`); V0 = hydro(mesh, 0, 0, o.draft).V; }
  else { V0 = o.disp / rho; if (!(V0 > 0)) throw new Error('Enter a displacement above zero.'); if (V0 >= Vtot * 0.999) throw new Error(`This hull floats at most ${Math.floor(Vtot * rho).toLocaleString('en-US')} kg before it is fully submerged.`); }
  if (!(V0 > 1e-9)) throw new Error('Nothing is under water at this draft.');
  const lev = solveDepth(project(mesh, 0, 0), mesh.I, V0, o.draft || H / 3), autoL = o.lcg == null || !isFinite(o.lcg), cg = [autoL ? lev.h.a : o.lcg, o.tcg || 0, o.kg];
  const f0 = floatAt(mesh, 0, V0, cg, o.trim, { th: 0, d: lev.d });
  const h = lev.h, co = coefficients(mesh, lev.d, h), KB = lev.d + h.s, BMt = h.IT / V0, BMl = h.IL / V0;
  const cuts = mesh.sections.map(s => cut(s, lev.d)), sA = cuts.reduce((s, c) => s + c.A, 0), yh = cuts.reduce((s, c) => s + c.A * c.y, 0) / sA;
  const up = { d: lev.d, h, co, V0, cg, KB, BMt, BMl, GMt: KB + BMt - o.kg, GMl: KB + BMl - o.kg, yh, trim: f0.th / rad, draftMid: (f0.d + Math.sin(f0.th) * LOA / 2) / Math.cos(f0.th) };
  if (!f0.ok) warn.push('No level trim was found for this centre of gravity. Move LCG closer to LCB.');
  if (mesh.openEdges && mesh.openZ < lev.d) warn.push('Some surface edges below the waterline are open, so volume and stability may be off. Export the hull as a closed solid.');

  // Righting moment curve
  const gz = [], W = rho * V0 * G; let g = { th: f0.th, d: f0.d }, lost = false;
  for (let a = 0; a <= o.maxHeel + 1e-9; a += o.step) {
    const r = floatAt(mesh, a * rad, V0, cg, o.trim, g); if (!r.ok) lost = true; g = { th: r.th, d: r.d };
    const A = axes(a * rad, r.th), q = r.h.s + r.d, B = [0, 1, 2].map(k => r.h.a * A.e1[k] + r.h.b * A.e2[k] + q * A.n[k]);   // centre of buoyancy in body axes
    gz.push({ a, B, GZ: r.GZ, RM: r.GZ * W, trim: r.th / rad, th: r.th, d: r.d, ok: r.ok });
  }
  if (lost) warn.push('At some heel angles the hull could not reach trim equilibrium. Those points use the last trim found.');
  let pk = gz.reduce((p, c) => c.GZ > p.GZ ? c : p), avs = null, area = 0, area30 = 0, from = pk;
  for (let i = 1; i < gz.length; i++) if (gz[i].a > pk.a && gz[i].GZ <= 0 && gz[i - 1].GZ > 0) { avs = gz[i - 1].a + (gz[i].a - gz[i - 1].a) * gz[i - 1].GZ / (gz[i - 1].GZ - gz[i].GZ); break; }
  for (let i = 1; i < gz.length && gz[i].a <= (avs || 1e9); i++) { const s = (gz[i].RM + gz[i - 1].RM) / 2 * o.step * rad; area += s; if (gz[i].a <= 30 + 1e-9) area30 += s; }
  let flood = null;
  if (mesh.openEdges) { const { P, I } = mesh, nv = P.length / 3, m = new Map(), vs = new Set(); for (let t = 0; t < I.length; t += 3) for (let e = 0; e < 3; e++) { const a = I[t + e], b = I[t + (e + 1) % 3], k = a < b ? a * nv + b : b * nv + a; m.set(k, (m.get(k) || 0) + 1); } for (const [k, c] of m) if (c === 1) { const b = k % nv; vs.add(b); vs.add((k - b) / nv); }
    for (const p of gz) { const A = axes(p.a * rad, p.th); for (const v of vs) if (A.n[0] * P[3 * v] + A.n[1] * P[3 * v + 1] + A.n[2] * P[3 * v + 2] < p.d) { flood = p.a; break; } if (flood != null) break; }
    if (flood != null && flood > 0) warn.push(`Water reaches an open edge of the model at about ${flood}° of heel. The curve beyond that assumes the opening is sealed.`); }
  if (up.GMt <= 0) warn.push('GM is negative: the boat is unstable upright with this centre of gravity.');

  const mid = cut(mesh.sections[30], lev.d);
  if (mid.b > 0 && mid.yi === 0) warn.push(LOA / BOA > 5 ? 'Only one hull was found. If the file holds a single demihull, set Hulls in file to "One, mirror it".' : 'The centreline is under water at this draft, so the two hulls act as one.');
  // Curves of form
  const curves = [], Q = project(mesh, 0, 0), nD = 40;
  for (let i = 1; i <= nD; i++) {
    const T = o.curveMax * i / nD, c = integrate(Q, mesh.I, T); if (!(c.V > 0)) continue; const k = coefficients(mesh, T, c), kb = T + c.s;
    curves.push({ T, disp: rho * c.V, S: c.S, A: c.A, LCB: c.a, LCF: c.af, KB: kb, BMt: c.IT / c.V, KMt: kb + c.IT / c.V, KMl: kb + c.IL / c.V, TPC: rho * c.A / 100, MCT: rho * c.V * (kb + c.IL / c.V - o.kg) / (100 * k.L), Cb: k.Cb, Cp: k.Cp, Cm: k.Cm, Cw: k.Cw });
  }
  const sac = mesh.sections.map((s, i) => ({ x: s.x, A: cuts[i].all }));

  // Resistance
  const R = resistance(mesh, up, o), now = R.at(o.speed), Umax = Math.max(o.speed * 1.5, 0.6 * Math.sqrt(G * co.L)), res = [];
  for (let i = 0; i <= 48; i++) res.push(R.at(Umax * i / 48));
  const slender = co.L / co.bw; if (slender < 5) warn.push(`Each hull is only ${slender.toFixed(1)} times longer than it is wide. The wave resistance theory is meant for slender hulls, so treat hull resistance as rough.`);
  if (now.Fn > 1) warn.push('At this speed dynamic lift matters. The resistance method assumes the hulls do not plane, so it will read high.');

  // Motions
  const K = seakeeping(mesh, up, o); let sea = null, raos = [], heads = [], lim = null;
  if (up.GMt > 0) {
    const be = o.heading * rad; sea = K.sea(o.Hs, o.Tp, be, o.speed);
    for (let i = 0; i < 90; i++) { const T = 1.5 + i * 0.15 * Math.max(1, Math.sqrt(LOA / 12)), w = 2 * Math.PI / T, r = K.rao(w, be, o.speed); raos.push({ T, heave: K.mag(r.eta[0]), roll: K.mag(r.eta[1]) / rad, pitch: K.mag(r.eta[2]) / rad }); }
    for (let b = 0; b <= 180; b += 15) heads.push({ b, ...K.sea(o.Hs, o.Tp, b * rad, o.speed) });
    const L = [['roll limit', o.limRoll / sea.roll], ['pitch limit', o.limPitch / sea.pitch], ['heave limit', o.limHeave / sea.heave]];
    if (K.wd) L.push(['wave contact with the bridge deck', K.wd.c / Math.sqrt(2 * Math.log(1 / 0.03) * sea.rel)]);
    const b = L.filter(l => isFinite(l[1])).sort((a, b) => a[1] - b[1])[0]; if (b) lim = { H: b[1] * o.Hs, why: b[0] };
  } else warn.push('Motions need a positive GM, so they are not shown.');
  const wn = 2 * Math.PI / (isFinite(K.Tn[1]) ? K.Tn[1] : K.Tn[0]);
  const dyn = { a: K.hullA, c: K.hullC(wn), I: K.Ixx, Ap: h.A / 2, yh, KB, T: lev.d, damp: o.damp, m: rho * V0, rho };
  if (lim) lim.steep = 0.142 * G * o.Tp ** 2 / (2 * Math.PI);
  return { LOA, BOA, H, V0, W, disp: rho * V0, up: { ...up, h: { ...h } }, gz, pk, avs, area, area30, flood, curves, sac, res, now, form: R.form, Aair: R.Aair, At: R.At, wake: R.wake, sea, raos, heads, lim, Tn: K.Tn, wd: K.wd, warn, autoL, dyn };
}

/* ---------- roll in time: heave and roll move freely, trim follows the balanced value for each heel angle ---------- */
// Buoyancy over a grid of heel angle and depth, so each time step is only a lookup.
function rollTable(mesh, r) {
  const { P, I } = mesh, cg = r.up.cg, H = mesh.bounds[5], Tr = Math.max(1.5 * r.up.d, 0.15 * H), off = [-1, -0.75, -0.5, -0.3, -0.15, 0, 0.15, 0.3, 0.5, 0.8, 1.2, 1.7].map(v => v * Tr);
  const rows = r.gz.filter(g => g.a <= 15 || Math.abs(g.a % 5) < 1e-6 || g === r.gz[r.gz.length - 1]).map(g => {
    const Q = project(mesh, g.a * rad, g.th), A = axes(g.a * rad, g.th), dot = (e, p) => e[0] * p[0] + e[1] * p[1] + e[2] * p[2]; let s = 1e9, p = 1e9;
    for (let i = 0; i < P.length; i += 3) { const h = Q[i + 2]; if (P[i + 1] < 0) { if (h < s) s = h; } else if (h < p) p = h; }
    const F = off.map(e => { const h = integrate(Q, I, g.d + e); return h.V > 1e-9 ? [h.V, h.V * h.b, h.V * h.s] : [0, 0, 0]; }), pt = y => [r.up.h.a, y, r.dyn.KB];
    return { a: g.a, th: g.th, d: g.d, Bx: g.B[0], nG: dot(A.n, cg), bG: dot(A.e2, cg), s: s, p: p, rs: dot(A.e2, pt(-r.dyn.yh)) - dot(A.e2, cg), rp: dot(A.e2, pt(r.dyn.yh)) - dot(A.e2, cg), F };
  });
  return { rows, off, gz: r.gz, avs: r.avs, V0: r.V0, dyn: r.dyn, GMt: r.up.GMt, cg };
}
/* s: {mode:'release'|'gust', angle (deg), steady, gust (N·m), dur (s), cos, tEnd} ; positive roll is starboard down */
function rollSim(tab, s) {
  const { rows, off, V0, dyn: D, gz } = tab, max = rows[rows.length - 1].a, W = D.m * G, keys = ['th', 'd', 'Bx', 'nG', 'bG', 's', 'p', 'rs', 'rp'];
  const look = (phi, zG) => {                       // state at signed roll phi (rad) and height of G above water
    const sg = phi < 0 ? -1 : 1, a = Math.min(max, Math.abs(phi) / rad); let i = 0; while (i < rows.length - 2 && rows[i + 1].a < a) i++;
    const A = rows[i], B = rows[i + 1], u = (a - A.a) / (B.a - A.a), o = {}; for (const k of keys) o[k] = A[k] + u * (B[k] - A[k]);
    const d = o.nG - zG, e = d - o.d; let j = 0; while (j < off.length - 2 && off[j + 1] < e) j++;
    const v = Math.max(0, (e - off[j]) / (off[j + 1] - off[j])), g = k => { const f = R => R.F[j][k] + v * (R.F[j + 1][k] - R.F[j][k]); return f(A) + u * (f(B) - f(A)); };
    const V = Math.max(0, g(0)), Vb = g(1);
    // immersion of the low (starboard) and high (port) hull, 0 to 1
    const im = low => Math.max(0, Math.min(1, (d - low) / D.T));
    return { sg, d, th: o.th, Bx: o.Bx, V, Vs: g(2), M: sg * (o.bG * V - Vb), b: V > 1e-6 ? Vb / V : 0, is: im(o.s), ip: im(o.p), rs: sg * o.rs, rp: sg * o.rp };
  };
  const RMat = a => { a = Math.min(max, Math.abs(a)); const i = Math.min(gz.length - 2, Math.floor(a / (gz[1].a - gz[0].a))); return gz[i].RM + (a - gz[i].a) / (gz[1].a - gz[0].a) * (gz[i + 1].RM - gz[i].RM); };
  const fall = phi => s.cos ? (Math.abs(phi) < Math.PI / 2 ? Math.cos(phi) ** 2 : 0) : 1;
  const rest = M => { for (let a = 0; a <= max; a += 0.05) if (RMat(a) >= M * fall(a * rad)) return a; return null; };       // where a steady moment is balanced
  const push = t => s.mode === 'release' ? 0 : s.steady + s.gust * (t < 1 ? 0 : t < 1.5 ? (1 - Math.cos((t - 1) / 0.5 * Math.PI)) / 2 : t < 1 + s.dur ? 1 : t < 1.5 + s.dur ? (1 + Math.cos((t - 1 - s.dur) / 0.5 * Math.PI)) / 2 : 0);
  const a0 = s.mode === 'release' ? Math.min(s.angle, max) : (rest(s.steady) ?? 0), row0 = (() => { let i = 0; while (i < rows.length - 2 && rows[i + 1].a < a0) i++; const u = (a0 - rows[i].a) / (rows[i + 1].a - rows[i].a), m = k => rows[i][k] + u * (rows[i + 1][k] - rows[i][k]); return m('nG') - m('d'); })();
  const Cr = 2 * D.damp * Math.sqrt((D.I + 2 * D.a * D.yh ** 2) * Math.max(0, W * tab.GMt)), Cz = 2 * D.damp * Math.sqrt((D.m + 2 * D.a) * D.rho * G * 2 * D.Ap), ideal = s.ideal ? 0 : 1;
  const acc = (t, x) => {
    const [phi, zG, p, w] = x, q = look(phi, zG); let m11 = D.m, m12 = 0, m22 = D.I, f1 = D.rho * G * q.V - W, f2 = -D.rho * G * q.M + push(t) * fall(phi);
    for (const [im, r] of [[q.is, q.rs], [q.ip, q.rp]]) {
      if (!im) continue; const a = D.a * im, v = w + p * r, F = -ideal * im * (D.c * v + 0.5 * D.rho * D.Ap * v * Math.abs(v));    // waves made plus drag of the hull moving up and down
      m11 += a; m12 += a * r; m22 += a * r * r; f1 += F; f2 += F * r;
    }
    const wet = ideal * (q.is + q.ip) / 2; f1 -= Cz * wet * w; f2 -= Cr * wet * p;
    const det = m11 * m22 - m12 * m12; return [p, w, (m11 * f2 - m12 * f1) / det, (m22 * f1 - m12 * f2) / det];
  };
  const dt = 0.004, every = 5, out = { t: [], phi: [], d: [], th: [], lift: [], B: [], arm: [], push: [] }; let x = [a0 * rad, row0, 0, 0], over = false, tOver = null, pk = 0, tpk = 0; const E = [];
  for (let n = 0; n * dt <= s.tEnd; n++) {
    const t = n * dt, deg = x[0] / rad;
    if (Math.abs(deg) > pk) { pk = Math.abs(deg); tpk = t; }
    if (tab.avs && Math.abs(deg) > tab.avs) { if (tOver == null) tOver = t; } else tOver = null;
    if (n % every === 0) {
      const q = look(x[0], x[1]), sp = Math.sin(Math.abs(x[0])), cp = Math.cos(x[0]), hz = q.V > 1e-6 ? q.Vs / q.V + q.d : q.d;
      out.t.push(t); out.phi.push(deg); out.d.push(q.d); out.th.push(q.th); out.lift.push(q.V / V0); out.push.push(push(t) * fall(x[0])); out.B.push([q.Bx, q.sg * (q.b * cp + hz * sp), -q.b * sp + hz * cp]); out.arm.push(q.V > 1e-6 ? q.M / q.V : 0);
      if (s.ideal) E.push([0.5 * D.m * x[3] ** 2 + 0.5 * D.I * x[2] ** 2, x[0], x[1]]);
    }
    if (Math.abs(deg) >= max - 1e-6 && n) { over = true; break; }
    const k1 = acc(t, x), ad = (k, h) => x.map((v, i) => v + h * k[i]), k2 = acc(t + dt / 2, ad(k1, dt / 2)), k3 = acc(t + dt / 2, ad(k2, dt / 2)), k4 = acc(t + dt, ad(k3, dt)); x = x.map((v, i) => v + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
  }
  const last = Math.abs(out.phi[out.phi.length - 1]); let calm = null; const end = out.phi[out.phi.length - 1]; for (let i = out.t.length - 1; i >= 0; i--) if (Math.abs(out.phi[i] - end) > 1) { calm = out.t[Math.min(i + 1, out.t.length - 1)]; break; }
  return { ...out, start: a0, pk, tpk, over: over || (tOver != null), tOver, end: last, calm, max, hold: s.mode === 'gust' ? rest(s.steady + s.gust) : null, Ek: E };
}

/* ---------- built-in example: a 12 m cruising catamaran ---------- */
function sample() {
  const P = [], I = [], L = 12, yc = 2.55, ns = 72, nt = 14, H = 2.1;
  for (const side of [1, -1]) {
    const base = P.length / 3;
    for (let i = 0; i <= ns; i++) {
      const u = i / ns, x = L * u, f = u < 0.5 ? 1 - 0.32 * (1 - u / 0.5) ** 2 : Math.max(0.012, 1 - ((u - 0.5) / 0.5) ** 2.4), fd = u < 0.68 ? 1 : Math.max(0.03, 1 - ((u - 0.68) / 0.32) ** 2.2);
      const keel = u < 0.45 ? 0.42 * (1 - u / 0.45) ** 1.8 : u > 0.8 ? 0.1 * ((u - 0.8) / 0.2) ** 2 : 0, bw = 0.56 * f, bd = 0.72 * fd, half = [];
      for (let j = 0; j <= nt; j++) { const t = j / nt; let y, z; if (t < 0.7) { const a = t / 0.7 * Math.PI / 2; y = bw * Math.sin(a) ** 0.85; z = keel + (0.75 - keel) * (1 - Math.cos(a)); } else { const a = (t - 0.7) / 0.3; z = 0.75 + (H - 0.75) * a; y = bw + (bd - bw) * Math.sin(a * Math.PI / 2); } half.push([y, z]); }
      for (let j = nt; j > 0; j--) P.push(x, side * yc - half[j][0], half[j][1]);
      for (let j = 0; j <= nt; j++) P.push(x, side * yc + half[j][0], half[j][1]);
    }
    const w = 2 * nt + 1, q = (a, b, c, d) => I.push(a, b, c, a, c, d);
    for (let i = 0; i < ns; i++) for (let j = 0; j < w; j++) { const a = base + i * w + j, b = base + i * w + (j + 1) % w; q(a, b, b + w, a + w); }
    for (let j = 0; j < nt; j++) for (const s of [0, ns]) { const o = base + s * w, a = o + j, b = o + j + 1, c = o + w - 2 - j, d = o + w - 1 - j; if (s) q(a, b, c, d); else q(d, c, b, a); }
  }
  // bridge deck and cabin
  const box = (x0, x1, y, z0, z1, sx, sy) => { const b = P.length / 3; for (const [z, k] of [[z0, 0], [z1, 1]]) P.push(x0 + k * sx * 0.3, -y + k * sy, z, x1 - k * sx, -y + k * sy, z, x1 - k * sx, y - k * sy, z, x0 + k * sx * 0.3, y - k * sy, z); for (const f of [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]) I.push(b + f[0], b + f[1], b + f[2], b + f[0], b + f[2], b + f[3]); };
  box(1.2, 8.1, yc - 0.72, 1.32, H, 0, 0); box(1.6, 7.2, 2.1, H, 3.1, 1.3, 0.35);
  return { P: Float64Array.from(P), I: Uint32Array.from(I) };
}

root.Hydro = { backwards, prepare, analyse, rollTable, rollSim, waveField, sample, guessAxes, hydro, bounds, axes, seakeeping, resistance, G };
if (typeof module !== 'undefined') module.exports = root.Hydro;
})(typeof self !== 'undefined' ? self : globalThis);
