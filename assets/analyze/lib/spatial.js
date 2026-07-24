// Spatial graph + the 5 named metrics from spatial-validation.ipynb Step 3,
// plus interface derivation from final-proj-coords.ipynb Step 6.
// Graph representation: { n, neighbors: Array<Int32Array> } (undirected adjacency lists).

export function knnGraph(coords, k = 6) {
  const n = coords.length;
  const kk = Math.min(k, Math.max(n - 1, 1));
  const neighbors = Array.from({ length: n }, () => new Set());

  // Grid-accelerated brute force: fine up to a few thousand spots per section.
  const xs = coords.map((c) => c[0]), ys = coords.map((c) => c[1]);
  const minX = Math.min(...xs), maxX = Math.max(...xs);
  const minY = Math.min(...ys), maxY = Math.max(...ys);
  const cell = Math.max((maxX - minX + 1e-6) / Math.ceil(Math.sqrt(n)), (maxY - minY + 1e-6) / Math.ceil(Math.sqrt(n)), 1e-6);
  const gridOf = (x, y) => `${Math.floor((x - minX) / cell)}_${Math.floor((y - minY) / cell)}`;
  const buckets = new Map();
  for (let i = 0; i < n; i++) {
    const key = gridOf(coords[i][0], coords[i][1]);
    if (!buckets.has(key)) buckets.set(key, []);
    buckets.get(key).push(i);
  }

  for (let i = 0; i < n; i++) {
    const [x, y] = coords[i];
    const gx = Math.floor((x - minX) / cell), gy = Math.floor((y - minY) / cell);
    const candidates = [];
    let radius = 1;
    while (candidates.length < kk + 1 && radius < 200) {
      candidates.length = 0;
      for (let dx = -radius; dx <= radius; dx++) {
        for (let dy = -radius; dy <= radius; dy++) {
          const b = buckets.get(`${gx + dx}_${gy + dy}`);
          if (b) candidates.push(...b);
        }
      }
      if (candidates.length >= n) break;
      radius++;
    }
    const pool = candidates.length ? candidates : Array.from({ length: n }, (_, idx) => idx);
    const dists = pool.filter((j) => j !== i).map((j) => {
      const dx = coords[j][0] - x, dy = coords[j][1] - y;
      return [j, dx * dx + dy * dy];
    });
    dists.sort((a, b) => a[1] - b[1]);
    for (let m = 0; m < Math.min(kk, dists.length); m++) {
      neighbors[i].add(dists[m][0]);
      neighbors[dists[m][0]].add(i);
    }
  }
  return { n, neighbors: neighbors.map((s) => Int32Array.from(s)) };
}

// Degree vector.
function degrees(G) {
  return G.neighbors.map((nb) => nb.length);
}

// Sum of an indicator vector over each node's neighbors (mirrors G.dot(vec)).
function neighborSum(G, vec) {
  const out = new Float64Array(G.n);
  for (let i = 0; i < G.n; i++) {
    let s = 0;
    for (const j of G.neighbors[i]) s += vec[j];
    out[i] = s;
  }
  return out;
}

// Unique undirected edges as [row, col] pairs (row < col).
export function edges(G) {
  const r = [], c = [];
  for (let i = 0; i < G.n; i++) {
    for (const j of G.neighbors[i]) if (j > i) { r.push(i); c.push(j); }
  }
  return { r, c };
}

export function deriveInterface(G, labels) {
  const isI = labels.map((l) => (l === "Immune" ? 1 : 0));
  const isT = labels.map((l) => (l === "Tumor" ? 1 : 0));
  const nI = neighborSum(G, isI);
  const nT = neighborSum(G, isT);
  const itf = new Array(G.n);
  const fz = new Array(G.n);
  for (let i = 0; i < G.n; i++) {
    itf[i] = (isT[i] === 1 && nI[i] > 0) || (isI[i] === 1 && nT[i] > 0);
    fz[i] = itf[i] ? "interface" : isT[i] === 1 ? "tumor_core" : isI[i] === 1 ? "immune" : "other";
  }
  return { isInterface: itf, frontZone: fz };
}

export function contactDensity(G, labels, a = "Tumor", b = "Immune") {
  const { r, c } = edges(G);
  if (r.length === 0) return NaN;
  let hits = 0;
  for (let e = 0; e < r.length; e++) {
    const la = labels[r[e]], lb = labels[c[e]];
    if ((la === a && lb === b) || (la === b && lb === a)) hits++;
  }
  return hits / r.length;
}

export function boundaryEngagement(G, labels, tumor = "Tumor", immune = "Immune") {
  const isI = labels.map((l) => (l === immune ? 1 : 0));
  const nonSelf = labels.map((l) => (l !== tumor ? 1 : 0));
  const nNonSelf = neighborSum(G, nonSelf);
  const nImm = neighborSum(G, isI);
  let boundaryCount = 0, hit = 0;
  for (let i = 0; i < G.n; i++) {
    if (labels[i] === tumor && nNonSelf[i] > 0) {
      boundaryCount++;
      if (nImm[i] > 0) hit++;
    }
  }
  return boundaryCount ? hit / boundaryCount : NaN;
}

export function immunePenetrationA(G, labels, tumor = "Tumor", immune = "Immune") {
  const deg = degrees(G);
  const isI = labels.map((l) => (l === immune ? 1 : 0));
  const nImm = neighborSum(G, isI);
  let sum = 0, count = 0;
  for (let i = 0; i < G.n; i++) {
    if (labels[i] === tumor) {
      const frac = deg[i] > 0 ? nImm[i] / deg[i] : 0;
      sum += frac; count++;
    }
  }
  return count ? sum / count : NaN;
}

export function immunePenetrationB(G, labels, tumor = "Tumor", immune = "Immune") {
  const deg = degrees(G);
  const isT = labels.map((l) => (l === tumor ? 1 : 0));
  const nT = neighborSum(G, isT);
  let count = 0, hit = 0;
  for (let i = 0; i < G.n; i++) {
    if (labels[i] === immune) {
      count++;
      const frac = nT[i] / Math.max(deg[i], 1);
      if (frac > 0.5) hit++;
    }
  }
  return count ? hit / count : NaN;
}

export function immuneExclusion(G, labels, tumor = "Tumor", immune = "Immune") {
  const deg = degrees(G);
  const isI = labels.map((l) => (l === immune ? 1 : 0));
  const nImm = neighborSum(G, isI);
  const nonSelf = labels.map((l) => (l !== tumor ? 1 : 0));
  const nNonSelf = neighborSum(G, nonSelf);
  let bSum = 0, bCount = 0, coreSum = 0, coreCount = 0;
  for (let i = 0; i < G.n; i++) {
    if (labels[i] !== tumor) continue;
    const frac = deg[i] > 0 ? nImm[i] / deg[i] : 0;
    if (nNonSelf[i] > 0) { bSum += frac; bCount++; } else { coreSum += frac; coreCount++; }
  }
  if (!bCount || !coreCount) return NaN;
  return bSum / bCount - coreSum / coreCount;
}

// Connected components via union-find, restricted to a subset of node indices.
export function connectedComponentsSubset(G, idxSubset) {
  const idxSet = new Set(idxSubset);
  const parent = new Map(idxSubset.map((i) => [i, i]));
  function find(x) { while (parent.get(x) !== x) { parent.set(x, parent.get(parent.get(x))); x = parent.get(x); } return x; }
  function union(a, b) { const ra = find(a), rb = find(b); if (ra !== rb) parent.set(ra, rb); }
  for (const i of idxSubset) {
    for (const j of G.neighbors[i]) {
      if (idxSet.has(j)) union(i, j);
    }
  }
  const roots = new Set(idxSubset.map((i) => find(i)));
  return roots.size;
}

export function interfaceFragmentation(G, isInterface, tissueN) {
  const idx = [];
  isInterface.forEach((v, i) => { if (v) idx.push(i); });
  if (idx.length === 0) return NaN;
  const ncomp = connectedComponentsSubset(G, idx);
  return (ncomp / (tissueN || G.n)) * 100.0;
}

// TLS structures: connected components among "positive" spots, with centroid
// distance to nearest tumor spot (Step 8 of final-proj-coords.ipynb, simplified
// to a JS-friendly brute-force nearest-tumor lookup).
export function tlsStructures(G, coords, tlsPositive, tumorMask) {
  const idx = [];
  tlsPositive.forEach((v, i) => { if (v) idx.push(i); });
  const tumorXY = [];
  tumorMask.forEach((v, i) => { if (v) tumorXY.push(coords[i]); });
  if (idx.length === 0) return { nStructures: 0, medianDistToTumor: NaN, nTlsSpots: 0 };
  const idxSet = new Set(idx);
  const parent = new Map(idx.map((i) => [i, i]));
  function find(x) { while (parent.get(x) !== x) { parent.set(x, parent.get(parent.get(x))); x = parent.get(x); } return x; }
  function union(a, b) { const ra = find(a), rb = find(b); if (ra !== rb) parent.set(ra, rb); }
  for (const i of idx) for (const j of G.neighbors[i]) if (idxSet.has(j)) union(i, j);
  const groups = new Map();
  for (const i of idx) {
    const r = find(i);
    if (!groups.has(r)) groups.set(r, []);
    groups.get(r).push(i);
  }
  let structs = 0;
  const dists = [];
  for (const members of groups.values()) {
    if (members.length < 2) continue;
    structs++;
    if (tumorXY.length) {
      const cx = mean(members.map((m) => coords[m][0]));
      const cy = mean(members.map((m) => coords[m][1]));
      let best = Infinity;
      for (const [tx, ty] of tumorXY) {
        const d = Math.hypot(tx - cx, ty - cy);
        if (d < best) best = d;
      }
      dists.push(best);
    }
  }
  dists.sort((a, b) => a - b);
  const med = dists.length ? (dists.length % 2 ? dists[(dists.length - 1) / 2]
    : (dists[dists.length / 2 - 1] + dists[dists.length / 2]) / 2) : NaN;
  return { nStructures: structs, medianDistToTumor: med, nTlsSpots: idx.length };
}

function mean(a) { return a.reduce((s, x) => s + x, 0) / a.length; }
