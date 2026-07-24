// Statistical primitives ported from spatial-validation.ipynb (Step 2, 4, 5, 6, 7).
// Pure functions, no dependencies, usable on the main thread or inside a Worker.

export function mean(a) {
  const v = a.filter((x) => Number.isFinite(x));
  return v.length ? v.reduce((s, x) => s + x, 0) / v.length : NaN;
}

export function std(a, ddof = 1) {
  const v = a.filter((x) => Number.isFinite(x));
  if (v.length <= ddof) return NaN;
  const m = mean(v);
  const ss = v.reduce((s, x) => s + (x - m) ** 2, 0);
  return Math.sqrt(ss / (v.length - ddof));
}

export function zscore(a) {
  const m = mean(a);
  const s = std(a);
  return a.map((x) => (s > 0 ? (x - m) / s : 0));
}

// dense ranks with average ties (matches scipy.stats.rankdata default 'average')
export function rankdata(a) {
  const idx = a.map((v, i) => i).sort((i, j) => a[i] - a[j]);
  const ranks = new Array(a.length);
  let i = 0;
  while (i < idx.length) {
    let j = i;
    while (j + 1 < idx.length && a[idx[j + 1]] === a[idx[i]]) j++;
    const avgRank = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) ranks[idx[k]] = avgRank;
    i = j + 1;
  }
  return ranks;
}

export function spearman(a, b) {
  const pairs = a.map((v, i) => [v, b[i]]).filter(([x, y]) => Number.isFinite(x) && Number.isFinite(y));
  if (pairs.length < 2) return NaN;
  const ra = rankdata(pairs.map((p) => p[0]));
  const rb = rankdata(pairs.map((p) => p[1]));
  return pearson(ra, rb);
}

export function pearson(a, b) {
  const n = a.length;
  if (n < 2) return NaN;
  const ma = mean(a), mb = mean(b);
  let num = 0, da = 0, db = 0;
  for (let i = 0; i < n; i++) {
    const xa = a[i] - ma, xb = b[i] - mb;
    num += xa * xb; da += xa * xa; db += xb * xb;
  }
  const den = Math.sqrt(da * db);
  return den > 0 ? num / den : NaN;
}

// Benjamini-Hochberg FDR, matching the notebook's bh_fdr()
export function bhFDR(pvals) {
  const n = pvals.length;
  const q = new Array(n).fill(NaN);
  const idxOk = [];
  for (let i = 0; i < n; i++) if (Number.isFinite(pvals[i])) idxOk.push(i);
  const m = idxOk.length;
  if (m === 0) return q;
  const order = idxOk.slice().sort((i, j) => pvals[i] - pvals[j]);
  const ranked = order.map((i) => pvals[i]);
  const qv = ranked.map((p, k) => (p * m) / (k + 1));
  for (let k = m - 2; k >= 0; k--) qv[k] = Math.min(qv[k], qv[k + 1]);
  order.forEach((origIdx, k) => { q[origIdx] = Math.min(1, Math.max(0, qv[k])); });
  return q;
}

// rank-biserial effect size for paired samples, matching rank_biserial_paired()
export function rankBiserialPaired(pre, post) {
  const d = [];
  for (let i = 0; i < pre.length; i++) {
    const diff = post[i] - pre[i];
    if (Number.isFinite(diff)) d.push(diff);
  }
  const nz = d.filter((x) => x !== 0);
  if (nz.length === 0) return NaN;
  const r = rankdata(nz.map(Math.abs));
  let sumPos = 0, sumNeg = 0, sumAll = 0;
  nz.forEach((x, i) => {
    sumAll += r[i];
    if (x > 0) sumPos += r[i]; else sumNeg += r[i];
  });
  return (sumPos - sumNeg) / sumAll;
}

// Wilcoxon signed-rank test, normal approximation with continuity correction
// (scipy's default for n large enough; used here uniformly for browser simplicity).
export function wilcoxonSignedRank(pre, post) {
  const d = [];
  for (let i = 0; i < pre.length; i++) {
    const diff = post[i] - pre[i];
    if (Number.isFinite(diff)) d.push(diff);
  }
  const nz = d.filter((x) => x !== 0);
  const n = nz.length;
  if (n === 0) return { statistic: NaN, pValue: NaN, n };
  const absRanks = rankdata(nz.map(Math.abs));
  let wPlus = 0, wMinus = 0;
  nz.forEach((x, i) => { if (x > 0) wPlus += absRanks[i]; else wMinus += absRanks[i]; });
  const W = Math.min(wPlus, wMinus);
  const meanW = (n * (n + 1)) / 4;
  // tie correction
  const counts = {};
  nz.map(Math.abs).forEach((v) => { counts[v] = (counts[v] || 0) + 1; });
  let tieTerm = 0;
  Object.values(counts).forEach((c) => { tieTerm += c ** 3 - c; });
  const varW = (n * (n + 1) * (2 * n + 1)) / 24 - tieTerm / 48;
  if (varW <= 0) return { statistic: wPlus, pValue: NaN, n };
  const z = (W - meanW + (W < meanW ? 0.5 : -0.5)) / Math.sqrt(varW);
  const p = 2 * (1 - normalCDF(Math.abs(z)));
  return { statistic: wPlus, pValue: Math.min(1, p), n };
}

export function normalCDF(x) {
  return 0.5 * (1 + erf(x / Math.SQRT2));
}

function erf(x) {
  // Abramowitz & Stegun 7.1.26
  const sign = x < 0 ? -1 : 1;
  x = Math.abs(x);
  const a1 = 0.254829592, a2 = -0.284496736, a3 = 1.421413741,
        a4 = -1.453152027, a5 = 1.061405429, p = 0.3275911;
  const t = 1 / (1 + p * x);
  const y = 1 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * Math.exp(-x * x);
  return sign * y;
}

// Cohen's kappa for two label arrays of the same categorical domain.
export function cohenKappa(a, b) {
  const cats = Array.from(new Set([...a, ...b]));
  const idx = Object.fromEntries(cats.map((c, i) => [c, i]));
  const k = cats.length;
  const M = Array.from({ length: k }, () => new Array(k).fill(0));
  for (let i = 0; i < a.length; i++) M[idx[a[i]]][idx[b[i]]]++;
  const n = a.length;
  let po = 0, pe = 0;
  const rowSum = new Array(k).fill(0), colSum = new Array(k).fill(0);
  for (let i = 0; i < k; i++) {
    po += M[i][i];
    for (let j = 0; j < k; j++) { rowSum[i] += M[i][j]; colSum[j] += M[i][j]; }
  }
  po /= n;
  for (let i = 0; i < k; i++) pe += (rowSum[i] / n) * (colSum[i] / n);
  return pe === 1 ? 1 : (po - pe) / (1 - pe);
}

// Adjusted Rand Index between two categorical label arrays.
export function adjustedRandIndex(a, b) {
  const catsA = Array.from(new Set(a)); const catsB = Array.from(new Set(b));
  const ia = Object.fromEntries(catsA.map((c, i) => [c, i]));
  const ib = Object.fromEntries(catsB.map((c, i) => [c, i]));
  const n = a.length;
  const M = Array.from({ length: catsA.length }, () => new Array(catsB.length).fill(0));
  for (let i = 0; i < n; i++) M[ia[a[i]]][ib[b[i]]]++;
  const comb2 = (x) => (x * (x - 1)) / 2;
  let sumComb = 0;
  const rowSum = new Array(catsA.length).fill(0), colSum = new Array(catsB.length).fill(0);
  for (let i = 0; i < catsA.length; i++) {
    for (let j = 0; j < catsB.length; j++) {
      sumComb += comb2(M[i][j]);
      rowSum[i] += M[i][j]; colSum[j] += M[i][j];
    }
  }
  const sumRow = rowSum.reduce((s, x) => s + comb2(x), 0);
  const sumCol = colSum.reduce((s, x) => s + comb2(x), 0);
  const totalComb = comb2(n);
  const expected = (sumRow * sumCol) / totalComb;
  const maxIdx = 0.5 * (sumRow + sumCol);
  if (maxIdx - expected === 0) return 1;
  return (sumComb - expected) / (maxIdx - expected);
}

// ---- ICC(2,1), two-way random, absolute agreement (Shrout & Fleiss), + 95% CI ----
// Requires an F-distribution quantile function (via the regularized incomplete beta).
function logGamma(x) {
  const g = 7;
  const c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - logGamma(1 - x);
  x -= 1;
  let a = c[0];
  const t = x + g + 0.5;
  for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}

function betacf(x, a, b) {
  const MAXIT = 200, EPS = 3e-9, FPMIN = 1e-30;
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= MAXIT; m++) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c; h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

function betainc(x, a, b) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  if (x < (a + 1) / (a + b + 2)) return (bt * betacf(x, a, b)) / a;
  return 1 - (bt * betacf(1 - x, b, a)) / b;
}

function betaPPF(p, a, b) {
  if (p <= 0) return 0;
  if (p >= 1) return 1;
  let lo = 0, hi = 1;
  for (let i = 0; i < 100; i++) {
    const mid = (lo + hi) / 2;
    if (betainc(mid, a, b) < p) lo = mid; else hi = mid;
  }
  return (lo + hi) / 2;
}

// F(d1,d2) quantile via the Beta(d1/2, d2/2) relation.
function fPPF(p, d1, d2) {
  const y = betaPPF(p, d1 / 2, d2 / 2);
  return (d2 * y) / (d1 * (1 - y));
}

// mat: array of rows (subjects), each row an array of >=2 replicate values.
// Returns { icc, low, high, n }.
export function icc21(mat) {
  const rows = mat.filter((r) => r.every((v) => Number.isFinite(v)));
  const n = rows.length;
  const k = n ? rows[0].length : 0;
  if (n < 2 || k < 2) return { icc: NaN, low: NaN, high: NaN, n };
  const flat = rows.flat();
  const gm = mean(flat);
  const rowMeans = rows.map((r) => mean(r));
  const colMeans = [];
  for (let c = 0; c < k; c++) colMeans.push(mean(rows.map((r) => r[c])));

  const msR = (k * rowMeans.reduce((s, m) => s + (m - gm) ** 2, 0)) / (n - 1);
  const msC = (n * colMeans.reduce((s, m) => s + (m - gm) ** 2, 0)) / (k - 1);
  const ssTotal = flat.reduce((s, v) => s + (v - gm) ** 2, 0);
  const ssE = ssTotal - k * rowMeans.reduce((s, m) => s + (m - gm) ** 2, 0)
                        - n * colMeans.reduce((s, m) => s + (m - gm) ** 2, 0);
  const msE = ssE / ((n - 1) * (k - 1));
  const icc = (msR - msE) / (msR + (k - 1) * msE + (k * (msC - msE)) / n);

  const alpha = 0.05;
  const Fj = msE > 0 ? msC / msE : NaN;
  const vn = (k - 1) * (n - 1) * (k * icc * Fj + n * (1 + (k - 1) * icc) - k * icc) ** 2;
  const vd = (n - 1) * k ** 2 * icc ** 2 * Fj ** 2 + (n * (1 + (k - 1) * icc) - k * icc) ** 2;
  const v = vd > 0 ? vn / vd : (n - 1) * (k - 1);
  const f1 = fPPF(1 - alpha / 2, n - 1, v);
  const f2 = fPPF(1 - alpha / 2, v, n - 1);
  const L = (n * (msR - f1 * msE)) / (f1 * (k * msC + (k * n - k - n) * msE) + n * msR);
  const U = (n * (f2 * msR - msE)) / (k * msC + (k * n - k - n) * msE + n * f2 * msR);
  return { icc, low: L, high: U, n };
}

// Two-sided empirical p-value of `obs` against a permutation null, matching emp_p_two().
export function empiricalPTwoSided(obs, nullDist) {
  const nd = nullDist.filter((x) => Number.isFinite(x));
  const N = nd.length;
  if (N === 0 || !Number.isFinite(obs)) return { p: NaN, direction: "NA" };
  const pLo = (nd.filter((x) => x <= obs).length + 1) / (N + 1);
  const pHi = (nd.filter((x) => x >= obs).length + 1) / (N + 1);
  const p = Math.min(1, 2 * Math.min(pLo, pHi));
  const nullMean = mean(nd);
  return { p, direction: obs < nullMean ? "segregated" : "aggregated" };
}
