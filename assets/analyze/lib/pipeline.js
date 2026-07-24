// Orchestration layer porting spatial-validation.ipynb Steps 0-7 + 9-10 onto an
// in-browser spot table (either uploaded directly, or produced by
// markers.classifyFromExpression from a raw expression+coordinates upload).
import { knnGraph, deriveInterface, contactDensity, boundaryEngagement,
  immunePenetrationA, immunePenetrationB, immuneExclusion, interfaceFragmentation } from "./spatial.js";
import { icc21, spearman, rankBiserialPaired, cohenKappa, adjustedRandIndex,
  bhFDR, empiricalPTwoSided, mean, wilcoxonSignedRank } from "./stats.js";

const ALIASES = {
  section: ["section", "section_id", "sectionid", "sample", "sample_id", "sample_name", "library_id", "libraryid", "slide", "slide_id", "gsm", "image", "fov"],
  patient: ["patient", "patient_id", "patientid", "case", "case_id", "donor", "donor_id", "subject"],
  spot_class: ["spot_class", "spotclass", "class", "label", "tissue_class", "cell_class", "celltype_class", "classification", "spot_type", "category"],
  timepoint: ["timepoint", "time_point", "time", "stage", "treatment", "prepost", "pre_post", "phase"],
  subtype: ["subtype", "sub_type", "molecular_subtype", "group_subtype", "mol_subtype"],
  dataset: ["dataset", "cohort", "tissue", "cancer", "cancer_type", "source"],
  group: ["group", "condition", "arm", "batch"],
  is_interface: ["is_interface", "interface", "is_itf", "itf"],
  front_zone: ["front_zone", "frontzone", "zone", "niche"],
  barcode: ["barcode", "spot", "spot_id", "spotid", "cell", "cell_id", "obs", "index"],
  x: ["x", "x_coord", "xcoord", "x_pixel", "imagecol", "image_col", "pxl_col_in_fullres", "array_col", "col_x"],
  y: ["y", "y_coord", "ycoord", "y_pixel", "imagerow", "image_row", "pxl_row_in_fullres", "array_row", "row_y"],
};
const META_DEFAULTS = ["patient", "timepoint", "subtype", "dataset", "group"];

export function normalizeSpotTable(header, rows) {
  const lowerToOrig = new Map(header.map((h) => [h.toLowerCase(), h]));
  const rename = {};
  for (const [canon, cands] of Object.entries(ALIASES)) {
    if (header.includes(canon)) continue;
    for (const cand of cands) {
      const hit = lowerToOrig.get(cand.toLowerCase());
      if (hit && !Object.values(rename).includes(hit)) { rename[canon] = hit; break; }
    }
  }
  const normRows = rows.map((r) => {
    const out = { ...r };
    for (const [canon, orig] of Object.entries(rename)) out[canon] = r[orig];
    return out;
  });
  const notes = [];

  // numeric coercion for x/y and pw_*/sig_*/lin_* score columns
  const scoreCols = header.filter((h) => /^(pw_|sig_|lin_)/.test(h));
  for (const r of normRows) {
    if (r.x !== undefined) r.x = Number(r.x);
    if (r.y !== undefined) r.y = Number(r.y);
    for (const c of scoreCols) if (r[c] !== undefined) r[c] = Number(r[c]);
    if (r.is_interface !== undefined) {
      const v = String(r.is_interface).toLowerCase();
      r.is_interface = v === "true" || v === "1";
    }
  }

  if (!normRows.every((r) => r.section)) {
    const parts = META_DEFAULTS.filter((c) => normRows.some((r) => r[c] !== undefined && r[c] !== ""));
    const usable = parts.filter((c) => c !== "subtype" && c !== "group");
    if (usable.length) {
      for (const r of normRows) r.section = usable.map((c) => r[c] ?? "NA").join("|");
      notes.push(`No section column found — built section from ${usable.join(", ")} (${new Set(normRows.map((r) => r.section)).size} sections).`);
    } else {
      for (const r of normRows) r.section = "section_1";
      notes.push("No section/patient columns found — treating all spots as one section.");
    }
  }
  const hasClass = normRows.every((r) => r.spot_class !== undefined && r.spot_class !== "");
  if (!hasClass) {
    notes.push(`No recognised spot-class column in the upload (columns seen: ${header.join(", ")}). Spot-level spatial steps will be skipped.`);
  }
  for (const c of META_DEFAULTS) for (const r of normRows) if (r[c] === undefined || r[c] === "") r[c] = "NA";

  const hasXY = normRows.every((r) => Number.isFinite(r.x) && Number.isFinite(r.y));
  return { rows: normRows, rawColumns: header, rename, hasClass, hasXY, notes, scoreCols };
}

export function sampleKey(meta) {
  const tp = String(meta.timepoint ?? "NA");
  return tp !== "NA" && tp !== "nan" && tp !== "" ? `${meta.patient}|${tp}` : String(meta.patient);
}

export function buildGraphs(rows, k = 6) {
  const bySection = new Map();
  for (const r of rows) {
    if (!bySection.has(r.section)) bySection.set(r.section, []);
    bySection.get(r.section).push(r);
  }
  const graphs = {};
  let withCoords = 0;
  for (const [sec, secRows] of bySection.entries()) {
    const meta = Object.fromEntries(META_DEFAULTS.map((c) => [c, secRows[0][c]]));
    const labels = secRows.map((r) => String(r.spot_class));
    const pw = {};
    const scoreCols = Object.keys(secRows[0]).filter((c) => /^(pw_|sig_)/.test(c));
    for (const c of scoreCols) pw[c] = secRows.map((r) => Number(r[c]));
    const hasXY = secRows.every((r) => Number.isFinite(r.x) && Number.isFinite(r.y));
    let entry = { labels, meta, n: secRows.length, pw, coords: null, G: null, isInterface: null, rows: secRows };
    if (hasXY && secRows.length > 2) {
      const coords = secRows.map((r) => [r.x, r.y]);
      const G = knnGraph(coords, k);
      let isInterface;
      if (secRows.every((r) => r.is_interface !== undefined)) isInterface = secRows.map((r) => !!r.is_interface);
      else isInterface = deriveInterface(G, labels).isInterface;
      entry = { ...entry, coords, G, isInterface };
      withCoords++;
    } else if (secRows.every((r) => r.is_interface !== undefined)) {
      entry.isInterface = secRows.map((r) => !!r.is_interface);
    }
    graphs[sec] = entry;
  }
  return { graphs, nSections: bySection.size, nWithCoords: withCoords };
}

export function audit(rows, graphs) {
  const sections = new Set(rows.map((r) => r.section));
  const patients = new Set(rows.map((r) => r.patient));
  const subtypeCounts = {};
  const seenPatient = new Set();
  for (const r of rows) {
    if (seenPatient.has(r.patient)) continue;
    seenPatient.add(r.patient);
    subtypeCounts[r.subtype] = (subtypeCounts[r.subtype] || 0) + 1;
  }
  const bil = rows.filter((r) => ["pre", "post"].includes(String(r.timepoint)));
  const pre = new Set(bil.filter((r) => r.timepoint === "pre").map((r) => r.patient));
  const post = new Set(bil.filter((r) => r.timepoint === "post").map((r) => r.patient));
  const complete = [...pre].filter((p) => post.has(p));
  const unmatched = [...new Set([...pre, ...post])].filter((p) => !(pre.has(p) && post.has(p)));
  const missingClass = rows.filter((r) => !r.spot_class || r.spot_class === "NA").length;
  const scoreCols = Object.keys(rows[0] || {}).filter((c) => /^(pw_|sig_|lin_)/.test(c));
  return {
    nSections: sections.size,
    nPatients: patients.size,
    nSpots: rows.length,
    subtypeCounts,
    biliaryPairsComplete: complete.length,
    biliaryUnmatched: unmatched,
    spotClassMissing: missingClass,
    nWithCoordinates: Object.values(graphs).filter((g) => g.coords).length,
    scoreColumns: scoreCols,
  };
}

export function computeSpatialMetrics(graphs) {
  const secRows = [];
  for (const [sec, rec] of Object.entries(graphs)) {
    if (!rec.coords) continue;
    secRows.push({
      section: sec, ...rec.meta,
      contact_density: contactDensity(rec.G, rec.labels),
      boundary_engagement: boundaryEngagement(rec.G, rec.labels),
      immune_penetration: immunePenetrationA(rec.G, rec.labels),
      immune_penetration_altB: immunePenetrationB(rec.G, rec.labels),
      immune_exclusion: immuneExclusion(rec.G, rec.labels),
      interface_fragmentation: interfaceFragmentation(rec.G, rec.isInterface, rec.n),
    });
  }
  const metricCols = ["contact_density", "boundary_engagement", "immune_penetration", "immune_penetration_altB", "immune_exclusion", "interface_fragmentation"];
  const groups = new Map();
  for (const r of secRows) {
    const key = sampleKey(r);
    if (!groups.has(key)) groups.set(key, { key, ...Object.fromEntries(META_DEFAULTS.map((c) => [c, r[c]])), _rows: [] });
    groups.get(key)._rows.push(r);
  }
  const patRows = [...groups.values()].map((g) => {
    const out = { sample: g.key };
    for (const c of META_DEFAULTS) out[c] = g[c];
    for (const m of metricCols) out[m] = mean(g._rows.map((r) => r[m]));
    return out;
  });
  return { section: secRows, patient: patRows, metricCols };
}

// Step 4: breast replicate reproducibility (ICC(2,1), CV, Bland-Altman, Spearman).
export function reproducibility(graphs, metric = "pct_interface") {
  const per = [];
  for (const [sec, rec] of Object.entries(graphs)) {
    const m = rec.meta;
    const isBiliaryLike = String(m.dataset).toLowerCase().startsWith("bili") || ["pre", "post"].includes(String(m.timepoint));
    if (isBiliaryLike) continue;
    let val;
    if (metric === "pct_interface") val = rec.isInterface ? mean(rec.isInterface.map((v) => (v ? 1 : 0))) : NaN;
    else if (metric === "pct_tumor") val = mean(rec.labels.map((l) => (l === "Tumor" ? 1 : 0)));
    else if (metric === "pct_immune") val = mean(rec.labels.map((l) => (l === "Immune" ? 1 : 0)));
    per.push({ patient: m.patient, section: sec, value: val });
  }
  const byPatient = new Map();
  for (const p of per) { if (!byPatient.has(p.patient)) byPatient.set(p.patient, []); byPatient.get(p.patient).push(p.value); }
  const patients = [...byPatient.keys()].filter((p) => byPatient.get(p).length >= 2);
  if (patients.length < 2) return null;
  const wide = patients.map((p) => byPatient.get(p).slice(0, 2));
  const { icc, low, high, n } = icc21(wide);
  const cvVals = patients.map((p) => {
    const vals = byPatient.get(p);
    const m = mean(vals);
    const s = vals.length > 1 ? Math.sqrt(vals.reduce((s2, v) => s2 + (v - m) ** 2, 0) / (vals.length - 1)) : NaN;
    return s / m;
  });
  const a = wide.map((r) => r[0]), b = wide.map((r) => r[1]);
  const rho = spearman(a, b);
  const diffs = a.map((v, i) => v - b[i]);
  const means = a.map((v, i) => (v + b[i]) / 2);
  const md = mean(diffs);
  const sd = Math.sqrt(diffs.reduce((s, v) => s + (v - md) ** 2, 0) / Math.max(diffs.length - 1, 1));
  return { metric, icc, low, high, n, withinCV: mean(cvVals), spearman: rho, patients, replicateA: a, replicateB: b, blandAltman: { means, diffs, md, sd } };
}

// Step 5a: threshold sensitivity via margin re-derivation on a continuous score column.
export function thresholdSensitivity(rows) {
  const candidates = ["lin_margin", "score_margin", "pw_Checkpoint_PD1_PDL1"];
  const scoreCol = candidates.find((c) => rows.every((r) => Number.isFinite(r[c])));
  if (!scoreCol) return { results: [], note: "No alternate classification or margin score attached — threshold sensitivity skipped." };
  const base = rows.map((r) => String(r.spot_class));
  const vals = rows.map((r) => r[scoreCol]);
  const ranked = rankPercentile(vals);
  const results = [];
  for (const [name, thr] of [["low", 0.25], ["default", 0.5], ["high", 0.75]]) {
    const alt = ranked.map((s, i) => (s > thr ? base[i] : "Transitional"));
    results.push({
      setting: `rederived_${name}`, kappa: cohenKappa(base, alt),
      ari: adjustedRandIndex(base, alt),
      pctAgree: mean(base.map((b, i) => (b === alt[i] ? 1 : 0))),
    });
  }
  return { results, note: `Re-derived from ${scoreCol} at low/default/high rank-percentile thresholds (0.25/0.5/0.75).`, scoreCol };
}

function rankPercentile(vals) {
  const idx = vals.map((v, i) => i).sort((i, j) => vals[i] - vals[j]);
  const out = new Array(vals.length);
  idx.forEach((origIdx, rank) => { out[origIdx] = (rank + 1) / vals.length; });
  return out;
}

// Step 5b: leave-one-marker-out, using per-lineage lin_ scores when present
// (produced by the client-side raw-expression classifier).
export function leaveOneMarkerOut(rows, linNames, linToClass) {
  const markerCols = linNames.filter((n) => rows.every((r) => Number.isFinite(r[`lin_${n}`])));
  if (!markerCols.length) return { results: [], note: "No per-lineage lin_* scores available (only produced when classifying from a raw expression upload) — leave-one-marker-out skipped." };
  const base = rows.map((r) => String(r.spot_class));
  const classes = Array.from(new Set(Object.values(linToClass)));
  const results = [];
  for (const drop of markerCols) {
    const keep = markerCols.filter((c) => c !== drop);
    const call = rows.map((r) => {
      let best = -Infinity, bestCls = classes[0];
      for (const cls of classes) {
        const cols = keep.filter((c) => linToClass[c] === cls);
        if (!cols.length) continue;
        const v = Math.max(...cols.map((c) => r[`lin_${c}`]));
        if (v > best) { best = v; bestCls = cls; }
      }
      return bestCls;
    });
    results.push({ dropped: drop, pctAgree: mean(base.map((b, i) => (b === call[i] ? 1 : 0))), kappa: cohenKappa(base, call) });
  }
  return { results, note: `Ablated each of ${markerCols.length} lineage markers in turn.` };
}

// Step 6: spatial negative controls (label permutation).
export function permutationControls(graphs, nPerm, onProgress) {
  const rows = [];
  let done = 0;
  const sections = Object.entries(graphs).filter(([, rec]) => rec.coords);
  for (const [sec, rec] of sections) {
    const G = rec.G, labels = rec.labels, itf = rec.isInterface;
    const obsCd = contactDensity(G, labels);
    const obsIf = mean(itf.map((v) => (v ? 1 : 0)));
    const obsFr = interfaceFragmentation(G, itf, rec.n);
    const nc = [], ni = [], nf = [];
    for (let p = 0; p < nPerm; p++) {
      const perm = shuffled(labels);
      const { isInterface: pit } = deriveInterface(G, perm);
      nc.push(contactDensity(G, perm));
      ni.push(mean(pit.map((v) => (v ? 1 : 0))));
      nf.push(interfaceFragmentation(G, pit, rec.n));
    }
    const cd = empiricalPTwoSided(obsCd, nc);
    const ifr = empiricalPTwoSided(obsIf, ni);
    const fr = empiricalPTwoSided(obsFr, nf);
    rows.push({
      section: sec, ...rec.meta, nPerm,
      contact_density: obsCd, contact_p: cd.p, contact_dir: cd.direction, contact_null_mean: mean(nc),
      interface_fraction: obsIf, interface_p: ifr.p, interface_dir: ifr.direction,
      fragmentation: obsFr, fragmentation_p: fr.p,
      _nullContact: nc,
    });
    done++;
    if (onProgress) onProgress(done, sections.length);
  }
  const qVals = bhFDR(rows.map((r) => r.contact_p));
  rows.forEach((r, i) => { r.contact_q_BH = qVals[i]; });
  return rows;
}

function shuffled(arr) {
  const a = arr.slice();
  for (let i = a.length - 1; i > 0; i--) {
    const j = Math.floor(Math.random() * (i + 1));
    [a[i], a[j]] = [a[j], a[i]];
  }
  return a;
}

// Step 7: spatial vs non-spatial added value (biliary pre/post).
export function spatialVsNonspatial(graphs) {
  const secRows = [];
  for (const [sec, rec] of Object.entries(graphs)) {
    const m = rec.meta;
    const row = {
      section: sec, ...m,
      ns_immune_fraction: mean(rec.labels.map((l) => (l === "Immune" ? 1 : 0))),
      ns_checkpoint: rec.pw.pw_Checkpoint_PD1_PDL1 ? mean(rec.pw.pw_Checkpoint_PD1_PDL1) : NaN,
      sp_interface_fraction: rec.isInterface ? mean(rec.isInterface.map((v) => (v ? 1 : 0))) : NaN,
    };
    if (rec.coords) {
      row.sp_contact_density = contactDensity(rec.G, rec.labels);
      row.sp_boundary_engagement = boundaryEngagement(rec.G, rec.labels);
      row.sp_penetration = immunePenetrationA(rec.G, rec.labels);
      row.sp_exclusion = immuneExclusion(rec.G, rec.labels);
    }
    secRows.push(row);
  }
  const bil = secRows.filter((r) => ["pre", "post"].includes(String(r.timepoint)));
  if (!bil.length) return { results: [], discordant: [] };
  const metricCols = Object.keys(bil[0]).filter((c) => c.startsWith("ns_") || c.startsWith("sp_"));
  const agg = groupMean(bil, ["patient", "timepoint"], metricCols);
  const results = [];
  for (const mcol of metricCols) {
    const wide = pivot(agg, "patient", "timepoint", mcol);
    const pairs = wide.filter((w) => Number.isFinite(w.pre) && Number.isFinite(w.post));
    if (pairs.length < 2) continue;
    const pre = pairs.map((p) => p.pre), post = pairs.map((p) => p.post);
    const d = post.map((v, i) => v - pre[i]);
    results.push({
      metric: mcol, kind: mcol.startsWith("sp_") ? "spatial" : "nonspatial",
      nPatients: pairs.length, meanDelta: mean(d),
      effectSize: rankBiserialPaired(pre, post),
      directionConsistency: Math.max(mean(d.map((x) => (x > 0 ? 1 : 0))), mean(d.map((x) => (x < 0 ? 1 : 0)))),
    });
  }
  // discordant patients: |Δ contact_density| - |Δ immune_fraction|
  let discordant = [];
  const spWide = pivot(agg, "patient", "timepoint", "sp_contact_density");
  const nsWide = pivot(agg, "patient", "timepoint", "ns_immune_fraction");
  if (spWide.length && nsWide.length) {
    const byPatientNs = Object.fromEntries(nsWide.map((r) => [r.patient, r]));
    discordant = spWide
      .filter((r) => Number.isFinite(r.pre) && Number.isFinite(r.post) && byPatientNs[r.patient])
      .map((r) => {
        const ns = byPatientNs[r.patient];
        const spatialShift = Math.abs(r.post - r.pre);
        const nonspatialShift = Number.isFinite(ns.pre) && Number.isFinite(ns.post) ? Math.abs(ns.post - ns.pre) : NaN;
        return { patient: r.patient, spatialShift, nonspatialShift, discordance: spatialShift - nonspatialShift };
      })
      .filter((r) => Number.isFinite(r.discordance))
      .sort((a, b) => b.discordance - a.discordance);
  }
  return { results, discordant };
}

function groupMean(rows, keys, metricCols) {
  const groups = new Map();
  for (const r of rows) {
    const key = keys.map((k) => r[k]).join("||");
    if (!groups.has(key)) groups.set(key, { keyVals: Object.fromEntries(keys.map((k) => [k, r[k]])), rows: [] });
    groups.get(key).rows.push(r);
  }
  return [...groups.values()].map((g) => {
    const out = { ...g.keyVals };
    for (const c of metricCols) out[c] = mean(g.rows.map((r) => r[c]));
    return out;
  });
}

function pivot(rows, indexKey, colKey, valueCol) {
  const groups = new Map();
  for (const r of rows) {
    if (!groups.has(r[indexKey])) groups.set(r[indexKey], { [indexKey]: r[indexKey] });
    groups.get(r[indexKey])[r[colKey]] = r[valueCol];
  }
  return [...groups.values()];
}

export { wilcoxonSignedRank };
