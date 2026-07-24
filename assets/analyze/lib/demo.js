// Synthetic self-test dataset, ported from spatial-validation.ipynb Step 0.8
// (build_synthetic / _synth_section): 2 breast patients x 2 replicate sections,
// 3 biliary patients x pre/post, with coordinates and pathway scores, purely so
// the whole pipeline can be exercised end-to-end with zero upload.

function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function gaussian(rng) {
  const u1 = Math.max(rng(), 1e-12), u2 = rng();
  return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
}

function synthSection(section, patient, dataset, group, timepoint, subtype, n = 180, seed = 0) {
  const rng = mulberry32(seed * 7919 + 13);
  const cx = [0, 1, 2, 3].map(() => rng() * 40);
  const cy = [0, 1, 2, 3].map(() => rng() * 40);
  const perBlob = Math.floor(n / 4);
  const pts = [];
  for (let b = 0; b < 4; b++) {
    for (let i = 0; i < perBlob; i++) {
      pts.push([cx[b] + gaussian(rng) * 4, cy[b] + gaussian(rng) * 4]);
    }
  }
  const rows = pts.map(([x, y]) => {
    const tumourP = 1 / (1 + Math.exp((x - 20) / 4));
    const r = rng();
    let cls;
    if (r < 0.55 * tumourP) cls = "Tumor";
    else if (r < 0.55 * tumourP + 0.25 * (1 - tumourP) + 0.15) cls = "Immune";
    else if (r < 0.9) cls = "Stromal";
    else cls = "Transitional";
    return {
      section, patient, dataset, group, timepoint, subtype,
      x, y, spot_class: cls,
      pw_Checkpoint_PD1_PDL1: gaussian(rng) * 0.3,
      pw_CXCL12_CXCR4: gaussian(rng) * 0.3,
      pw_TGFb: gaussian(rng) * 0.3,
      pw_MIF_CD74: gaussian(rng) * 0.3,
      sig_TLS: gaussian(rng) * 0.3,
    };
  });
  return rows;
}

export function buildSyntheticSpotTable() {
  const specs = [
    ["BR_P1_s1", "P1", "breast", "LumA", "NA", "LumA"],
    ["BR_P1_s2", "P1", "breast", "LumA", "NA", "LumA"],
    ["BR_P2_s1", "P2", "breast", "TNBC", "NA", "TNBC"],
    ["BR_P2_s2", "P2", "breast", "TNBC", "NA", "TNBC"],
  ];
  for (const pid of ["B38", "B41", "B43"]) {
    specs.push([`${pid}_pre`, pid, "biliary", "BTC", "pre", "BTC"]);
    specs.push([`${pid}_post`, pid, "biliary", "BTC", "post", "BTC"]);
  }
  let rows = [];
  specs.forEach(([sec, pid, ds, grp, tp, sub], i) => {
    rows = rows.concat(synthSection(sec, pid, ds, grp, tp, sub, 180, i));
  });
  return rows;
}

// A small synthetic oncoPredict-style wide DrugPredictions table (pre/post,
// interface region) so the drug-sensitivity panel is demoable without a real
// R/oncoPredict run.
export function buildSyntheticDrugPredictions() {
  const rng = mulberry32(4242);
  // Primary drugs first, then enough exploratory drugs to realistically mirror
  // an oncoPredict GDSC2 export (~hundreds of columns) — toLongFormat() only
  // treats a table as wide-format oncoPredict output past >10 numeric columns
  // (matching the notebook's own `len(num.columns) > 10` heuristic), so a
  // too-narrow demo table would misparse as already-long and yield nothing.
  const drugs = [
    "Gemcitabine", "Cisplatin", "5-Fluorouracil", "Oxaliplatin",
    "Pembrolizumab_exp", "Paclitaxel", "Irinotecan", "Docetaxel",
    "Carboplatin", "Etoposide", "Vinorelbine", "Topotecan",
    "Doxorubicin", "Cyclophosphamide", "Methotrexate",
  ];
  const header = ["sample_region", ...drugs];
  const rows = [];
  for (const pid of ["B38", "B41", "B43"]) {
    for (const tp of ["pre", "post"]) {
      const row = { sample_region: `GSM_sample_${pid}_${tp}|interface` };
      for (const d of drugs) row[d] = (2.0 + gaussian(rng) * 0.4).toFixed(4);
      rows.push(row);
    }
  }
  return { header, rows };
}
