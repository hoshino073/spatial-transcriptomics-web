// Step 8: predicted drug-sensitivity formatting, ported from drug_step() in
// spatial-validation.ipynb. This module never re-runs oncoPredict — it only
// validates and paired-tests an already-computed DrugPredictions.csv (wide
// oncoPredict export or a long table), exactly like the notebook.
import { wilcoxonSignedRank, rankBiserialPaired, bhFDR, mean } from "./stats.js";

export const PRIMARY_DRUGS = ["Gemcitabine", "Cisplatin", "5-Fluorouracil", "Oxaliplatin"];

function isPrimary(drug) {
  return PRIMARY_DRUGS.some((p) => String(drug).toLowerCase().includes(p.toLowerCase()));
}

function parseDrugKey(s) {
  const str = String(s);
  const region = str.includes("|") ? str.split("|").pop() : "NA";
  const left = str.split("|")[0];
  const m = left.match(/sample[_-]?([A-Za-z0-9]+?)[_-](pre|post)/i);
  if (m) return { patient: m[1], timepoint: m[2].toLowerCase(), region };
  return { patient: left, timepoint: ["pre", "post"].includes(region) ? region : "NA", region };
}

// header/rows straight from csv.parseCSV(). Returns a long-format table:
// [{patient, timepoint, region, drug, predicted_ic50}, ...]
export function toLongFormat(header, rows) {
  const idCol = header[0];
  const drugCols = header.slice(1);
  const numericDrugCols = drugCols.filter((c) => rows.every((r) => r[c] === "" || Number.isFinite(Number(r[c]))));
  const looksWide = numericDrugCols.length > 10 && String(rows[0]?.[idCol] ?? "").includes("|");
  if (looksWide) {
    const long = [];
    for (const r of rows) {
      const { patient, timepoint, region } = parseDrugKey(r[idCol]);
      for (const d of numericDrugCols) {
        if (r[d] === "") continue;
        long.push({ patient, timepoint, region, drug: d, predicted_ic50: Number(r[d]) });
      }
    }
    return long;
  }
  // already-long: look for patient/timepoint/drug/(predicted_)ic50 columns
  const lower = Object.fromEntries(header.map((h) => [h.toLowerCase(), h]));
  const col = (name, alts) => lower[name] || alts.map((a) => lower[a]).find(Boolean);
  const pCol = col("patient", ["patient_id"]);
  const tCol = col("timepoint", ["time_point", "phase"]);
  const dCol = col("drug", []);
  const vCol = col("predicted_ic50", ["ic50"]);
  const rCol = col("region", []);
  if (!(pCol && tCol && dCol && vCol)) return [];
  return rows.map((r) => ({
    patient: r[pCol], timepoint: String(r[tCol]).toLowerCase(), region: rCol ? r[rCol] : "NA",
    drug: r[dCol], predicted_ic50: Number(r[vCol]),
  }));
}

function pairedByDrug(sub) {
  const byDrug = new Map();
  for (const r of sub) {
    if (!byDrug.has(r.drug)) byDrug.set(r.drug, new Map());
    const byPatTp = byDrug.get(r.drug);
    const key = `${r.patient}||${r.timepoint}`;
    if (!byPatTp.has(key)) byPatTp.set(key, []);
    byPatTp.get(key).push(r.predicted_ic50);
  }
  const out = [];
  for (const [drug, byPatTp] of byDrug.entries()) {
    const patients = new Set([...byPatTp.keys()].map((k) => k.split("||")[0]));
    const pre = [], post = [];
    for (const p of patients) {
      const preVals = byPatTp.get(`${p}||pre`);
      const postVals = byPatTp.get(`${p}||post`);
      if (preVals && postVals) { pre.push(mean(preVals)); post.push(mean(postVals)); }
    }
    if (pre.length < 2) continue;
    const d = post.map((v, i) => v - pre[i]);
    const { pValue } = wilcoxonSignedRank(pre, post);
    out.push({
      drug, nPatients: pre.length, meanDeltaPredictedIC50: mean(d),
      effectSize: rankBiserialPaired(pre, post), pValue,
    });
  }
  const q = bhFDR(out.map((r) => r.pValue));
  out.forEach((r, i) => { r.qBH = q[i]; });
  return out.sort((a, b) => a.meanDeltaPredictedIC50 - b.meanDeltaPredictedIC50);
}

export function drugStep(long, region = "interface") {
  const regions = new Set(long.map((r) => r.region));
  const sub = regions.has(region) ? long.filter((r) => r.region === region) : long;
  const pre = new Set(sub.filter((r) => r.timepoint === "pre").map((r) => r.patient));
  const post = new Set(sub.filter((r) => r.timepoint === "post").map((r) => r.patient));
  const unmatched = [...new Set([...pre, ...post])].filter((p) => !(pre.has(p) && post.has(p)));
  const primary = pairedByDrug(sub.filter((r) => isPrimary(r.drug)));
  const exploratory = pairedByDrug(sub.filter((r) => !isPrimary(r.drug)));
  return { primary, exploratory, unmatchedPatients: unmatched, regionUsed: regions.has(region) ? region : "all (pooled)" };
}
