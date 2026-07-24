import { parseCSV, numericColumns, toCSV } from "./lib/csv.js";
import * as Pipeline from "./lib/pipeline.js";
import { classifyFromExpression, LINEAGE_MARKERS, LINEAGE_TO_CLASS } from "./lib/markers.js";
import { buildSyntheticSpotTable, buildSyntheticDrugPredictions } from "./lib/demo.js";
import { toLongFormat, drugStep, PRIMARY_DRUGS } from "./lib/drug.js";

const $ = (id) => document.getElementById(id);
// Note: table columns may pass `fmt` directly as a formatter, and renderTable()
// always calls formatters as fmt(value, row) — guard `d` so an accidentally
// passed row object can't corrupt toFixed() (it takes an integer, not `3`).
const fmt = (v, d = 3) => (Number.isFinite(v) ? v.toFixed(Number.isInteger(d) ? d : 3) : (v === undefined ? "—" : String(v)));
const pct = (v) => (Number.isFinite(v) ? `${(v * 100).toFixed(1)}%` : "—");

const STATE = {
  rows: null, header: null, mode: null, isSelfTest: false,
  manifest: { loaded: [], verified: [], calculated: [], skipped: [], failed: [], exported: [] },
  graphs: null, results: {}, drugLong: null, drugSelfTest: false,
  classes: [], tumorClass: "Tumor", immuneClass: "Immune",
};

function note(kind, msg) {
  STATE.manifest[kind].push(msg);
  renderManifest();
}

function resetManifest() {
  STATE.manifest = { loaded: [], verified: [], calculated: [], skipped: [], failed: [], exported: [] };
}

// ---------------------------------------------------------------- file input
function wireDropzone(zoneId, inputId, onFile) {
  const zone = $(zoneId), input = $(inputId);
  zone.addEventListener("click", () => input.click());
  input.addEventListener("change", () => { if (input.files[0]) onFile(input.files[0]); });
  ["dragenter", "dragover"].forEach((ev) => zone.addEventListener(ev, (e) => { e.preventDefault(); zone.classList.add("drag"); }));
  ["dragleave", "drop"].forEach((ev) => zone.addEventListener(ev, (e) => { e.preventDefault(); zone.classList.remove("drag"); }));
  zone.addEventListener("drop", (e) => { const f = e.dataTransfer.files[0]; if (f) onFile(f); });
}

function readFileText(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => resolve(reader.result);
    reader.onerror = reject;
    reader.readAsText(file);
  });
}

async function handleSpotTableFile(file) {
  const text = await readFileText(file);
  const { header, rows } = parseCSV(text);
  ingestSpotTable(header, rows, `uploaded spot table "${file.name}"`);
}

async function handleExpressionFile(file) {
  const text = await readFileText(file);
  const { header, rows } = parseCSV(text);
  const normalized = Pipeline.normalizeSpotTable(header, rows);
  const usedCols = new Set(Object.values(normalized.rename));
  const geneCols = numericColumns(header, rows).filter((c) => !usedCols.has(c) && c !== "x" && c !== "y");
  if (geneCols.length < 5) {
    setUploadStatus(`Only ${geneCols.length} numeric gene-like columns detected in "${file.name}" — need marker genes as columns (HGNC symbols) to classify spots. Check the file format.`, "bad");
    return;
  }
  const bySection = new Map();
  normalized.rows.forEach((r, i) => {
    const key = r.section || "section_1";
    if (!bySection.has(key)) bySection.set(key, []);
    bySection.get(key).push(r);
  });
  for (const secRows of bySection.values()) {
    const { lin, pw, sig, spotClass } = classifyFromExpression(secRows, geneCols);
    secRows.forEach((r, i) => {
      r.spot_class = spotClass[i];
      for (const name of Object.keys(lin)) r[`lin_${name}`] = lin[name][i];
      for (const name of Object.keys(pw)) r[`pw_${name}`] = pw[name][i];
      for (const name of Object.keys(sig)) r[`sig_${name}`] = sig[name][i];
    });
  }
  note("calculated", `classified ${normalized.rows.length} spots from ${geneCols.length} marker genes across ${bySection.size} section(s) (client-side marker scoring, ported from final-proj-coords.ipynb Step 5)`);
  ingestSpotTable(header, null, `expression upload "${file.name}"`, normalized.rows);
}

function ingestSpotTable(header, rawRows, sourceLabel, preNormalizedRows) {
  resetManifest();
  const normalized = preNormalizedRows
    ? { rows: preNormalizedRows, rawColumns: header, hasClass: true, hasXY: preNormalizedRows.every((r) => Number.isFinite(r.x) && Number.isFinite(r.y)), notes: [], scoreCols: [] }
    : Pipeline.normalizeSpotTable(header, rawRows);
  if (!normalized.hasClass) {
    setUploadStatus(normalized.notes.join(" "), "bad");
    return;
  }
  STATE.rows = normalized.rows;
  STATE.header = normalized.rawColumns;
  STATE.isSelfTest = false;
  note("loaded", `${sourceLabel}: ${normalized.rows.length} spots, ${new Set(normalized.rows.map((r) => r.section)).size} sections${normalized.hasXY ? " (with coordinates)" : " (NO coordinates)"}`);
  normalized.notes.forEach((n) => note("verified", n));
  STATE.classes = Array.from(new Set(normalized.rows.map((r) => String(r.spot_class)))).sort();
  guessTumorImmune();
  setUploadStatus(`Loaded ${normalized.rows.length} spots across ${new Set(normalized.rows.map((r) => r.section)).size} section(s). Classes found: ${STATE.classes.join(", ")}.`, "ok");
  populateConfig();
  $("btn-run").disabled = false;
}

function guessTumorImmune() {
  STATE.tumorClass = STATE.classes.includes("Tumor") ? "Tumor" : (STATE.classes[0] || "Tumor");
  STATE.immuneClass = STATE.classes.includes("Immune") ? "Immune" : (STATE.classes.find((c) => c !== STATE.tumorClass) || "Immune");
}

function setUploadStatus(msg, kind) {
  const el = $("upload-status");
  el.textContent = msg;
  el.className = `foot-note mt16 badge ${kind}`;
  el.style.display = "inline-flex";
}

async function loadDemo() {
  resetManifest();
  const rows = buildSyntheticSpotTable();
  const header = Object.keys(rows[0]);
  STATE.rows = rows;
  STATE.header = header;
  STATE.isSelfTest = true;
  note("skipped", "no real inputs -> SELF-TEST mode (synthetic data; results are NOT real)");
  note("loaded", `SELF-TEST spot table: ${new Set(rows.map((r) => r.section)).size} sections, ${rows.length} spots`);
  STATE.classes = Array.from(new Set(rows.map((r) => String(r.spot_class)))).sort();
  guessTumorImmune();
  setUploadStatus(`Demo dataset loaded: ${rows.length} spots, ${new Set(rows.map((r) => r.section)).size} sections (2 breast patients x2 replicates, 3 biliary patients x pre/post).`, "info");
  populateConfig();
  $("btn-run").disabled = false;

  const demoDrug = buildSyntheticDrugPredictions();
  ingestDrugTable(demoDrug.header, demoDrug.rows, true);
}

function populateConfig() {
  const tSel = $("cfg-tumor"), iSel = $("cfg-immune");
  tSel.innerHTML = STATE.classes.map((c) => `<option ${c === STATE.tumorClass ? "selected" : ""}>${c}</option>`).join("");
  iSel.innerHTML = STATE.classes.map((c) => `<option ${c === STATE.immuneClass ? "selected" : ""}>${c}</option>`).join("");
  $("config-card").classList.remove("hidden");
}

// -------------------------------------------------------------- drug upload
async function handleDrugFile(file) {
  const text = await readFileText(file);
  const { header, rows } = parseCSV(text);
  ingestDrugTable(header, rows, false);
}

function ingestDrugTable(header, rows, isSelfTest) {
  const long = toLongFormat(header, rows);
  if (!long.length) {
    $("drug-status").textContent = "Could not parse this file as an oncoPredict-style DrugPredictions table (need a wide table keyed like GSMxxx_sample_<id>_<pre|post>|<region>, or a long table with patient/timepoint/drug/predicted_ic50 columns).";
    $("drug-status").className = "foot-note mt16 badge bad";
    return;
  }
  STATE.drugLong = long;
  STATE.drugSelfTest = isSelfTest;
  $("drug-status").textContent = `${isSelfTest ? "Demo " : ""}drug-sensitivity table loaded: ${long.length} (patient, timepoint, drug) rows.`;
  $("drug-status").className = `foot-note mt16 badge ${isSelfTest ? "info" : "ok"}`;
  if (STATE.rows) renderDrugTab();
}

// ---------------------------------------------------------------- run pipeline
async function runPipeline() {
  const btn = $("btn-run");
  btn.disabled = true;
  $("run-progress-wrap").classList.remove("hidden");
  setProgress(0, "Building spatial graphs…");
  await tick();

  const k = Number($("cfg-k").value) || 6;
  const nPerm = Math.min(Math.max(Number($("cfg-nperm").value) || 200, 20), 1000);
  STATE.tumorClass = $("cfg-tumor").value;
  STATE.immuneClass = $("cfg-immune").value;
  const rows = remapClasses(STATE.rows, STATE.tumorClass, STATE.immuneClass);

  const { graphs, nSections, nWithCoords } = Pipeline.buildGraphs(rows, k);
  STATE.graphs = graphs;
  note("calculated", `built spatial graphs for ${nWithCoords}/${nSections} sections (k=${k} nearest neighbours)`);
  await tick();

  STATE.results.audit = Pipeline.audit(rows, graphs);
  note("verified", `audit: ${STATE.results.audit.nSections} sections, ${STATE.results.audit.nPatients} patients, ${STATE.results.audit.nWithCoordinates} with coordinates`);
  setProgress(15, "Computing spatial metrics (Step 3)…"); await tick();

  STATE.results.spatialMetrics = Pipeline.computeSpatialMetrics(graphs);
  note("calculated", `spatial metrics for ${STATE.results.spatialMetrics.section.length} sections -> ${STATE.results.spatialMetrics.patient.length} replicate units`);
  note("exported", "additional_section_spatial_metrics.csv, additional_patient_spatial_metrics.csv");
  setProgress(30, "Breast replicate reproducibility (Step 4)…"); await tick();

  STATE.results.reproducibility = Pipeline.reproducibility(graphs);
  if (STATE.results.reproducibility) {
    const r = STATE.results.reproducibility;
    note("calculated", `ICC(2,1)=${fmt(r.icc)} [${fmt(r.low)},${fmt(r.high)}] n=${r.n}; withinCV=${fmt(r.withinCV)}; Spearman=${fmt(r.spearman)}`);
    note("exported", "breast_reproducibility.csv, fig_icc_forest, fig_replicate_scatter, fig_bland_altman");
  } else {
    note("skipped", "reproducibility: need >=2 patients with >=2 replicate sections");
  }
  setProgress(45, "Robustness — threshold sensitivity & marker ablation (Step 5)…"); await tick();

  STATE.results.threshold = Pipeline.thresholdSensitivity(rows);
  if (STATE.results.threshold.results.length) { note("calculated", STATE.results.threshold.note); note("exported", "threshold_sensitivity_results.csv"); }
  else note("skipped", STATE.results.threshold.note);

  STATE.results.ablation = Pipeline.leaveOneMarkerOut(rows, Object.keys(LINEAGE_MARKERS), LINEAGE_TO_CLASS);
  if (STATE.results.ablation.results.length) { note("calculated", STATE.results.ablation.note); note("exported", "marker_ablation_results.csv"); }
  else note("skipped", STATE.results.ablation.note);
  setProgress(55, `Spatial negative controls — ${nPerm} label permutations per section (Step 6)…`); await tick();

  STATE.results.permutation = await runPermutationsAsync(graphs, nPerm);
  note("calculated", `label-permutation controls on ${STATE.results.permutation.length} sections (${nPerm} perms each)`);
  note("exported", "spatial_permutation_results.csv");
  setProgress(85, "Spatial vs non-spatial added value (Step 7)…"); await tick();

  STATE.results.svn = Pipeline.spatialVsNonspatial(graphs);
  if (STATE.results.svn.results.length) { note("calculated", `spatial-vs-nonspatial effect sizes for ${STATE.results.svn.results.length} metrics`); note("exported", "spatial_vs_nonspatial_results.csv"); }
  else note("skipped", "spatial-vs-nonspatial: insufficient paired biliary data");

  setProgress(100, "Done.");
  await tick();
  $("run-progress-wrap").classList.add("hidden");
  btn.disabled = false;

  $("results-shell").classList.remove("hidden");
  if (STATE.isSelfTest) $("selftest-banner").classList.remove("hidden"); else $("selftest-banner").classList.add("hidden");
  renderAll();
  $("results-shell").scrollIntoView({ behavior: "smooth", block: "start" });
}

function remapClasses(rows, tumorLabel, immuneLabel) {
  if (tumorLabel === "Tumor" && immuneLabel === "Immune") return rows;
  return rows.map((r) => {
    let cls = r.spot_class;
    if (cls === tumorLabel) cls = "Tumor";
    else if (cls === immuneLabel) cls = "Immune";
    else if (cls === "Tumor" || cls === "Immune") cls = `${cls}_orig`;
    return { ...r, spot_class: cls };
  });
}

function setProgress(pct, label) {
  $("run-progress-bar").style.width = `${pct}%`;
  $("run-progress-label").textContent = label;
}
function tick() { return new Promise((res) => setTimeout(res, 0)); }

async function runPermutationsAsync(graphs, nPerm) {
  const sections = Object.entries(graphs).filter(([, r]) => r.coords);
  const results = [];
  let i = 0;
  for (const [sec, rec] of sections) {
    const partial = Pipeline.permutationControls({ [sec]: rec }, nPerm);
    results.push(...partial);
    i++;
    setProgress(55 + Math.round((i / Math.max(sections.length, 1)) * 28), `Permutation controls… section ${i}/${sections.length}`);
    await tick();
  }
  return results;
}

// -------------------------------------------------------------------- render
function renderManifest() {
  const el = $("manifest-log");
  const kinds = ["loaded", "verified", "calculated", "skipped", "failed", "exported"];
  el.innerHTML = kinds.flatMap((k) => STATE.manifest[k].map((m) => `<div class="line"><span class="k-${k}">[${k.toUpperCase()}]</span> ${escapeHtml(m)}</div>`)).join("") || '<div class="line">Run the pipeline to populate the log.</div>';
  el.scrollTop = el.scrollHeight;
}

function escapeHtml(s) { return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c])); }

function renderTable(el, columns, rows, opts = {}) {
  if (!rows || !rows.length) { el.innerHTML = '<div class="foot-note">No rows.</div>'; return; }
  const thead = `<tr>${columns.map((c) => `<th>${c.label || c.key}</th>`).join("")}</tr>`;
  const tbody = rows.map((r) => `<tr>${columns.map((c) => `<td>${c.fmt ? c.fmt(r[c.key], r) : escapeHtml(r[c.key] ?? "")}</td>`).join("")}</tr>`).join("");
  el.innerHTML = `<div class="tablewrap"><table class="data">${thead}${tbody}</table></div>`;
}

function renderAll() {
  renderOverview();
  renderMetrics();
  renderRepro();
  renderRobustness();
  renderSvn();
  renderDrugTab();
  renderExport();
}

function renderOverview() {
  const a = STATE.results.audit;
  $("ov-stats").innerHTML = [
    ["Sections", a.nSections], ["Patients", a.nPatients], ["Spots", a.nSpots],
    ["With coordinates", `${a.nWithCoordinates}/${a.nSections}`],
    ["Biliary pre/post pairs", a.biliaryPairsComplete],
    ["Missing spot_class", a.spotClassMissing],
  ].map(([lbl, num]) => `<div class="stat"><div class="num mono">${num}</div><div class="lbl">${lbl}</div></div>`).join("");

  renderTable($("ov-subtype"), [{ key: "subtype", label: "Subtype" }, { key: "n", label: "Patients" }],
    Object.entries(a.subtypeCounts).map(([subtype, n]) => ({ subtype, n })));

  $("ov-notes").innerHTML = a.biliaryUnmatched.length
    ? `<span class="badge warn">unpaired biliary patients: ${a.biliaryUnmatched.join(", ")}</span>` : "";
  $("ov-cols").textContent = a.scoreColumns.length ? `Pathway/signature/marker columns detected: ${a.scoreColumns.join(", ")}` : "No pw_*/sig_*/lin_* score columns detected.";
}

function renderMetrics() {
  const { section, patient, metricCols } = STATE.results.spatialMetrics;
  renderTable($("metrics-section-table"),
    [{ key: "section" }, { key: "patient" }, ...metricCols.map((m) => ({ key: m, label: m, fmt: (v) => fmt(v) }))],
    section);
  makeBarChart("metrics-chart", patient.map((p) => p.sample),
    metricCols.map((m, i) => ({ label: m, data: patient.map((p) => p[m]), color: palette(i) })));
  $("btn-export-metrics").onclick = () => downloadCSV("additional_section_spatial_metrics.csv", section);
}

function renderRepro() {
  const r = STATE.results.reproducibility;
  const wrap = $("repro-content"), empty = $("repro-empty");
  if (!r) { wrap.classList.add("hidden"); empty.classList.remove("hidden"); return; }
  wrap.classList.remove("hidden"); empty.classList.add("hidden");
  $("repro-stats").innerHTML = [
    ["ICC(2,1)", fmt(r.icc)], ["95% CI", `[${fmt(r.low)}, ${fmt(r.high)}]`],
    ["Within-patient CV", fmt(r.withinCV)], ["Replicate Spearman ρ", fmt(r.spearman)], ["n patients", r.n],
  ].map(([lbl, num]) => `<div class="stat"><div class="num mono">${num}</div><div class="lbl">${lbl}</div></div>`).join("");
  drawForest($("forest-canvas"), r.icc, r.low, r.high);
  makeScatterWithLine("repro-scatter", r.replicateA.map((v, i) => ({ x: v, y: r.replicateB[i] })), "replicate 1", "replicate 2");
  makeScatterWithLine("ba-scatter", r.blandAltman.means.map((m, i) => ({ x: m, y: r.blandAltman.diffs[i] })), "mean of replicates", "replicate difference",
    [{ y: r.blandAltman.md, color: "#e7ecf2" }, { y: r.blandAltman.md + 1.96 * r.blandAltman.sd, color: "#7c8798" }, { y: r.blandAltman.md - 1.96 * r.blandAltman.sd, color: "#7c8798" }]);
}

function renderRobustness() {
  const t = STATE.results.threshold, a = STATE.results.ablation;
  if (t.results.length) {
    renderTable($("thresh-table"), [{ key: "setting" }, { key: "kappa", fmt }, { key: "ari", label: "ARI", fmt }, { key: "pctAgree", label: "% agree", fmt: pct }], t.results);
    makeBarChart("thresh-chart", t.results.map((r) => r.setting), [{ label: "Cohen's κ vs original", data: t.results.map((r) => r.kappa), color: palette(0) }]);
    $("thresh-note").textContent = t.note;
  } else { $("thresh-table").innerHTML = ""; $("thresh-chart-wrap").classList.add("hidden"); $("thresh-note").innerHTML = `<span class="badge warn">${t.note}</span>`; }

  if (a.results.length) {
    renderTable($("ablate-table"), [{ key: "dropped" }, { key: "pctAgree", label: "% agree", fmt: pct }, { key: "kappa", fmt }], a.results);
    $("ablate-note").textContent = a.note;
  } else { $("ablate-table").innerHTML = ""; $("ablate-note").innerHTML = `<span class="badge warn">${a.note}</span>`; }

  const perm = STATE.results.permutation;
  renderTable($("perm-table"),
    [{ key: "section" }, { key: "contact_density", label: "contact density", fmt }, { key: "contact_p", label: "p", fmt: (v) => fmt(v, 4) },
     { key: "contact_q_BH", label: "q (BH-FDR)", fmt: (v) => fmt(v, 4) }, { key: "contact_dir", label: "direction",
       fmt: (v) => `<span class="badge ${v === "segregated" ? "info" : "ok"}">${v}</span>` },
     { key: "sig", label: "significant?", fmt: (_, r) => `<span class="badge ${r.contact_q_BH < 0.05 ? "ok" : "warn"}">${r.contact_q_BH < 0.05 ? "q<0.05" : "n.s."}</span>` }],
    perm);
  if (perm.length) {
    const strongest = perm.slice().sort((a, b) => a.contact_p - b.contact_p)[0];
    drawHistogram($("perm-hist-canvas"), strongest._nullContact, strongest.contact_density, strongest.section);
  }
  $("btn-export-perm").onclick = () => downloadCSV("spatial_permutation_results.csv", perm.map(({ _nullContact, ...rest }) => rest));
}

function renderSvn() {
  const { results, discordant } = STATE.results.svn;
  const wrap = $("svn-content"), empty = $("svn-empty");
  if (!results.length) { wrap.classList.add("hidden"); empty.classList.remove("hidden"); return; }
  wrap.classList.remove("hidden"); empty.classList.add("hidden");
  renderTable($("svn-table"), [{ key: "metric" }, { key: "kind" }, { key: "nPatients", label: "n" }, { key: "meanDelta", label: "mean Δ", fmt },
    { key: "effectSize", label: "effect (rank-biserial)", fmt }, { key: "directionConsistency", label: "direction consistency", fmt: pct }], results);
  makeHorizontalBar("svn-chart", results.map((r) => r.metric), results.map((r) => r.effectSize), results.map((r) => (r.kind === "spatial" ? "#5ec8e5" : "#7c8798")));
  renderTable($("discordant-table"), [{ key: "patient" }, { key: "spatialShift", fmt }, { key: "nonspatialShift", fmt }, { key: "discordance", fmt }], discordant.slice(0, 5));
}

function renderDrugTab() {
  const box = $("drug-results");
  if (!STATE.drugLong) { box.classList.add("hidden"); return; }
  const region = $("cfg-drug-region")?.value || "interface";
  const { primary, exploratory, unmatchedPatients, regionUsed } = drugStep(STATE.drugLong, region);
  box.classList.remove("hidden");
  $("drug-region-used").textContent = `Region used: ${regionUsed}${unmatchedPatients.length ? ` — patients without a pre/post pair: ${unmatchedPatients.join(", ")}` : ""}`;
  renderTable($("drug-primary-table"), [{ key: "drug" }, { key: "nPatients", label: "n" }, { key: "meanDeltaPredictedIC50", label: "mean Δ predicted IC50", fmt },
    { key: "effectSize", label: "effect (rank-biserial)", fmt }, { key: "pValue", label: "p", fmt: (v) => fmt(v, 4) }, { key: "qBH", label: "q (BH-FDR)", fmt: (v) => fmt(v, 4) }], primary);
  renderTable($("drug-exploratory-table"), [{ key: "drug" }, { key: "nPatients", label: "n" }, { key: "meanDeltaPredictedIC50", label: "mean Δ predicted IC50", fmt },
    { key: "effectSize", label: "effect (rank-biserial)", fmt }, { key: "pValue", label: "p", fmt: (v) => fmt(v, 4) }], exploratory.slice(0, 12));
  const ranked = [...primary, ...exploratory].sort((a, b) => a.meanDeltaPredictedIC50 - b.meanDeltaPredictedIC50);
  const top = [...ranked.slice(0, 8), ...ranked.slice(-4)];
  makeHorizontalBar("drug-chart", top.map((r) => r.drug), top.map((r) => r.meanDeltaPredictedIC50), top.map((r) => (PRIMARY_DRUGS.some((p) => r.drug.toLowerCase().includes(p.toLowerCase())) ? "#5ec8e5" : "#7c8798")));
}

function renderExport() {
  $("export-manifest-btn").onclick = () => download("run_manifest.json", JSON.stringify(STATE.manifest, null, 2), "application/json");
  $("export-audit-btn").onclick = () => downloadCSV("existing_analysis_audit.csv", [STATE.results.audit].map((a) => ({ ...a, subtypeCounts: JSON.stringify(a.subtypeCounts), biliaryUnmatched: a.biliaryUnmatched.join(";"), scoreColumns: a.scoreColumns.join(";") })));
  $("export-patient-metrics-btn").onclick = () => downloadCSV("additional_patient_spatial_metrics.csv", STATE.results.spatialMetrics.patient);
}

// ------------------------------------------------------------------- charts
function palette(i) { return ["#5ec8e5", "#5e8ce5", "#7fdcff", "#c8a8ff", "#7fe8ac", "#ffd27f", "#ff8f8f"][i % 7]; }
const chartRegistry = {};

function baseChartOptions(extra = {}) {
  return {
    responsive: true, maintainAspectRatio: false,
    plugins: { legend: { labels: { color: "#c6cfda", font: { family: "IBM Plex Mono", size: 11 } } }, tooltip: { titleFont: { family: "IBM Plex Mono" }, bodyFont: { family: "IBM Plex Mono" } } },
    scales: { x: { ticks: { color: "#8b95a5", font: { family: "IBM Plex Mono", size: 10 } }, grid: { color: "rgba(255,255,255,.06)" } },
      y: { ticks: { color: "#8b95a5", font: { family: "IBM Plex Mono", size: 10 } }, grid: { color: "rgba(255,255,255,.06)" } } },
    ...extra,
  };
}

function makeBarChart(canvasId, labels, datasets) {
  const ctx = $(canvasId).getContext("2d");
  if (chartRegistry[canvasId]) chartRegistry[canvasId].destroy();
  chartRegistry[canvasId] = new Chart(ctx, {
    type: "bar",
    data: { labels, datasets: datasets.map((d) => ({ label: d.label, data: d.data, backgroundColor: d.color, borderRadius: 4 })) },
    options: baseChartOptions(),
  });
}

function makeHorizontalBar(canvasId, labels, data, colors) {
  const ctx = $(canvasId).getContext("2d");
  if (chartRegistry[canvasId]) chartRegistry[canvasId].destroy();
  chartRegistry[canvasId] = new Chart(ctx, {
    type: "bar",
    data: { labels, datasets: [{ data, backgroundColor: colors, borderRadius: 4 }] },
    options: baseChartOptions({ indexAxis: "y", plugins: { legend: { display: false } } }),
  });
}

function makeScatterWithLine(canvasId, points, xlabel, ylabel, hLines = []) {
  const ctx = $(canvasId).getContext("2d");
  if (chartRegistry[canvasId]) chartRegistry[canvasId].destroy();
  const xs = points.map((p) => p.x), ys = points.map((p) => p.y);
  const lo = Math.min(...xs, ...ys), hi = Math.max(...xs, ...ys);
  const datasets = [{ label: "sections", data: points, backgroundColor: "#5ec8e5", pointRadius: 4 }];
  if (!hLines.length) datasets.push({ label: "y = x", data: [{ x: lo, y: lo }, { x: hi, y: hi }], type: "line", borderColor: "#7c8798", borderDash: [4, 4], pointRadius: 0 });
  hLines.forEach((h, i) => datasets.push({ label: `ref ${i}`, data: [{ x: lo, y: h.y }, { x: hi, y: h.y }], type: "line", borderColor: h.color, borderDash: [4, 4], pointRadius: 0 }));
  chartRegistry[canvasId] = new Chart(ctx, {
    type: "scatter",
    data: { datasets },
    options: baseChartOptions({ plugins: { legend: { display: false } }, scales: {
      x: { title: { display: true, text: xlabel, color: "#8b95a5", font: { family: "IBM Plex Mono", size: 10 } }, ticks: { color: "#8b95a5" }, grid: { color: "rgba(255,255,255,.06)" } },
      y: { title: { display: true, text: ylabel, color: "#8b95a5", font: { family: "IBM Plex Mono", size: 10 } }, ticks: { color: "#8b95a5" }, grid: { color: "rgba(255,255,255,.06)" } } } }),
  });
}

function drawForest(canvas, icc, low, high) {
  const ctx = canvas.getContext("2d");
  const w = canvas.width = canvas.clientWidth * 2, h = canvas.height = 90 * 2;
  ctx.setTransform(2, 0, 0, 2, 0, 0);
  ctx.clearRect(0, 0, w, h / 2);
  const pad = 30, plotW = canvas.clientWidth - pad * 2;
  const xmin = Math.min(0, low) - 0.05, xmax = 1;
  const xToPx = (x) => pad + ((x - xmin) / (xmax - xmin)) * plotW;
  ctx.strokeStyle = "rgba(255,255,255,.15)"; ctx.beginPath(); ctx.moveTo(pad, 45); ctx.lineTo(pad + plotW, 45); ctx.stroke();
  ctx.strokeStyle = "#7c8798"; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(xToPx(0.75), 20); ctx.lineTo(xToPx(0.75), 70); ctx.stroke(); ctx.setLineDash([]);
  ctx.fillStyle = "#8b95a5"; ctx.font = "10px IBM Plex Mono"; ctx.fillText("good (0.75)", xToPx(0.75) - 24, 82);
  ctx.strokeStyle = "#5ec8e5"; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(xToPx(low), 45); ctx.lineTo(xToPx(high), 45); ctx.stroke();
  ctx.fillStyle = "#7fdcff"; ctx.beginPath(); ctx.arc(xToPx(icc), 45, 6, 0, 7); ctx.fill();
  ctx.fillStyle = "#e7ecf2"; ctx.font = "11px IBM Plex Mono"; ctx.fillText(`ICC(2,1) = ${fmt(icc)}`, pad, 18);
}

function drawHistogram(canvas, nullVals, observed, label) {
  const ctx = canvas.getContext("2d");
  const w = canvas.width = canvas.clientWidth * 2, h = canvas.height = 220 * 2;
  ctx.setTransform(2, 0, 0, 2, 0, 0);
  const W = canvas.clientWidth, H = 220;
  ctx.clearRect(0, 0, W, H);
  const nBins = 24;
  const lo = Math.min(...nullVals, observed), hi = Math.max(...nullVals, observed);
  const binW = (hi - lo || 1) / nBins;
  const bins = new Array(nBins).fill(0);
  nullVals.forEach((v) => { const b = Math.min(nBins - 1, Math.floor((v - lo) / binW)); bins[b]++; });
  const maxCount = Math.max(...bins, 1);
  const pad = 34, plotW = W - pad * 2, plotH = H - 40;
  const xToPx = (x) => pad + ((x - lo) / (hi - lo || 1)) * plotW;
  ctx.fillStyle = "#8b95a5"; ctx.font = "10px IBM Plex Mono"; ctx.fillText(`Observed vs null · ${label}`, pad, 16);
  bins.forEach((c, i) => {
    const x0 = pad + (i / nBins) * plotW, bw = plotW / nBins;
    const bh = (c / maxCount) * plotH;
    ctx.fillStyle = "rgba(199,201,204,.5)";
    ctx.fillRect(x0, 30 + (plotH - bh), bw - 1, bh);
  });
  ctx.strokeStyle = "#e84a4c"; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(xToPx(observed), 26); ctx.lineTo(xToPx(observed), 30 + plotH); ctx.stroke();
  ctx.fillStyle = "#ff8f8f"; ctx.font = "10px IBM Plex Mono"; ctx.fillText("observed", xToPx(observed) - 20, H - 2);
}

// ------------------------------------------------------------------- export
function downloadCSV(filename, rows) {
  if (!rows.length) return;
  const header = Object.keys(rows[0]);
  download(filename, toCSV(header, rows), "text/csv");
}
function download(filename, content, mime) {
  const blob = new Blob([content], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = filename; a.click();
  URL.revokeObjectURL(url);
}

// -------------------------------------------------------------------- tabs
function wireTabs() {
  document.querySelectorAll(".tabbar button").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".tabbar button").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".tabpanel").forEach((p) => p.classList.add("hidden"));
      btn.classList.add("active");
      $(`panel-${btn.dataset.tab}`).classList.remove("hidden");
      onTabShown(btn.dataset.tab);
    });
  });
}

// Hand-rolled <canvas> plots (forest plot, permutation histogram) read
// clientWidth to size themselves; while their tabpanel is display:none that's
// 0, so they must be (re)drawn once the panel is actually visible.
function onTabShown(tab) {
  if (tab === "repro" && STATE.results.reproducibility) renderRepro();
  if (tab === "robustness" && STATE.results.permutation) renderRobustness();
}

// -------------------------------------------------------------------- init
function init() {
  wireTabs();
  wireDropzone("dropzone-spot", "file-spot", handleSpotTableFile);
  wireDropzone("dropzone-expr", "file-expr", handleExpressionFile);
  wireDropzone("dropzone-drug", "file-drug", handleDrugFile);
  $("btn-demo").addEventListener("click", loadDemo);
  $("btn-run").addEventListener("click", runPipeline);
  renderManifest();
}
document.addEventListener("DOMContentLoaded", init);
