// Marker / pathway / TLS gene panels, ported verbatim (HGNC symbols) from
// final-proj-coords.ipynb Step 0 config + Step 5 scoring, so a user who
// uploads a raw-ish expression matrix (genes as columns, HGNC symbols) can be
// classified into Tumor/Immune/Stromal/Transitional the same way the notebook
// pipeline does it, entirely client-side.

export const LINEAGE_MARKERS = {
  Epithelial_Tumor: ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "KRT5", "CDH1", "ELF3", "ERBB2"],
  Tcell: ["CD3D", "CD3E", "CD3G", "CD2", "CD8A", "CD4", "TRAC", "IL7R"],
  Bcell_Plasma: ["CD79A", "CD79B", "MS4A1", "CD19", "MZB1", "IGHG1", "JCHAIN"],
  Fibroblast: ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FAP", "ACTA2"],
  Macrophage_Myeloid: ["CD68", "CD163", "LYZ", "CD14", "ITGAX", "AIF1", "C1QA", "C1QB"],
  Endothelial: ["PECAM1", "VWF", "CDH5", "CLDN5", "FLT1"],
};

export const LINEAGE_TO_CLASS = {
  Epithelial_Tumor: "Tumor",
  Tcell: "Immune",
  Bcell_Plasma: "Immune",
  Macrophage_Myeloid: "Immune",
  Fibroblast: "Stromal",
  Endothelial: "Stromal",
};

export const PATHWAYS = {
  Checkpoint_PD1_PDL1: ["CD274", "PDCD1", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT"],
  CXCL12_CXCR4: ["CXCL12", "CXCR4", "ACKR3"],
  TGFb: ["TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4"],
  HER2_amplicon: ["ERBB2", "ERBB3", "GRB7", "STARD3", "MIEN1", "PGAP3"],
  MIF_CD74: ["MIF", "CD74", "CD44", "CXCR2", "CXCR4"],
};

export const TLS_SIGNATURE = [
  "CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL18", "CCL19", "CCL21",
  "CXCL9", "CXCL10", "CXCL11", "CXCL13",
];

export const TRANSITION_MARGIN = 0.15;

function mean(a) { return a.length ? a.reduce((s, x) => s + x, 0) / a.length : NaN; }
function std(a) {
  if (a.length < 2) return 0;
  const m = mean(a);
  return Math.sqrt(a.reduce((s, x) => s + (x - m) ** 2, 0) / a.length);
}

// Build a case-insensitive lookup from the uploaded gene columns to canonical symbols.
function buildGeneIndex(geneCols) {
  const idx = new Map();
  geneCols.forEach((g) => idx.set(g.toUpperCase().trim(), g));
  return idx;
}

// Mean of per-gene z-scored expression across the given symbol list, matching _mean_z().
function meanZ(matrix, geneIdx, symbols) {
  const present = symbols.map((s) => geneIdx.get(s)).filter(Boolean);
  if (present.length < 2) return { values: null, nGenes: present.length };
  const n = matrix.length;
  const cols = present.map((g) => matrix.map((row) => Number(row[g]) || 0));
  const z = cols.map((col) => {
    const m = mean(col), s = std(col) || 1;
    return col.map((v) => (v - m) / s);
  });
  const out = new Array(n).fill(0);
  for (let i = 0; i < n; i++) {
    let s = 0;
    for (let c = 0; c < z.length; c++) s += z[c][i];
    out[i] = s / z.length;
  }
  return { values: out, nGenes: present.length };
}

// rows: array of plain objects (one per spot), each with numeric gene-symbol keys.
// Mutates nothing; returns { lin, pw, sig, spotClass } arrays aligned to rows.
export function classifyFromExpression(rows, geneCols) {
  const geneIdx = buildGeneIndex(geneCols);
  const n = rows.length;

  const lin = {};
  for (const [name, genes] of Object.entries(LINEAGE_MARKERS)) {
    const { values } = meanZ(rows, geneIdx, genes);
    lin[name] = values || new Array(n).fill(NaN);
  }
  const pw = {};
  for (const [name, genes] of Object.entries(PATHWAYS)) {
    const { values } = meanZ(rows, geneIdx, genes);
    pw[name] = values || new Array(n).fill(NaN);
  }
  const { values: tlsVals } = meanZ(rows, geneIdx, TLS_SIGNATURE);
  const sig = { TLS: tlsVals || new Array(n).fill(NaN) };

  // z-score each lineage column across spots, then collapse to class scores.
  const linNames = Object.keys(LINEAGE_MARKERS);
  const linZ = {};
  for (const name of linNames) {
    const col = lin[name];
    const finite = col.filter(Number.isFinite);
    const m = mean(finite), s = std(finite) || 1;
    linZ[name] = col.map((v) => (Number.isFinite(v) ? (v - m) / s : -9));
  }
  const classes = Array.from(new Set(Object.values(LINEAGE_TO_CLASS)));
  const spotClass = new Array(n);
  for (let i = 0; i < n; i++) {
    const classScores = classes.map((cls) => {
      const cols = linNames.filter((ln) => LINEAGE_TO_CLASS[ln] === cls);
      return Math.max(...cols.map((c) => linZ[c][i]));
    });
    let top = -Infinity, topIdx = -1, second = -Infinity;
    classScores.forEach((v, idx) => {
      if (v > top) { second = top; top = v; topIdx = idx; }
      else if (v > second) second = v;
    });
    spotClass[i] = (top - second) < TRANSITION_MARGIN ? "Transitional" : classes[topIdx];
  }

  return { lin, pw, sig, spotClass };
}
