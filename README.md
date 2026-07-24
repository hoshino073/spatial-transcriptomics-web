# spatial-transcriptomics-web

Spatial TME Atlas — an interactive site for a two-arm spatial transcriptomics
study (breast ST-Net foundation arm + biliary Visium pre/post-treatment arm):
a 3D tumor/immune/stromal explorer, a "Scan the Tissue" warm-up game, and the
study findings.

## Upload & Analyze

[`analyze.html`](analyze.html) lets you bring your **own** dataset — a
spot-level table, or a raw-ish expression matrix + coordinates — and runs the
tumor–immune spatial architecture & validation pipeline entirely client-side:

- kNN spatial graph + tumor–immune interface derivation
- the 5 spatial metrics (contact density, boundary engagement, immune
  penetration ×2, immune exclusion, interface fragmentation)
- breast replicate reproducibility (ICC(2,1) + CI, CV, Bland–Altman, Spearman)
- robustness: threshold sensitivity + leave-one-marker-out
- spatial negative controls: per-section label-permutation tests with
  empirical p-values and BH-FDR
- spatial-vs-non-spatial added value on paired pre/post patients
- predicted drug-sensitivity validation/paired-testing (given an existing
  `DrugPredictions.csv` — oncoPredict itself needs R/Bioconductor and can't
  run in a browser, see [`pipeline/stage6_oncopredict.R`](pipeline/stage6_oncopredict.R))

Nothing is uploaded to a server — it's all plain JS in
[`assets/analyze/lib`](assets/analyze/lib), ported from the project's own
Jupyter notebooks (see [`notebooks/`](notebooks)). Click "Load demo dataset"
on the page for a synthetic self-test with zero upload required.

## Repo layout

- `index.html` — the main site (self-contained bundle: manifest of embedded
  assets + a template rendered by the small runtime bundled inside it)
- `analyze.html` + `assets/analyze/` — Upload & Analyze page and its engine
- `notebooks/` — the original Jupyter notebooks behind the pipeline
- `pipeline/stage6_oncopredict.R` — the R/oncoPredict drug-sensitivity stage,
  extracted so it can be run standalone
