# =============================================================================
# STAGE 6 (R) — Drug-sensitivity prediction with oncoPredict + GDSC2
# KAGGLE-READY, AUTO-DISCOVERY VERSION.  Set Settings -> Language -> R.
# =============================================================================
# Extracted verbatim from notebooks/final-proj-r.ipynb so it can be run
# standalone (Kaggle / RStudio / Colab-R) to produce DrugPredictions.csv, which
# the "Upload & Analyze" page's Drug Sensitivity tab can then load and
# paired-test. This step needs R + Bioconductor + the GDSC2 reference dataset
# (hundreds of MB of cell-line expression/response data) and therefore cannot
# run inside a static web page — see analyze.html's Drug Sensitivity tab for
# the browser-side validation/plotting that picks up where this leaves off.
#
# You do NOT need to edit any paths. This script searches everything you've
# attached under /kaggle/input and finds:
#   - pseudobulk_expr_symbols.csv   (from your committed Python notebook)
#   - pseudobulk_meta.csv           (optional; enables the post-vs-pre delta)
#   - GDSC2_Expr*.rds               (GDSC2 expression; long filename is fine)
#   - GDSC2_Res*.rds                (GDSC2 drug response / IC50)
# It reads from /kaggle/input (read-only) and writes to /kaggle/working.
# Requires Internet ON (first run installs oncoPredict from Bioconductor).
# =============================================================================

suppressMessages({library(utils)})

## ---- helper: find the first file matching any pattern under /kaggle/input ---
find_one <- function(patterns, label) {
  roots <- c("/kaggle/input")
  for (root in roots) {
    for (pat in patterns) {
      hits <- list.files(root, pattern = pat, recursive = TRUE,
                         full.names = TRUE, ignore.case = TRUE)
      if (length(hits)) return(hits[[1]])
    }
  }
  stop(sprintf("Could not find %s under /kaggle/input. Patterns tried: %s",
               label, paste(patterns, collapse = ", ")))
}

# ---- OPTIONAL manual overrides: leave "" to auto-discover -------------------
EXPR_CSV_OVERRIDE  <- ""
META_CSV_OVERRIDE  <- ""
GDSC_EXPR_OVERRIDE <- ""   # e.g. "/kaggle/input/gdsc2-expr/GDSC2_Expr (RMA Normalized and Log Transformed).rds"
GDSC_RES_OVERRIDE  <- ""   # e.g. "/kaggle/input/gdsc-res/GDSC2_Res.rds"

EXPR_CSV  <- if (nzchar(EXPR_CSV_OVERRIDE))  EXPR_CSV_OVERRIDE  else find_one(c("pseudobulk_expr_symbols\\.csv$"), "pseudobulk_expr_symbols.csv")
META_CSV  <- if (nzchar(META_CSV_OVERRIDE))  META_CSV_OVERRIDE  else tryCatch(find_one(c("pseudobulk_meta\\.csv$"), "pseudobulk_meta.csv"), error = function(e) NA_character_)
GDSC_EXPR <- if (nzchar(GDSC_EXPR_OVERRIDE)) GDSC_EXPR_OVERRIDE else find_one(c("GDSC2_Expr.*\\.rds$", "GDSC2.*Expr.*\\.rds$"), "GDSC2_Expr*.rds")
GDSC_RES  <- if (nzchar(GDSC_RES_OVERRIDE))  GDSC_RES_OVERRIDE  else find_one(c("GDSC2_Res.*\\.rds$",  "GDSC2.*Res.*\\.rds$"),  "GDSC2_Res*.rds")

OUT_DIR <- "/kaggle/working"
# oncoPredict ALWAYS writes to "./calcPhenotype_Output/" in the current working
# dir, so cd into OUT_DIR first (all input paths above are absolute, so safe).
setwd(OUT_DIR)

cat("Resolved inputs:\n")
cat("  pseudobulk expr :", EXPR_CSV,  "\n")
cat("  pseudobulk meta :", ifelse(is.na(META_CSV), "(not found - delta step skipped)", META_CSV), "\n")
cat("  GDSC2 expr      :", GDSC_EXPR, "\n")
cat("  GDSC2 res       :", GDSC_RES,  "\n\n")

## ---- install oncoPredict (first run only; ~5-10 min) ------------------------
if (!requireNamespace("oncoPredict", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(c("sva", "preprocessCore", "GenomicFeatures"),
                       update = FALSE, ask = FALSE)
  install.packages("oncoPredict", repos = "https://cloud.r-project.org")
}
suppressMessages(library(oncoPredict))
suppressMessages(library(data.table))

## ---- load region pseudobulk (genes x regions, HGNC symbols) -----------------
expr <- as.matrix(fread(EXPR_CSV), rownames = 1)
storage.mode(expr) <- "numeric"
cat("pseudobulk:", nrow(expr), "genes x", ncol(expr), "regions\n")

## ---- GDSC2 training data ----------------------------------------------------
GDSC2_Expr <- readRDS(GDSC_EXPR)   # genes x cell lines
GDSC2_Res  <- readRDS(GDSC_RES)    # cell lines x drugs (IC50)
cat("GDSC2 expr:", nrow(GDSC2_Expr), "x", ncol(GDSC2_Expr),
    "| GDSC2 res:", nrow(GDSC2_Res), "x", ncol(GDSC2_Res), "\n\n")

## ---- predict IC50 per region (lower = more sensitive) -----------------------
calcPhenotype(
  trainingExprData         = GDSC2_Expr,
  trainingPtype            = GDSC2_Res,
  testExprData             = expr,
  batchCorrect             = "eb",       # ComBat batch correction
  powerTransformPhenotype  = TRUE,
  removeLowVaryingGenes    = 0.2,
  minNumSamples            = 10,
  printOutput              = TRUE,
  removeLowVaringGenesFrom = "homogenizeData",
  folder                   = TRUE     # <-- must be a LOGICAL flag, NOT a path.
)                                     # writes ./calcPhenotype_Output/ under OUT_DIR
# -> /kaggle/working/calcPhenotype_Output/DrugPredictions.csv

## ---- (optional) post-vs-pre drug-sensitivity delta --------------------------
pred_path <- list.files(OUT_DIR, pattern = "DrugPredictions.csv$",
                        recursive = TRUE, full.names = TRUE)[1]
if (!is.na(pred_path) && !is.na(META_CSV) && file.exists(META_CSV)) {
  pred <- as.data.frame(fread(pred_path)); rownames(pred) <- pred[[1]]; pred[[1]] <- NULL
  meta <- as.data.frame(fread(META_CSV)); rownames(meta) <- meta$region
  zone <- meta[rownames(pred), "zone"]
  a <- colMeans(pred[zone == "post", , drop = FALSE], na.rm = TRUE)   # treated
  b <- colMeans(pred[zone == "pre",  , drop = FALSE], na.rm = TRUE)   # untreated
  delta <- sort(a - b)                                                # negative = more sensitive post
  write.csv(data.frame(drug = names(delta), delta_post_minus_pre = as.numeric(delta)),
            file.path(OUT_DIR, "drugIC50delta_btc_post_vs_pre.csv"), row.names = FALSE)
  cat("\nTop drugs MORE sensitive post-treatment (most negative delta):\n")
  print(head(delta, 10))
}
cat("\nDone. See /kaggle/working/calcPhenotype_Output/DrugPredictions.csv\n")
