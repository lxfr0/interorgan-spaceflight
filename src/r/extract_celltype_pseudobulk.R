#!/usr/bin/env Rscript
# Author: Alexander Rahman
# Extract per-(cell-type, animal) pseudobulk from a Grandke et al. annotated
# Seurat object, using their published CellOntology_Name annotation directly
# (no marker-panel heuristic). Aggregation happens here in R, where the
# sparse count matrix already lives in memory -- only small pseudobulk
# matrices are written out, not the full genes x cells matrix.
#
# Deliberately does NOT re-apply this project's own QC filter (built for
# raw/lightly-filtered CellRanger matrices from the public GEO deposit) --
# these Seurat objects are the authors' own already-QC'd, published cells,
# so re-filtering with thresholds calibrated for a different starting point
# would be redundant or could mismatch its assumptions. QC columns
# (percent.mt, nCount_RNA, nFeature_RNA) are still exported per-cell so any
# future check can be redone from the raw values if wanted.
#
# The Seurat object's own `age` column is NOT propagated per-sample (all
# cells show a single constant value regardless of which mouse they came
# from, contradicting the alternating 3/8/3/8 pattern in the GEO-derived
# sample_manifest.csv, which is independently confirmed consistent for the
# same (treatment, mouse_num) pairing across every tissue) -- so `age` and
# `treatment` covariates must keep coming from sample_manifest.csv, not from
# this object. This script exports the object's raw age/group columns anyway
# for the record, but the animal_id mapping below is what downstream code
# should join against the manifest with.
#
# Usage: Rscript extract_celltype_pseudobulk.R <path-to-rds> <tissue> <out-dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript extract_celltype_pseudobulk.R <path-to-rds> <tissue> <out-dir>")
rds_path <- args[1]
tissue <- args[2]
out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

MIN_CELLS_PER_ANIMAL <- 10

cat("Loading:", rds_path, "\n")
obj <- readRDS(rds_path)

md <- obj@meta.data
md$barcode <- rownames(md)

# animal_id must match sample_manifest.csv's convention exactly:
# treatment ("control"/"spaceflight") + "_mouse" + mouse number.
treatment_map <- c(HC = "control", LAR = "spaceflight")
mouse_num <- sub("^Mouse_", "", md$num)
md$animal_id <- paste0(treatment_map[md$group], "_mouse", mouse_num)
if (any(is.na(md$animal_id))) stop("Unmapped group value(s): ", paste(unique(md$group[is.na(md$animal_id)]), collapse = ", "))

cat("animal_id counts:\n")
print(table(md$animal_id))

# Locked-spec categories (pooling to match the ORIGINAL 3-category marker-
# panel definition used in config/gse295428_celltype_localization_spec.json,
# so this is a like-for-like swap of classification method, not a redefinition
# of what "lymphoid" means):
#   macrophage_monocyte <- CellOntology_Name == "Macrophages/Monocytes"
#   lymphoid            <- CellOntology_Name %in% c("B cell","T cell","natural killer cell")
# No CellOntology_Name value corresponds to "adipocyte" in this dataset (see
# the full per-category counts below) -- "mesenchymal stem cell" is exported
# separately as the closest available analog (preadipocyte/stromal progenitor,
# NOT a mature adipocyte) and left for a human decision on how/whether to use it.
locked_category_map <- list(
  macrophage_monocyte = c("Macrophages/Monocytes"),
  lymphoid = c("B cell", "T cell", "natural killer cell")
)

counts <- tryCatch(GetAssayData(obj, layer = "counts"), error = function(e) GetAssayData(obj, slot = "counts"))
stopifnot(identical(colnames(counts), rownames(md)))

all_types <- sort(unique(md$CellOntology_Name))
cat("\nAll CellOntology_Name categories present in", tissue, ":\n")
print(table(md$CellOntology_Name))

animals <- sort(unique(md$animal_id))

sum_counts_for <- function(cell_mask) {
  # genes x 1 sum across the selected cells; returns NULL if too few cells.
  if (sum(cell_mask) < MIN_CELLS_PER_ANIMAL) return(NULL)
  Matrix::rowSums(counts[, cell_mask, drop = FALSE])
}

build_pseudobulk <- function(category_name, cellontology_values) {
  cols <- list()
  n_cells_per_animal <- list()
  for (a in animals) {
    mask <- md$animal_id == a & md$CellOntology_Name %in% cellontology_values
    n_cells_per_animal[[a]] <- sum(mask)
    s <- sum_counts_for(mask)
    if (!is.null(s)) cols[[a]] <- s
  }
  list(pseudobulk = if (length(cols) > 0) as.data.frame(cols) else NULL,
       n_cells = n_cells_per_animal)
}

cell_count_rows <- list()

# 1) Locked 3-category-spec replacements (2 of the 3 map cleanly; adipocyte does not exist here).
for (cat_name in names(locked_category_map)) {
  res <- build_pseudobulk(cat_name, locked_category_map[[cat_name]])
  if (!is.null(res$pseudobulk)) {
    out_path <- file.path(out_dir, paste0("celltype_pseudobulk_", tissue, "_", cat_name, ".csv"))
    write.csv(data.frame(gene = rownames(counts), res$pseudobulk, check.names = FALSE), out_path, row.names = FALSE)
    cat("Wrote", out_path, "(", ncol(res$pseudobulk), "animals with >=", MIN_CELLS_PER_ANIMAL, "cells )\n")
  } else {
    cat("No animals met the", MIN_CELLS_PER_ANIMAL, "-cell minimum for", cat_name, "-- no file written.\n")
  }
  for (a in animals) cell_count_rows[[length(cell_count_rows) + 1]] <- data.frame(tissue = tissue, animal_id = a, category = cat_name, n_cells = res$n_cells[[a]])
}

# 2) Every individual CellOntology_Name category, for completeness (includes
# "mesenchymal stem cell" as the adipocyte-analog candidate, plus everything
# else, in case a different decomposition is wanted later).
for (ct in all_types) {
  res <- build_pseudobulk(ct, ct)
  safe_name <- gsub("[^A-Za-z0-9]+", "_", ct)
  if (!is.null(res$pseudobulk)) {
    out_path <- file.path(out_dir, paste0("celltype_pseudobulk_", tissue, "_ALLTYPES_", safe_name, ".csv"))
    write.csv(data.frame(gene = rownames(counts), res$pseudobulk, check.names = FALSE), out_path, row.names = FALSE)
  }
  for (a in animals) cell_count_rows[[length(cell_count_rows) + 1]] <- data.frame(tissue = tissue, animal_id = a, category = paste0("ALLTYPES_", ct), n_cells = res$n_cells[[a]])
}

cell_counts_df <- do.call(rbind, cell_count_rows)
cc_path <- file.path(out_dir, paste0("celltype_cell_counts_", tissue, ".csv"))
write.csv(cell_counts_df, cc_path, row.names = FALSE)
cat("Wrote", cc_path, "\n")

# Full per-cell metadata (small: one row per cell, no expression values) for
# provenance -- barcode, animal_id, CellOntology_Name/ID, Overview_CellID,
# QC columns, and the object's own (unreliable, see header note) age/group.
md_out <- md[, c("barcode", "animal_id", "sample", "group", "num", "age", "tissue",
                  "CellOntology_Name", "CellOntology_ID", "Overview_CellID",
                  "percent.mt", "nCount_RNA", "nFeature_RNA")]
md_path <- file.path(out_dir, paste0("celltype_metadata_", tissue, ".csv"))
write.csv(md_out, md_path, row.names = FALSE)
cat("Wrote", md_path, "(", nrow(md_out), "cells )\n")

cat("\nDone:", tissue, "\n")
