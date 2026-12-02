#!/usr/bin/env Rscript
# Author: Alexander Rahman
# Export a RAW (un-summed) genes x cells sparse count matrix, for a specific
# CellOntology_Name filter (or ALL cells), plus a cell-to-animal_id map --
# needed for genuine equal-CELL-COUNT downsampling (drawing a fresh random
# subsample of cells per seed and re-summing), which cannot be done from an
# already-pre-summed pseudobulk vector. Companion to
# extract_celltype_pseudobulk.R, which only ever writes pre-summed pseudobulk.
#
# Usage: Rscript extract_raw_cells.R <path-to-rds> <tissue> <cell_type_filter|ALL> <out-dir>
#   cell_type_filter: an exact CellOntology_Name value (e.g. "hepatocyte"), or
#   the literal string "ALL" to keep every cell regardless of type.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript extract_raw_cells.R <path-to-rds> <tissue> <cell_type_filter|ALL> <out-dir>")
rds_path <- args[1]
tissue <- args[2]
cell_type_filter <- args[3]
out_dir <- args[4]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

cat("Loading:", rds_path, "\n")
obj <- readRDS(rds_path)
md <- obj@meta.data
md$barcode <- rownames(md)

treatment_map <- c(HC = "control", LAR = "spaceflight")
mouse_num <- sub("^Mouse_", "", md$num)
md$animal_id <- paste0(treatment_map[md$group], "_mouse", mouse_num)

if (cell_type_filter == "ALL") {
  keep <- rep(TRUE, nrow(md))
} else {
  keep <- md$CellOntology_Name == cell_type_filter
}
cat("Keeping", sum(keep), "of", nrow(md), "cells (filter:", cell_type_filter, ")\n")

counts <- tryCatch(GetAssayData(obj, layer = "counts"), error = function(e) GetAssayData(obj, slot = "counts"))
counts_sub <- counts[, keep, drop = FALSE]
animal_id_sub <- md$animal_id[keep]

safe_filter <- gsub("[^A-Za-z0-9]+", "_", cell_type_filter)
prefix <- file.path(out_dir, paste0("rawcells_", tissue, "_", safe_filter))

Matrix::writeMM(counts_sub, paste0(prefix, "_matrix.mtx"))
writeLines(rownames(counts_sub), paste0(prefix, "_genes.txt"))
write.csv(data.frame(barcode = colnames(counts_sub), animal_id = animal_id_sub),
          paste0(prefix, "_cells.csv"), row.names = FALSE)

cat("Wrote", paste0(prefix, "_matrix.mtx"), "(", nrow(counts_sub), "genes x", ncol(counts_sub), "cells )\n")
cat("Wrote", paste0(prefix, "_genes.txt"), "\n")
cat("Wrote", paste0(prefix, "_cells.csv"), "\n")
cat("Per-animal cell counts in this export:\n")
print(table(animal_id_sub))
cat("\nDone.\n")
