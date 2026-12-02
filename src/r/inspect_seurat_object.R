#!/usr/bin/env Rscript
# Author: Alexander Rahman
# Inspect an unfamiliar Seurat .rds object's structure before writing any
# extraction logic against it -- we don't know Grandke et al.'s metadata
# schema (column names for cell type, sample/animal ID, etc.) ahead of time.
# Usage: Rscript inspect_seurat_object.R <path-to-rds>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript inspect_seurat_object.R <path-to-rds>")
rds_path <- args[1]

suppressPackageStartupMessages(library(Seurat))

cat("Loading:", rds_path, "\n")
obj <- readRDS(rds_path)

cat("\n=== class ===\n")
print(class(obj))

cat("\n=== Seurat object summary (print) ===\n")
print(obj)

cat("\n=== Assay names ===\n")
print(names(obj@assays))

cat("\n=== meta.data: dim ===\n")
print(dim(obj@meta.data))

cat("\n=== meta.data: column names ===\n")
print(colnames(obj@meta.data))

cat("\n=== meta.data: str ===\n")
str(obj@meta.data)

cat("\n=== meta.data: head (first 10 rows) ===\n")
print(head(obj@meta.data, 10))

for (col in colnames(obj@meta.data)) {
  if (is.character(obj@meta.data[[col]]) || is.factor(obj@meta.data[[col]])) {
    n_unique <- length(unique(obj@meta.data[[col]]))
    if (n_unique <= 40) {
      cat("\n=== unique values: ", col, " (", n_unique, ") ===\n", sep = "")
      print(table(obj@meta.data[[col]], useNA = "ifany"))
    } else {
      cat("\n=== column '", col, "' has ", n_unique, " unique values (skipping table) ===\n", sep = "")
    }
  }
}

cat("\n=== default assay ===\n")
print(DefaultAssay(obj))

cat("\n=== counts matrix dim (default assay) ===\n")
counts <- tryCatch(
  GetAssayData(obj, layer = "counts"),
  error = function(e) GetAssayData(obj, slot = "counts")
)
print(dim(counts))
cat("class of counts matrix:", class(counts)[1], "\n")

cat("\n=== first 5 gene names ===\n")
print(head(rownames(counts), 5))

cat("\n=== first 5 cell barcodes ===\n")
print(head(colnames(counts), 5))

cat("\nDone.\n")
