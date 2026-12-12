#!/usr/bin/env Rscript
# DevKidCC classification of a genes x cells matrix exported by hkoca annotation.
# Writes one row per cell with the DevKidCC metadata columns.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(DevKidCC)
})

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

input_dir <- arg_value("--input_dir")
output_csv <- arg_value("--output_csv")
threshold <- as.numeric(arg_value("--threshold", "0.7"))
log_normalized <- "--log_normalized" %in% args
if (is.null(input_dir) || is.null(output_csv)) {
  stop("Usage: devkidcc_annotate.R --input_dir DIR --output_csv FILE [--threshold 0.7] [--log_normalized]")
}

mat <- as(Matrix::readMM(file.path(input_dir, "matrix.mtx")), "CsparseMatrix")
rownames(mat) <- readLines(file.path(input_dir, "features.tsv"))
colnames(mat) <- readLines(file.path(input_dir, "barcodes.tsv"))

seu <- CreateSeuratObject(counts = mat, assay = "RNA", min.cells = 0, min.features = 0)
if (log_normalized) {
  LayerData(seu, assay = "RNA", layer = "data") <- LayerData(seu, assay = "RNA", layer = "counts")
} else {
  seu <- NormalizeData(seu, verbose = FALSE)
}

message("Running DevKidCC on ", ncol(seu), " cells (threshold = ", threshold, ")")
seu <- DKCC(seu, threshold = threshold)

md <- seu[[]]
cols <- intersect(
  c("LineageID", "LineageID_max", "DKCC", "NephronID", "SegmentID", "StromaID", "UrEpID"),
  colnames(md)
)
out <- data.frame(cell = rownames(md), md[, cols, drop = FALSE], check.names = FALSE)
write.csv(out, output_csv, row.names = FALSE)
message("Wrote DevKidCC labels: ", output_csv)
