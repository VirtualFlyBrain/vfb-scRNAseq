# Export the authors' Seurat objects (Zenodo 10.5281/zenodo.23356581, one per GEO sample) to
# plain files under .cache/yeung_2022/<sample>/:
#
#   metadata.tsv.gz   per cell: barcode, the authors' meta.data columns (seurat_clusters,
#                     SCT_snn_res.*) and `ident`, the object's active identity (cell type)
#   matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz
#                     RNA assay counts (genes x cells; features: symbol<TAB>symbol)
#
# Base R reads the objects without Seurat installed (the slots are plain attributes);
# Matrix (a recommended package) handles the dgCMatrix counts.
#
# Usage (from the repo root):  Rscript projects/yeung_2022/export_seurat.R
#   .cache/yeung_2022/zenodo/Adult_<n>D_<Sex>_CommBio.rds must exist.

suppressMessages(library(Matrix))

gz_lines <- function(lines, path) {
  con <- gzfile(path, "w"); writeLines(lines, con); close(con)
}

base <- file.path(".cache", "yeung_2022")
objs <- c(male_1d = "Adult_1D_Male", male_3d = "Adult_3D_Male", male_7d = "Adult_7D_Male",
          female_1d = "Adult_1D_Female")
for (s in names(objs)) {
  out <- file.path(base, s)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  o <- suppressWarnings(readRDS(file.path(base, "zenodo", paste0(objs[[s]], "_CommBio.rds"))))
  md <- attr(o, "meta.data")
  ident <- attr(o, "active.ident")[rownames(md)]
  mdo <- data.frame(barcode = rownames(md), md, ident = as.character(ident), check.names = FALSE)
  con <- gzfile(file.path(out, "metadata.tsv.gz"), "w")
  write.table(mdo, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  counts <- attr(attr(o, "assays")$RNA, "counts")
  stopifnot(identical(colnames(counts), rownames(md)))
  mtx <- file.path(out, "matrix.mtx")
  writeMM(counts, mtx)
  system2("gzip", c("-f", mtx))
  gz_lines(paste(rownames(counts), rownames(counts), sep = "\t"), file.path(out, "features.tsv.gz"))
  gz_lines(colnames(counts), file.path(out, "barcodes.tsv.gz"))
  cat(sprintf("%s: %d cells, %d genes, integer counts: %s\n", s, nrow(md), nrow(counts),
              all(counts@x == round(counts@x))))
  rm(o, md, mdo, counts); invisible(gc())
}
