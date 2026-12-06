# Export the authors' Seurat objects (GSE160370: FullDataSet_Merge, MaleDataSet_MaleMerge,
# FemaleDataSet_FemaleMerge) to plain files the pipeline reads, under .cache/palmateer/:
#
#   <set>/metadata.tsv.gz   per cell: the authors' meta.data columns (`replicate`
#                           MR1/MR2/FR1/FR2; the clusters `RNA_snn_res.*`; the cluster
#                           names `FullAnnotation`; the marker-based annotation columns)
#   full/matrix.mtx.gz      raw UMI counts (RNA@counts) of every cell of the full data set,
#                           genes x cells (the male and female sets are its cells, by sex)
#   full/features.tsv.gz    gene symbol <tab> gene symbol (the objects carry symbols only)
#   full/barcodes.tsv.gz    cell names
#
# Base R reads the objects without Seurat installed (the slots are plain attributes);
# Matrix (a recommended package) handles the dgCMatrix counts.
#
# Usage (from the repo root):  Rscript projects/palmateer_2023/export_seurat.R
#   .cache/palmateer/GSE160370_<object>.rds must exist (GEO, gunzipped).

suppressMessages(library(Matrix))

gz_lines <- function(lines, path) {
  con <- gzfile(path, "w"); writeLines(lines, con); close(con)
}

base <- file.path(".cache", "palmateer")
sets <- c(full = "FullDataSet_Merge", male = "MaleDataSet_MaleMerge", female = "FemaleDataSet_FemaleMerge")
for (set in names(sets)) {
  t0 <- Sys.time()
  out <- file.path(base, set)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  o <- suppressWarnings(readRDS(file.path(base, paste0("GSE160370_", sets[[set]], ".rds"))))
  md <- attr(o, "meta.data")
  mdo <- data.frame(barcode = rownames(md), md, check.names = FALSE)
  con <- gzfile(file.path(out, "metadata.tsv.gz"), "w")
  write.table(mdo, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  if (set == "full") {
    counts <- attr(attr(o, "assays")$RNA, "counts")
    stopifnot(identical(colnames(counts), rownames(md)))
    mtx <- file.path(out, "matrix.mtx")
    writeMM(counts, mtx)
    system2("gzip", c("-f", mtx))
    gz_lines(paste(rownames(counts), rownames(counts), sep = "\t"), file.path(out, "features.tsv.gz"))
    gz_lines(colnames(counts), file.path(out, "barcodes.tsv.gz"))
    cat(sprintf("full counts: %d genes x %d cells, %d non-zero\n", nrow(counts), ncol(counts), length(counts@x)))
    rm(counts)
  }
  cat(sprintf("%s: %d cells, %d metadata columns; %.0f s\n", set, nrow(md), ncol(md),
              as.numeric(Sys.time() - t0, units = "secs")))
  rm(o, md, mdo); invisible(gc())
}
