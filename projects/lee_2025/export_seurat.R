# Export the cell annotation of the authors' integrated three-species Seurat object
# (Zenodo 15016454, Plots_Data/TrioBrain.integrated_slim_labeled_final.rds) to
# .cache/lee_2025/metadata.tsv.gz: per cell, its meta.data columns plus `ClusterLabel`,
# the object's identities (Idents), which carry the final labels (the authors'
# Final_cell_id_anno.R / Cell_type_frequencies.R).
#
# Base R reads the object without Seurat installed (the slots are plain attributes).
# Expression comes from the authors' CellRanger matrices, not this object.
#
# Usage (from the repo root):  Rscript projects/lee_2025/export_seurat.R

base <- file.path(".cache", "lee_2025")
t0 <- Sys.time()
o <- suppressWarnings(readRDS(file.path(base, "TrioBrain.integrated_slim_labeled_final.rds")))
md <- attr(o, "meta.data")
idents <- attr(o, "active.ident")
stopifnot(identical(names(idents), rownames(md)))
rm(o); invisible(gc())
md$ClusterLabel <- as.character(idents)
mdo <- data.frame(barcode = rownames(md), md, check.names = FALSE)
con <- gzfile(file.path(base, "metadata.tsv.gz"), "w")
write.table(mdo, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
cat(sprintf("%d cells, %d columns, %d labels; %.0f s\n", nrow(md), ncol(md),
            length(unique(md$ClusterLabel)), as.numeric(Sys.time() - t0, units = "secs")))
