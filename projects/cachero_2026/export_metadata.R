# Export the authors' per-cell annotation (github.com/FlyNeuroAtlas/DevSeqVNC, metadata/:
# VNC_metadata.rds, VNC_neurons_metadata.rds, VNC_glia_metadata.rds; data frames, one row
# per cell, rownames <library>_<barcode>) to .cache/cachero_2026/metadata.tsv.gz: one row
# per cell of the full atlas with its library, stage, sex and the label columns of the
# neuron and glia objects (empty where the cell is not in that object).
#
# Usage (from the repo root):  Rscript projects/cachero_2026/export_metadata.R

base <- file.path(".cache", "cachero_2026")
a <- readRDS(file.path(base, "meta", "VNC_metadata.rds"))
n <- readRDS(file.path(base, "meta", "VNC_neurons_metadata.rds"))
g <- readRDS(file.path(base, "meta", "VNC_glia_metadata.rds"))
stopifnot(all(rownames(n) %in% rownames(a)), all(rownames(g) %in% rownames(a)))
out <- data.frame(cell = rownames(a), library = a$orig.ident, stage = a$Stage, sex = a$Sex,
                  CellType = a$CellType, stringsAsFactors = FALSE)
for (col in c("hemilineage", "birthtime", "neurotransmitter", "amines", "precursorsAnnotation"))
  out[[col]] <- as.character(n[[col]])[match(out$cell, rownames(n))]
out$GliaCellType <- as.character(g$GliaCellType)[match(out$cell, rownames(g))]
con <- gzfile(file.path(base, "metadata.tsv.gz"), "w")
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
close(con)
cat(sprintf("%d cells (%d neurons, %d glia)\n", nrow(out), nrow(n), nrow(g)))
