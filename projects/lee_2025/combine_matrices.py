#!/usr/bin/env python
"""Lee 2025: one count matrix from the six D. melanogaster libraries (Zenodo).

The authors' CellRanger 7.1.0 filtered matrices (Zenodo 15016454, Drosophila_brain.zip:
brain/Dmel.count/run_count_dmel_brain_<n>/outs/filtered_feature_bc_matrix, the run the
paper's methods describe; GEO's per-sample matrices are an older CellRanger 5.0.1 run)
side by side, as every author cell type spans the six libraries. Cells are named
rep<n>_<barcode> (e.g. rep1_AAACCCAAGACGAGCT-1), as in build_clusters.py's memberships.
The libraries share one feature list (checked).

Reads .cache/lee_2025/dmel/rep<n>/{barcodes,features}.tsv.gz + matrix.mtx.gz; writes
.cache/lee_2025/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}.

Usage:
    uv run python projects/lee_2025/combine_matrices.py
"""

from __future__ import annotations

import gzip
from pathlib import Path

CACHE = Path(__file__).resolve().parents[2] / ".cache" / "lee_2025"
LIBS = ('rep1', 'rep2', 'rep3', 'rep4', 'rep5', 'rep6')


def main() -> None:
    feats = {gzip.decompress((CACHE / "dmel" / lib / "features.tsv.gz").read_bytes()) for lib in LIBS}
    assert len(feats) == 1, "libraries differ in their features"
    heads, bodies = {}, {}
    for lib in LIBS:
        with gzip.open(CACHE / "dmel" / lib / "matrix.mtx.gz", "rt") as fh:
            banner = fh.readline()
            line = fh.readline()
            while line.startswith("%"):
                line = fh.readline()
            heads[lib] = (banner, *map(int, line.split()))
    n_genes = {h[1] for h in heads.values()}
    assert len(n_genes) == 1
    out = CACHE / "combined"
    out.mkdir(parents=True, exist_ok=True)
    (out / "features.tsv.gz").write_bytes(gzip.compress(feats.pop()))
    n_cells = sum(h[2] for h in heads.values())
    n_entries = sum(h[3] for h in heads.values())
    offset = 0
    with gzip.open(out / "matrix.mtx.gz", "wt") as mo, gzip.open(out / "barcodes.tsv.gz", "wt") as bo:
        mo.write(heads[LIBS[0]][0])
        mo.write(f"{n_genes.pop()} {n_cells} {n_entries}\n")
        for lib in LIBS:
            with gzip.open(CACHE / "dmel" / lib / "barcodes.tsv.gz", "rt") as fh:
                bo.writelines(f"{lib}_{b.strip()}\n" for b in fh)
            with gzip.open(CACHE / "dmel" / lib / "matrix.mtx.gz", "rt") as fh:
                line = fh.readline()
                while line.startswith("%"):
                    line = fh.readline()              # the size line follows the comments
                for line in fh:
                    g, c, v = line.split()
                    mo.write(f"{g} {int(c) + offset} {v}\n")
            offset += heads[lib][2]
    print(f"wrote {len(LIBS)} libraries: {n_cells} cells, {n_entries} entries -> {out}")


if __name__ == "__main__":
    main()
