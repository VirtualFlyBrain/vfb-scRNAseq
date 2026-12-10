#!/usr/bin/env python
"""Park 2022: one count matrix from the two sated GEO libraries.

GEO (GSE207799) has a CellRanger filtered matrix (.h5, raw UMI counts) per library;
the authors' Seurat object holds SCT-normalised data, so the GEO counts are used. Only
the sated libraries are loaded (curator 2026-12-09). The expression build reads one
matrix, so the two libraries go side by side, cells named <sample>_<10x barcode> (e.g.
sated_1_AAACCCAAGGTGCTTT-1) as in build_clusters.py's memberships. The libraries share
one feature list (checked); every clustered cell is in its library's barcodes (checked
when written), the rest are left unassigned. Features are FBgn ids plus three transgene
features (mCherry, Gal4AD, Gal4DB), which update_gene_ids.py leaves unmapped.

Reads .cache/park_2022/geo/GSM*_filtered_feature_bc_matrix.h5; writes
.cache/park_2022/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}.

Usage:
    uv run python projects/park_2022/combine_matrices.py
"""

from __future__ import annotations

import gzip
from pathlib import Path

import h5py

REPO_ROOT = Path(__file__).resolve().parents[2]
GEO = REPO_ROOT / ".cache" / "park_2022" / "geo"
OUT = REPO_ROOT / ".cache" / "park_2022" / "combined"
LIBRARIES = {"sated_1": "GSM6318432_2019JUN_water_G4_rep1",
             "sated_2": "GSM6318433_2019JUN_water_G4_rep2"}


def _dec(a) -> list[str]:
    return [x.decode() for x in a[:]]


def main() -> None:
    files = {s: h5py.File(GEO / f"{lib}_filtered_feature_bc_matrix.h5", "r")["matrix"]
             for s, lib in LIBRARIES.items()}
    feats = {tuple(_dec(m["features/id"])) for m in files.values()}
    assert len(feats) == 1, "libraries differ in their features"
    m0 = next(iter(files.values()))
    ids, names, ftype = _dec(m0["features/id"]), _dec(m0["features/name"]), _dec(m0["features/feature_type"])
    n_genes = len(ids)
    n_cells = sum(int(m["shape"][1]) for m in files.values())
    n_entries = sum(len(m["data"]) for m in files.values())
    OUT.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT / "features.tsv.gz", "wt") as fo:
        for row in zip(ids, names, ftype):
            fo.write("\t".join(row) + "\n")
    written: set[str] = set()
    offset = 0
    with gzip.open(OUT / "matrix.mtx.gz", "wt", compresslevel=6) as mo, \
            gzip.open(OUT / "barcodes.tsv.gz", "wt") as bo:
        mo.write("%%MatrixMarket matrix coordinate integer general\n")
        mo.write(f"{n_genes} {n_cells} {n_entries}\n")
        for sample, m in files.items():
            assert int(m["shape"][0]) == n_genes
            for b in _dec(m["barcodes"]):
                written.add(f"{sample}_{b}")
                bo.write(f"{sample}_{b}\n")
            indptr, indices, data = m["indptr"][:], m["indices"][:], m["data"][:]
            for c in range(len(indptr) - 1):                 # CSC: one column per cell
                for k in range(indptr[c], indptr[c + 1]):
                    mo.write(f"{indices[k] + 1} {c + 1 + offset} {data[k]}\n")
            offset += int(m["shape"][1])
    with gzip.open(OUT.parent / "memberships.tsv.gz", "rt") as fh:
        next(fh)                                         # header
        members = {line.split("\t")[0] for line in fh}
    missing = members - written
    assert not missing, f"{len(missing)} clustered cells not in the GEO barcodes"
    print(f"{len(members)} clustered cells, all in the GEO barcodes")
    print(f"wrote {len(LIBRARIES)} libraries: {n_cells} cells x {n_genes} features, "
          f"{n_entries} entries -> {OUT}")


if __name__ == "__main__":
    main()
