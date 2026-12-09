#!/usr/bin/env python
"""Yeung 2022: one count matrix from the four GEO libraries.

GEO (GSE214510) has a CellRanger 6 filtered matrix per library (raw counts; the Zenodo
objects hold SoupX-corrected, non-integer counts, so these are used instead); the
expression build reads one matrix, so the libraries go side by side, cells named
<clustering>_<10x barcode> (e.g. male_1d_AAACCCAAGAGAGCAA-1) as in build_clusters.py's
memberships. The libraries share one gene list (checked); every cell of the authors'
objects is in its library's barcodes (checked when written), the rest are left unassigned.

Reads .cache/yeung_2022/geo/GSM*_<sample>_{barcodes,features,matrix}; writes
.cache/yeung_2022/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}.

Usage:
    uv run python projects/yeung_2022/combine_matrices.py
"""

from __future__ import annotations

import gzip
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
GEO = REPO_ROOT / ".cache" / "yeung_2022" / "geo"
OUT = REPO_ROOT / ".cache" / "yeung_2022" / "combined"
LIBRARIES = {"male_1d": "GSM6607490_A1D_M", "male_3d": "GSM6607491_A3D_M",
             "male_7d": "GSM6607492_A7D_M", "female_1d": "GSM6607493_A1D_F"}


def _header(path: Path) -> tuple[str, int, int, int]:
    """(banner, genes, cells, entries) of a MatrixMarket coordinate file."""
    with gzip.open(path, "rt") as fh:
        banner = fh.readline()
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        g, c, n = map(int, line.split())
    return banner, g, c, n


def main() -> None:
    genes = {gzip.decompress((GEO / f"{lib}_features.tsv.gz").read_bytes()) for lib in LIBRARIES.values()}
    assert len(genes) == 1, "libraries differ in their genes"
    heads = {lib: _header(GEO / f"{lib}_matrix.mtx.gz") for lib in LIBRARIES.values()}
    n_genes = {h[1] for h in heads.values()}
    assert len(n_genes) == 1
    banner = next(iter(heads.values()))[0]
    n_cells = sum(h[2] for h in heads.values())
    n_entries = sum(h[3] for h in heads.values())
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "features.tsv.gz").write_bytes(gzip.compress(genes.pop()))
    offset = 0
    with gzip.open(OUT / "matrix.mtx.gz", "wt", compresslevel=6) as mo, \
            gzip.open(OUT / "barcodes.tsv.gz", "wt") as bo:
        written: set[str] = set()
        mo.write(banner)
        mo.write(f"{n_genes.pop()} {n_cells} {n_entries}\n")
        for clustering, lib in LIBRARIES.items():
            with gzip.open(GEO / f"{lib}_barcodes.tsv.gz", "rt") as fh:
                for b in fh:
                    written.add(f"{clustering}_{b.strip()}")
                    bo.write(f"{clustering}_{b.strip()}\n")
            with gzip.open(GEO / f"{lib}_matrix.mtx.gz", "rt") as fh:
                line = fh.readline()
                while line.startswith("%"):
                    line = fh.readline()                 # the size line follows the comments
                for line in fh:
                    g, c, v = line.split()
                    mo.write(f"{g} {int(c) + offset} {v}\n")
            offset += heads[lib][2]
    with gzip.open(OUT.parent / "memberships.tsv.gz", "rt") as fh:
        next(fh)                                  # header
        members = {line.split("\t")[0] for line in fh}
    missing = members - written
    assert not missing, f"{len(missing)} clustered cells not in the GEO barcodes"
    print(f"{len(members)} clustered cells, all in the GEO barcodes")
    print(f"wrote {len(LIBRARIES)} libraries: {n_cells} cells x {next(iter(heads.values()))[1]} genes, "
          f"{n_entries} entries -> {OUT}")


if __name__ == "__main__":
    main()
