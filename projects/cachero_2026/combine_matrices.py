#!/usr/bin/env python
"""Cachero 2026: one count matrix of the authors' cells from the 23 GEO libraries with cells.

GEO GSE304221 has one CellRanger matrix per 10x library (GSM<n>_<lib>_{matrix.mtx,
genes.tsv,barcodes.tsv}.gz), unfiltered (every barcode). Each author cell type spans the
libraries, so their cells go side by side in one matrix. Only cells in the authors'
analysis (in .cache/cachero_2026/memberships.tsv.gz, from build_clusters.py) are kept;
every gene of a kept cell is kept, so CPM still uses the cell's full library size. Cells
are named <lib>_<barcode> (e.g. SITTA2_CAAGCTAAGGTCTACT-1), as in the memberships.
GSM9145415 (SITTD8) has no cells in the authors' analysis and is not read. The libraries
share one feature list (checked).

Reads .cache/cachero_2026/geo/GSM*_<lib>_{barcodes,genes}.tsv.gz + _matrix.mtx.gz; writes
.cache/cachero_2026/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}.

Usage:
    uv run python projects/cachero_2026/combine_matrices.py
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(__file__).resolve().parents[2] / ".cache" / "cachero_2026"
GEO = CACHE / "geo"
OUT = CACHE / "combined"


def header(path: Path) -> tuple[str, int, int, int, int]:
    """(banner, genes, cells, entries, header lines) of a Matrix Market file."""
    with gzip.open(path, "rt") as fh:
        banner = fh.readline()
        skip, line = 1, fh.readline()
        while line.startswith("%"):
            skip, line = skip + 1, fh.readline()
        return (banner, *map(int, line.split()), skip + 1)


def main() -> None:
    with gzip.open(CACHE / "memberships.tsv.gz", "rt") as fh:
        cells = {r["barcode"] for r in csv.DictReader(fh, delimiter="\t")}
    libs = sorted({c.split("_", 1)[0] for c in cells})
    files = {p.name.split("_")[1]: p.name.rsplit("_", 1)[0] for p in GEO.glob("GSM*_matrix.mtx.gz")}
    missing = [lib for lib in libs if lib not in files]
    assert not missing, f"no matrix for {missing}"
    feats = {gzip.decompress((GEO / f"{files[lib]}_genes.tsv.gz").read_bytes()) for lib in libs}
    assert len(feats) == 1, "libraries differ in their features"
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "features.tsv.gz").write_bytes(gzip.compress(feats.pop()))

    # pass 1: the kept columns of each library, and its kept entries (counted per chunk)
    plan, n_genes = [], None
    for lib in libs:
        stem = GEO / files[lib]
        with gzip.open(f"{stem}_barcodes.tsv.gz", "rt") as fh:
            bcs = [ln.strip() for ln in fh]
        banner, g, c, e, skip = header(Path(f"{stem}_matrix.mtx.gz"))
        assert c == len(bcs), f"{lib}: {c} columns, {len(bcs)} barcodes"
        n_genes = n_genes or g
        assert g == n_genes
        keep = np.array([f"{lib}_{b}" in cells for b in bcs])
        newcol = np.cumsum(keep) * keep          # 1-based within the library, 0 = dropped
        plan.append((lib, stem, banner, skip, bcs, keep, newcol))
        print(f"{lib}: {keep.sum()} of {len(bcs)} barcodes kept")
    n_cells = sum(int(p[5].sum()) for p in plan)
    assert n_cells == len(cells), f"{len(cells) - n_cells} member cells not in any matrix"

    # pass 2: write the kept entries to a body file, then the header (whose entry count
    # is only known now) followed by the body
    body = OUT / "matrix.body.gz"
    n_entries, offset = 0, 0
    with gzip.open(body, "wt", compresslevel=1) as mo, gzip.open(OUT / "barcodes.tsv.gz", "wt") as bo:
        for lib, stem, banner, skip, bcs, keep, newcol in plan:
            bo.writelines(f"{lib}_{b}\n" for b, k in zip(bcs, keep) if k)
            for chunk in pd.read_csv(f"{stem}_matrix.mtx.gz", sep=" ", header=None, names=["g", "c", "v"],
                                     skiprows=skip, chunksize=20_000_000, dtype={"g": np.int32, "c": np.int64, "v": np.int64}):
                nc = newcol[chunk.c.values - 1]
                sel = nc > 0
                part = pd.DataFrame({"g": chunk.g.values[sel], "c": nc[sel] + offset, "v": chunk.v.values[sel]})
                part.to_csv(mo, sep=" ", header=False, index=False)
                n_entries += int(sel.sum())
            offset += int(keep.sum())
            print(f"  {lib}: written, {n_entries} entries so far")
    with gzip.open(OUT / "matrix.mtx.gz", "wb", compresslevel=1) as out:
        out.write(plan[0][2].encode())
        out.write(f"{n_genes} {n_cells} {n_entries}\n".encode())
        with gzip.open(body, "rb") as fh:
            while block := fh.read(1 << 24):
                out.write(block)
    body.unlink()
    print(f"wrote {len(plan)} libraries: {n_cells} cells, {n_entries} entries -> {OUT}")


if __name__ == "__main__":
    main()
