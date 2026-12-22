#!/usr/bin/env python
"""Dopp 2024: one count matrix of the clustered undisturbed sleep / wake cells.

GEO (GSE221239) has a CellRanger v3.1 matrix (.mtx, raw UMI counts) per 10x run, each
library pooling several DGRP lines (demultiplexed by the authors with demuxlet). The
authors' SCope loom holds the same counts for 9,995 genes only, so the GEO matrices are
used. Only cells in build_clusters.py's memberships (undisturbed sleep / wake cells of
an annotated cluster) are written, cells named as there: run<n>_DGRP-<line>_<barcode>
(the 10x barcode without its "-1" suffix).

Features: runs 1-4 and 5-7 list the same 16,764 genes, runs 5-7 adding four hashtag
oligo features (HTO_A0251-4, Antibody Capture), which are dropped. Genes are keyed by
symbol (37 mitochondrial rows give an FBgn as id, all give a symbol), so the combined
features file gives the symbol in both columns (`expression.features_keyed_by: symbol`).

Check: each written cell's counts over the loom's genes equal the loom's nUMI for that
cell (the loom matrix is the GEO counts subset to its genes).

Reads .cache/dopp_2024/geo/GSM*_matrix.mtx.gz (+ features, barcodes),
.cache/dopp_2024/memberships.tsv.gz and .cache/dopp_2024/scope/Fly_Sleep.loom; writes
.cache/dopp_2024/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}.

Usage:
    uv run python projects/dopp_2024/combine_matrices.py
"""

from __future__ import annotations

import gzip
import tempfile
from collections import defaultdict
from pathlib import Path

import h5py

REPO_ROOT = Path(__file__).resolve().parents[2]
CACHE = REPO_ROOT / ".cache" / "dopp_2024"
GEO = CACHE / "geo"
OUT = CACHE / "combined"
RUNS = {n: f"GSM685671{n - 1}_DGRP_Mix_Sleep_Wakefulness_Run{n}" for n in range(1, 8)}


def _rows(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt") as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh]


def main() -> None:
    # memberships: run -> {barcode: cell name}
    cells: dict[int, dict[str, str]] = defaultdict(dict)
    with gzip.open(CACHE / "memberships.tsv.gz", "rt") as fh:
        next(fh)
        for ln in fh:
            name = ln.split("\t")[0]
            run, _line, bc = name.split("_", 2)
            cells[int(run[3:])][bc] = name
    names = sorted({n for d in cells.values() for n in d.values()})

    # genes: the runs 1-4 list; runs 5-7 add the HTO features only
    genes = [r for r in _rows(GEO / f"{RUNS[1]}_features.tsv.gz") if r[2] == "Gene Expression"]
    symbols = [r[1] for r in genes]
    assert len(set(symbols)) == len(symbols), "gene symbols repeat"
    sym_index = {s: i for i, s in enumerate(symbols)}

    # loom: nUMI per cell, and its genes
    loom = h5py.File(CACHE / "scope" / "Fly_Sleep.loom", "r")
    loom_genes = {g.decode() for g in loom["row_attrs/Gene"][:]}
    assert loom_genes <= set(symbols), "loom genes missing from GEO"
    loom_umi = {}
    for cid, umi in zip(loom["col_attrs/CellID"][:], loom["col_attrs/nUMI"][:]):
        bc, run = cid.decode().split("__DGRP_Mix_Sleep_Deprivation_")
        loom_umi[(int(run), bc)] = int(umi)

    col = {n: i + 1 for i, n in enumerate(names)}
    sums: dict[str, int] = defaultdict(int)
    n_entries = 0
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryFile("w+") as body:
        for run, stem in RUNS.items():
            feats = _rows(GEO / f"{stem}_features.tsv.gz")
            # GEO row (1-based) -> combined row (1-based), genes only
            row_map = {i + 1: sym_index[r[1]] + 1 for i, r in enumerate(feats) if r[2] == "Gene Expression"}
            assert len(row_map) == len(symbols)
            in_loom = {i + 1 for i, r in enumerate(feats) if r[1] in loom_genes}
            bcs = [r[0].removesuffix("-1") for r in _rows(GEO / f"{stem}_barcodes.tsv.gz")]
            keep = {j + 1: cells[run][b] for j, b in enumerate(bcs) if b in cells[run]}
            assert len(keep) == len(cells[run]), f"run {run}: clustered cells missing from GEO"
            with gzip.open(GEO / f"{stem}_matrix.mtx.gz", "rt") as fh:
                for ln in fh:
                    if not ln.startswith("%"):
                        break                                    # size line
                for ln in fh:
                    i, j, v = ln.split()
                    name = keep.get(int(j))
                    if name is None:
                        continue
                    i = int(i)
                    if i in in_loom:
                        sums[name] += int(v)
                    if i in row_map:
                        body.write(f"{row_map[i]} {col[name]} {v}\n")
                        n_entries += 1
            print(f"run {run}: {len(keep)} cells")
        bad = [n for n in names
               if sums[n] != loom_umi[(int(n.split("_")[0][3:]), n.split("_", 2)[2])]]
        assert not bad, f"{len(bad)} cells differ from the loom's nUMI, e.g. {bad[:3]}"
        print(f"{len(names)} cells: counts over the loom's {len(loom_genes)} genes equal its nUMI")
        body.seek(0)
        with gzip.open(OUT / "matrix.mtx.gz", "wt", compresslevel=6) as mo:
            mo.write("%%MatrixMarket matrix coordinate integer general\n")
            mo.write(f"{len(symbols)} {len(names)} {n_entries}\n")
            for ln in body:
                mo.write(ln)
    with gzip.open(OUT / "features.tsv.gz", "wt") as fo:
        for s in symbols:
            fo.write(f"{s}\t{s}\tGene Expression\n")
    with gzip.open(OUT / "barcodes.tsv.gz", "wt") as bo:
        for n in names:
            bo.write(n + "\n")
    print(f"wrote {len(names)} cells x {len(symbols)} genes, {n_entries} entries -> {OUT}")


if __name__ == "__main__":
    main()
