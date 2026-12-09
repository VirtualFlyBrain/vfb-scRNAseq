#!/usr/bin/env python
"""Ariss 2018: one count matrix from the eleven GEO DGE matrices.

GEO (GSE115476) has a dense Drop-seq DGE matrix (gene symbol x cell barcode, raw UMI
counts; Drop-seq_tools DigitalExpression, Ensembl 90 genes) per wild-type replicate
(GSM*_DMS<n>.expr.txt.gz); each author population spans all eleven, so the expression
build reads one sparse matrix with the replicates side by side, over the union of their
genes. Only the cells in the authors' population table (.cache/ariss_2018/memberships.tsv.gz,
from build_clusters.py) are kept, named DMS<n>_<barcode> as there. One of the 11,416 cells
(in DMS2) is not in the GEO matrices; it is reported, not loaded.

Reads .cache/ariss_2018/geo/GSM*_DMS<n>.expr.txt.gz; writes
.cache/ariss_2018/combined/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}
(features: FBgn<TAB>symbol). The DGEs carry gene symbols only: each is given the FBgn
Ensembl release 90 (the authors' annotation) gives it (gene_name -> gene_id in
.cache/ariss_2018/Drosophila_melanogaster.BDGP6.90.gtf.gz; every gene symbol is unique
there). The authors' five transgene features (GFP, LacZ, miniWhite, FLP, Gal4) keep
their name and are dropped by the gene id map.

Usage:
    uv run python projects/ariss_2018/combine_matrices.py
"""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
CACHE = REPO_ROOT / ".cache" / "ariss_2018"
OUT = CACHE / "combined"
EXPECTED_MISSING = 1   # author cells absent from GEO's DGE matrices (checked 2026-12-09)
GTF = CACHE / "Drosophila_melanogaster.BDGP6.90.gtf.gz"


def ensembl_ids() -> dict[str, str]:
    """gene_name -> gene_id (FBgn) from the Ensembl 90 GTF; raises on a repeated name."""
    ids: dict[str, str] = {}
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if line.startswith("#") or f[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            name = re.search(r'gene_name "([^"]+)"', f[8])
            name = name.group(1) if name else gid
            if ids.setdefault(name, gid) != gid:
                raise SystemExit(f"{name}: several genes in {GTF.name}")
    return ids


def main() -> None:
    with gzip.open(CACHE / "memberships.tsv.gz", "rt") as fh:
        wanted = {r["barcode"] for r in csv.DictReader(fh, delimiter="\t")}
    genes: dict[str, int] = {}
    cells: list[str] = []
    entries: list[tuple[int, int, str]] = []
    for path in sorted(CACHE.glob("geo/GSM*_DMS*.expr.txt.gz"),
                       key=lambda p: int(re.search(r"_DMS(\d+)\.", p.name).group(1))):
        prefix = re.search(r"_(DMS\d+)\.", path.name).group(1) + "_"
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")[1:]
            keep = [(i, len(cells) + k) for k, i in
                    enumerate(i for i, b in enumerate(header) if prefix + b in wanted)]
            cells += [prefix + header[i] for i, _ in keep]
            for line in fh:
                row = line.rstrip("\n").split("\t")
                g = genes.setdefault(row[0], len(genes))
                vals = row[1:]
                entries += [(g, c, vals[i]) for i, c in keep if vals[i] != "0"]
    missing = wanted - set(cells)
    if len(missing) != EXPECTED_MISSING:
        raise SystemExit(f"{len(missing)} author cells not in the DGE matrices (expected "
                         f"{EXPECTED_MISSING}), e.g. {sorted(missing)[:3]}")
    ids = ensembl_ids()
    OUT.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT / "features.tsv.gz", "wt") as fh:
        fh.writelines(f"{ids.get(g, g)}\t{g}\n" for g in genes)
    with gzip.open(OUT / "barcodes.tsv.gz", "wt") as fh:
        fh.writelines(f"{c}\n" for c in cells)
    with gzip.open(OUT / "matrix.mtx.gz", "wt", compresslevel=6) as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{len(genes)} {len(cells)} {len(entries)}\n")
        fh.writelines(f"{g + 1} {c + 1} {v}\n" for g, c, v in entries)
    print(f"wrote {len(cells)} cells x {len(genes)} genes, {len(entries)} entries -> {OUT}; "
          f"not in GEO: {sorted(missing)}")


if __name__ == "__main__":
    main()
