#!/usr/bin/env python
"""Yeung et al. 2022: cell_type_annotations.json from the authors' Seurat objects.

Each GEO sample was analysed on its own; the authors' object for it (Zenodo
10.5281/zenodo.23356581, exported by export_seurat.R to .cache/yeung_2022/<sample>/) gives
each cell a Seurat cluster (`seurat_clusters`) and a cell type (the active identity: R1-6,
R7, R8, Cone, 1_Pigment, 2,3_Pigments). The authors' code (github
kygithubtokenaccount/Adult-Eye-scRNA-seq-R-codes, 2_Seurat_code.R, objects `*_rhc` / `*_rh`)
also assigns the R7 and R8 clusters to rhodopsin subtypes. Its cluster numbers are those of
the deposited objects for the three male samples, so those R7/R8 cells take the subtype:

  1- and 3-day males: Rh3 / Rh4 R7, Rh5 / Rh6 R8, DRA (dorsal rim area R7) and
                      Dorsal_3rd_R7 ("rh_complete" objects)
  7-day male:         Rh3 / Rh4 R7, Rh5 / Rh6 R8 ("rh" object: DRA R7s are in Rh3 and
                      dorsal-third R7s in Rh4; their split needs a resolution-2
                      reclustering that is not in the deposited object)
  1-day female:       the deposited cell types (the code's cluster numbers do not match)

Every code cluster is checked against the deposited cell type (an Rh3 cluster must be all
R7, etc.) and every cell must be assigned. One entry per cluster:

  label              <clustering>_<the authors' name> (e.g. male_1d_Rh3)
  source_cluster_id  the authors' name (e.g. Rh3, 2,3_Pigments)
  type               what it is, from the paper (e.g. "R7 photoreceptor expressing Rh3")
  cells_by_sample    cells per Sample

Also writes .cache/yeung_2022/memberships.tsv.gz (cell <clustering>_<barcode> -> cluster
label) for the expression build.

Usage:
    uv run python projects/yeung_2022/build_clusters.py
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import yaml

PROJ = Path(__file__).resolve().parent
CACHE = PROJ.parents[1] / ".cache" / "yeung_2022"

# Deposited cell types (active identity), named as in the paper (Fig. 1).
TYPES = {
    "R1-6": "R1-R6 photoreceptor",
    "R7": "R7 photoreceptor",
    "R8": "R8 photoreceptor",
    "Cone": "cone cell",
    "1_Pigment": "primary pigment cell",
    "2,3_Pigments": "secondary and tertiary pigment cell",
}
# Subtypes from the authors' code, with the deposited type they must fall in.
SUBTYPES = {
    "Rh3": ("R7", "R7 photoreceptor expressing Rh3"),
    "Rh4": ("R7", "R7 photoreceptor expressing Rh4"),
    "Rh5": ("R8", "R8 photoreceptor expressing Rh5"),
    "Rh6": ("R8", "R8 photoreceptor expressing Rh6"),
    # The code types the DRA cluster as R7 (as does the deposited identity); the paper reads
    # it as DRA R7s and R8s (Rh3 and hth).
    "DRA": ("R7", "dorsal rim area R7 and R8 photoreceptor"),
    "Dorsal_3rd_R7": ("R7", "dorsal third R7 photoreceptor (expressing Rh3 and Rh4)"),
}
# 2_Seurat_code.R: seurat_clusters -> subtype (R7 / R8 clusters only; other clusters keep
# the deposited type).
CODE = {
    "male_1d": {"Dorsal_3rd_R7": [16], "DRA": [20], "Rh3": [8, 12], "Rh4": [10, 15],
                "Rh5": [18], "Rh6": [6]},
    "male_3d": {"Dorsal_3rd_R7": [50, 51], "DRA": [52], "Rh3": [20, 32, 45, 14, 22, 49],
                "Rh4": [23, 42, 40, 9, 46], "Rh5": [43], "Rh6": [27, 38, 35, 25, 29]},
    "male_7d": {"Rh3": [8, 10, 15], "Rh4": [11, 12], "Rh5": [13], "Rh6": [3]},
    "female_1d": {},
}
# 7-day male: the "rh" level groups DRA cells with Rh3 and dorsal-third R7s with Rh4.
TYPE_7D = {"Rh3": "R7 photoreceptor expressing Rh3 (including dorsal rim area cells)",
           "Rh4": "R7 photoreceptor expressing Rh4 (including dorsal third R7s)"}
SAMPLE_OF = {"male_1d": "Male_1-Day", "male_3d": "Male_3-Day", "male_7d": "Male_7-Day",
             "female_1d": "Female_1-Day"}


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    clusterings = {c["id"]: c for c in cfg["sample_build"]["clusterings"]}
    anns, members = [], []
    for cid, code in CODE.items():
        sub_of = {str(k): sub for sub, ks in code.items() for k in ks}
        with gzip.open(CACHE / cid / "metadata.tsv.gz", "rt") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        counts: Counter[str] = Counter()
        for r in rows:
            sub = sub_of.get(r["seurat_clusters"])
            if sub and SUBTYPES[sub][0] != r["ident"]:
                raise SystemExit(f"{cid}: cluster {r['seurat_clusters']} ({sub}) has a {r['ident']} cell")
            if not sub and r["ident"] in {"R7", "R8"} and code:
                raise SystemExit(f"{cid}: {r['ident']} cell in cluster {r['seurat_clusters']}, not in the code")
            label = sub or r["ident"]
            counts[label] += 1
            members.append((f"{cid}_{r['barcode']}", f"{cid}_{label}"))
        order = list(TYPES) + list(SUBTYPES)
        for label in sorted(counts, key=lambda l: (order.index(l) if l in order else 99,
                                                   order.index(SUBTYPES[l][0]) if l in SUBTYPES else 0)):
            c = clusterings[cid]
            anns.append({"label": f"{cid}_{label}", "type": (TYPE_7D.get(label) if cid == "male_7d" else None)
                         or (SUBTYPES[label][1] if label in SUBTYPES else TYPES[label]),
                         "clustering": cid, "clustering_name": c["name"], "source_cluster_id": label,
                         "cell_number": counts[label], "cells_by_sample": {SAMPLE_OF[cid]: counts[label]}})
        print(f"{cid}: {len(rows)} cells, {len(counts)} clusters: {dict(counts)}")
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        fh.writelines(f"{b}\t{c}\n" for b, c in members)
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' Seurat objects (Zenodo 10.5281/zenodo.23356581): the "
                            "active identity (cell type), with R7 / R8 split by rhodopsin from the "
                            "authors' code (2_Seurat_code.R) for the male samples",
            "label_level": "author cell type / rhodopsin subtype",
            "validate_against": "paper, Fig. 1-3 and Tables 2-3",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(anns)} clusters, {len(members)} cells")


if __name__ == "__main__":
    main()
