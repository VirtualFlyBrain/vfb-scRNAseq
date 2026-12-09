#!/usr/bin/env python
"""Ariss et al. 2018: cell_type_annotations.json from the authors' per-cell population table.

ArrayExpress E-MTAB-7195's Cells_and_population.txt (.cache/ariss_2018/) gives each of the
11,416 wild-type cells (`DMS<n>_<barcode>`, DMS<n> = GEO "WT replicate <n>") one of the
paper's 15 cell populations (Seurat clusters, typed from markers: paper Fig. 1, Supplementary
Table 1), or "other" (cells in no population, grey in Fig. 1c). One entry per population:

  label              the authors' abbreviation (e.g. MF, EPR)
  type               the paper's name for it (e.g. "morphogenetic furrow")
  unannotated        held: "other" (unassigned)
  cells_by_sample    cells per Sample (replicate)

Also writes .cache/ariss_2018/memberships.tsv.gz (cell<TAB>cluster) for the expression build.

Usage:
    uv run python projects/ariss_2018/build_clusters.py
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import yaml

PROJ = Path(__file__).resolve().parent
CACHE = PROJ.parents[1] / ".cache" / "ariss_2018"
TABLE = CACHE / "Cells_and_population.txt"
# The paper's names for its populations (Results, Fig. 1).
NAMES = {
    "ANT": "antenna",
    "DPE": "dorsal peripodial epithelium",
    "VPE": "ventral peripodial epithelium",
    "EAB": "eye-antennal border",
    "EPR": "early photoreceptor",
    "LPR": "late photoreceptor",
    "HEMO": "hemocyte",
    "INT": "interommatidial cell",
    "MF": "morphogenetic furrow",
    "OCx": "ocellar complex",
    "PG": "perineurial glia",
    "PPN": "pre-proneural",
    "SMW": "second mitotic wave",
    "UND": "undifferentiated",
    "WG+SPG": "wrapping glia and subperineurial glia",
    "other": "unassigned",
}
HELD = {"other"}


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    (clustering,) = cfg["sample_build"]["clusterings"]
    with open(TABLE) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by: dict[str, list[str]] = {}
    for r in rows:
        by.setdefault(r["Population"], []).append(r["Sample_Cell"])
    if set(by) != set(NAMES):
        raise SystemExit(f"populations differ from NAMES: {sorted(set(by) ^ set(NAMES))}")
    anns = []
    for pop in sorted(by, key=lambda p: (p in HELD, p)):
        cells = by[pop]
        rec = {"label": pop, "type": NAMES[pop], "clustering": clustering["id"],
               "clustering_name": clustering["name"], "source_cluster_id": pop, "cell_number": len(cells),
               "cells_by_sample": dict(sorted(
                   Counter(f"WT_replicate_{c.split('_', 1)[0][3:]}" for c in cells).items(),
                   key=lambda kv: int(kv[0].rsplit("_", 1)[1])))}
        if pop in HELD:
            rec["unannotated"] = True
        anns.append(rec)
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        fh.writelines(f"{r['Sample_Cell']}\t{r['Population']}\n" for r in rows)
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' per-cell populations (ArrayExpress E-MTAB-7195 "
                            "Cells_and_population.txt), named as in the paper",
            "label_level": "author cluster",
            "validate_against": "paper, Fig. 1 and Supplementary Table 1",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(anns)} clusters, {len(rows)} cells; held: {[a['label'] for a in anns if a.get('unannotated')]}")


if __name__ == "__main__":
    main()
