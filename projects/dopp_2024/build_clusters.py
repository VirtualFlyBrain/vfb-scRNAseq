#!/usr/bin/env python
"""Dopp et al. 2024: cell_type_annotations.json from the authors' SCope loom.

The loom (.cache/dopp_2024/scope/Fly_Sleep.loom; 106,762 cells) has nine Louvain
clusterings (`col_attrs/Clusterings`, fields 0-8, unnamed). Supplementary Table 2 types 25
populations, each one cluster at resolution 2, 3, 4 or 8; those are loom clusterings 5, 6,
7 and 8 (with that mapping the 25 clusters hold 22,993 cells, the paper's 22,988 annotated
cells plus 5 in two types; the next-best mapping is 248 cells off). The table's ring_A /
ring_B / ring_C are descriptions of parts of ring_1 / ring_2, not clusters, so not loaded.
Cells in no typed cluster (78.5%) the authors left unannotated: they are not an author
cluster, so they get no entry.

Only the undisturbed sleep (S) and wake (W) cells are counted (curator 2026-12-22): the
loom's per-cell `Condition`. One entry per author type:

  label              the authors' annotation (e.g. ALG_0, EG_1, PAM)
  source_cluster_id  "<annotation> (resolution <r>, cluster <c>)"
  type               the table's full name (the annotation where it has none; a numbered
                     subtype takes its type's name)
  author_class       glia, Kenyon cell or neuron (Fig. 2b)
  cells_by_sample    S/W cells per Sample (DGRP line x run)

Also writes .cache/dopp_2024/memberships.tsv.gz (cell <sample>_<barcode>, e.g.
run1_DGRP-441_AAACCCAAGGAGGCAG -> label) for the expression build.

Usage:
    uv run python projects/dopp_2024/build_clusters.py
"""

from __future__ import annotations

import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
PROJ = REPO_ROOT / "projects" / "dopp_2024"
CACHE = REPO_ROOT / ".cache" / "dopp_2024"
LOOM = CACHE / "scope" / "Fly_Sleep.loom"
RESOLUTION_FIELD = {2: "5", 3: "6", 4: "7", 8: "8"}

# Supplementary Table 2: annotation, full name, resolution, cluster (author_class added)
TABLE_S2 = [
    ("CXG", "cortex glia", 2, 76, "glia"),
    ("ALG", "astrocyte-like glia", 8, 19, "glia"),
    ("ALG_0", "astrocyte-like glia", 8, 133, "glia"),
    ("PG", "perineurial glia", 4, 81, "glia"),
    ("EG_1", "ensheathing glia", 4, 28, "glia"),
    ("EG_2", "ensheathing glia", 8, 64, "glia"),
    ("EG_0", "ensheathing glia", 2, 18, "glia"),
    ("ab", "alpha/beta Kenyon Cells", 2, 4, "Kenyon cell"),
    ("abp", "alpha'/beta' Kenyon Cells", 2, 19, "Kenyon cell"),
    ("y", "gamma Kenyon Cells", 3, 0, "Kenyon cell"),
    ("nonPAM", "nonPAM dopaminergic neurons", 8, 136, "neuron"),
    ("PAM", "PAM dopaminergic neurons", 8, 37, "neuron"),
    ("clock", "clock neurons", 8, 84, "neuron"),
    ("Tyr", "tyraminergic neurons", 3, 105, "neuron"),
    ("Oct", "octopaminergic neurons", 3, 103, "neuron"),
    ("5-HT", "serotonergic neurons", 8, 151, "neuron"),
    ("ring_2", "ellipsoid body ring neurons", 8, 95, "neuron"),
    ("ring_1", "ellipsoid body ring neurons", 8, 100, "neuron"),
    ("adPN", "anterodorsal projection neurons", 3, 31, "neuron"),
    ("PB", "protocerebral bridge", 2, 43, "neuron"),
    ("T4/T5", "T4/T5", 2, 38, "neuron"),
    ("Tm1/TmY8", "Tm1/TmY8", 3, 101, "neuron"),
    ("Mi1", "Mi1", 3, 91, "neuron"),
    ("T1", "T1", 8, 135, "neuron"),
    ("dFB", "dorsal fan-shaped body", 8, 198, "neuron"),
]


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    sb = cfg["sample_build"]
    clustering = sb["clusterings"][0]
    controls = {(r["run"], r["line"], r["condition"]): f"run{r['run']}_{r['line']}" for r in sb["lines"]}
    with h5py.File(LOOM, "r") as f:
        ca = f["col_attrs"]
        dec = lambda k: [x.decode() if isinstance(x, bytes) else str(x) for x in ca[k][:]]
        ids, runs, lines, conds = dec("CellID"), dec("Run"), dec("Genotype"), dec("Condition")
        cl = ca["Clusterings"][:]
    sample_of = [controls.get((int(r), "DGRP-" + g.removeprefix("line_"), c))
                 for r, g, c in zip(runs, lines, conds)]
    counts: dict[str, Counter[str]] = defaultdict(Counter)
    members = []
    anns = []
    for ann, name, res, clu, cls in TABLE_S2:
        idx = (cl[RESOLUTION_FIELD[res]] == clu).nonzero()[0]
        if not len(idx):
            raise SystemExit(f"{ann}: no cells in resolution {res} cluster {clu}")
        for i in idx:
            s = sample_of[i]
            if s is None:
                continue
            counts[ann][s] += 1
            members.append((f"{s}_{ids[i].split('__')[0]}", ann))
        if not counts[ann]:
            raise SystemExit(f"{ann}: no S/W cells")
        anns.append({"label": ann, "type": name, "author_class": cls,
                     "clustering": clustering["id"], "clustering_name": clustering["name"],
                     "source_cluster_id": f"{ann} (resolution {res}, cluster {clu})",
                     "cell_number": sum(counts[ann].values()),
                     "cells_by_sample": dict(sorted(counts[ann].items()))})
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        fh.writelines(f"{b}\t{c}\n" for b, c in members)
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' SCope loom (Fly_Brain_Sleep/Fly_Sleep.loom): Louvain "
                            "clusters typed in Supplementary Table 2, undisturbed sleep and wake "
                            "cells only",
            "label_level": "author cell type (one cluster at one of four resolutions)",
            "validate_against": "paper, Fig. 2b, Supplementary Table 2 and Methods",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(anns)} clusters, {len(members)} memberships "
          f"({len({b for b, _ in members})} S/W cells)")


if __name__ == "__main__":
    main()
