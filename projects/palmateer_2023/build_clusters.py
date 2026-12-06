#!/usr/bin/env python
"""Palmateer 2023: cell_type_annotations.json from the authors' three analyses.

The authors' Seurat objects (exported by export_seurat.R to .cache/palmateer/<set>/)
give each cell its cluster in the full (male + female), male and female analyses
(`RNA_snn_res.1.2`, `RNA_snn_res.3`, `RNA_snn_res.0.7`: 113, 76 and 87 clusters) and
the authors' cluster name (`FullAnnotation`: the name where they identified the
cluster from its marker genes, e.g. ab_KCs_1, Octopamine_2, VNC_3, else the number).
One entry per cluster per analysis.

  label              <set>_<cluster number>
  type               the authors' type (author_type: the name without its numbering), or
                     the cluster number for an unnamed cluster
  author_name        the authors' cluster name as given (FullAnnotation)
  clustering         full / male / female
  source_cluster_id  the cluster number
  class              "fru P1 neuron": every cell is a FACS-sorted fru P1-expressing neuron
                     (curator 2026-12-06: numbered clusters typed from the sorted
                     population, unidentified.class_anchors)
  unannotated        True where the authors left the cluster numbered
  author_confidence  'less confident' where the authors' Mushroombody_KCs call carries
                     their '*' (a potential KC cluster: "indicated by *; Source data 3")
  cells_by_library   cells per GEO library (the objects' `replicate`: MR1, MR2, FR1, FR2)

Also writes .cache/palmateer/memberships.tsv.gz (cell<TAB>cluster, cells named as in the
full data set's counts, export_seurat.R): each cell is in one cluster of the full analysis
and one of its sex's analysis.

Usage (after Rscript projects/palmateer_2023/export_seurat.R):
    uv run python projects/palmateer_2023/build_clusters.py
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import yaml

PROJ = Path(__file__).resolve().parent
REPO_ROOT = PROJ.parents[1]
CACHE = REPO_ROOT / ".cache" / "palmateer"
# analysis -> (cluster column, prefix of its cell names in the full data set's counts)
SETS = {"full": ("RNA_snn_res.1.2", ""), "male": ("RNA_snn_res.3", "MaleMerge_"),
        "female": ("RNA_snn_res.0.7", "FemaleMerge_")}
LIBRARIES = {"MR1": "48hrAPF_Male_rep 1", "MR2": "48hrAPF_Male_rep 2",
             "FR1": "48hrAPF_Female_rep 1", "FR2": "48hrAPF_Female_rep 2"}
CLASS = "fru P1 neuron"


def author_type(name: str) -> str:
    """The authors' type for a cluster name, for mapping once per type: the name without
    its per-type numbering ("Octopamine_3" -> "Octopamine", "ab_KCs_1" -> "ab_KCs"), per
    part of a joint name ("Octopamine_6, ab_KCs_7" -> "Octopamine, ab_KCs"); "IIp7" (male
    analysis) is the authors' Ilp7 (their other Ilp7 clusters)."""
    parts = [re.sub(r"_\d+\*?$", "", p.strip()) for p in name.split(",")]
    return ", ".join("Ilp7" if p == "IIp7" else p for p in parts)


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    names = {c["id"]: c["name"] for c in cfg["sample_build"]["clusterings"]}
    anns, members = [], []
    for set_id, (col, prefix) in SETS.items():
        with gzip.open(CACHE / set_id / "metadata.tsv.gz", "rt") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        by_cluster: dict[str, list[dict]] = defaultdict(list)
        for r in rows:
            by_cluster[r[col]].append(r)
        for cluster in sorted(by_cluster, key=int):
            cells = by_cluster[cluster]
            name_set = {r["FullAnnotation"].strip() for r in cells}
            assert len(name_set) == 1, (set_id, cluster, name_set)
            name = name_set.pop()
            label = f"{set_id}_{cluster}"
            entry = {
                "label": label,
                "type": author_type(name),
                "author_name": name,
                "clustering": set_id,
                "clustering_name": names[set_id],
                "source_cluster_id": cluster,
                "class": CLASS,
                "cell_number": len(cells),
                "cells_by_library": {LIBRARIES[k]: n for k, n in sorted(Counter(r["replicate"] for r in cells).items())},
            }
            if name.isdigit():
                # numbered: the authors gave no name. In the full analysis some numbered
                # clusters carry another number in FullAnnotation (e.g. clusters 90 and 91
                # are "87"); the cluster column is the paper's numbering (cluster 57: 91
                # male and 46 female cells, 68 male-only, 107 female-only, as in the paper),
                # so these are unnamed too, typed by their own number
                entry["type"] = cluster
                entry["unannotated"] = True
            kc = Counter(r["Mushroombody_KCs"] for r in cells).most_common(1)[0][0]
            if kc.endswith("*"):
                entry["author_confidence"] = "less confident"
            anns.append(entry)
            members += [(prefix + r["barcode"], label) for r in cells]
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        for c, label in members:
            fh.write(f"{c}\t{label}\n")
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' Seurat objects on GEO (FullDataSet_Merge, MaleDataSet_MaleMerge, "
                            "FemaleDataSet_FemaleMerge): per-cell clusters and FullAnnotation names",
            "label_level": "author cluster (one per cluster per analysis)",
            "validate_against": "paper (Source data 3: marker-based cluster annotations)",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    n_named = sum(not a.get("unannotated") for a in anns)
    print(f"wrote {len(anns)} clusters ({n_named} named), {len(members)} memberships")


if __name__ == "__main__":
    main()
