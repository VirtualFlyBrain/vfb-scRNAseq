#!/usr/bin/env python
"""Park et al. 2022: cell_type_annotations.json from the authors' Seurat object.

The object (GEO GSE207799 supplementary Thirst2_SCT_trimPlus.Robj) integrates the eight
libraries (4 conditions x 2 replicates). Its per-cell metadata (exported to
.cache/park_2022/metadata.tsv.gz: cell name, `orig.ident`, `stim`, `celltype` = one of 7
classes, `celltype_ann` = one of 184 types) gives each cell its type. Only the sated cells
(`stim` sat00; GSMs Flybrain_sated_1 / _2 = sat00_rep1 / _rep2) are counted (curator
2026-12-09). One entry per author type:

  label              the authors' `celltype_ann` (e.g. 31_ACh, 13_LF-EB), unique already
  source_cluster_id  the same
  type               what it is, from the paper's annotation markers (STAR Methods): the
                     numbered subclusters of a transmitter class take the class's type
                     (e.g. "cholinergic neuron"), so one mapping serves them all
  author_class       the authors' `celltype` class (ACh, GABA, Glut, KCs, Monoamines,
                     Glia, Other)
  cells_by_sample    sated cells per Sample

Also writes .cache/park_2022/memberships.tsv.gz (cell <sample>_<barcode>, e.g.
sated_1_AAACCCAAGGTGCTTT-1 -> label) for the expression build.

Usage:
    uv run python projects/park_2022/build_clusters.py
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
PROJ = REPO_ROOT / "projects" / "park_2022"
CACHE = REPO_ROOT / ".cache" / "park_2022"
SAMPLE_OF = {"sat00_rep1": "sated_1", "sat00_rep2": "sated_2"}

# The part of `celltype_ann` after "<n>_" -> type. Paper (STAR Methods, Annotation):
# olfactory PNs acj6/ct/Lim1; EB large-field ring neurons cv-c/Dh31/Octbeta2R/5-HT7,
# small-field the same without 5-HT7; ventral and dorsal FB sNPF, not Octbeta2R; medial FB
# not sNPF; KCs by lobe; DA ple/DAT, 5HT SerT/Trh, OA Tdc2/Tbh, TA Tdc2 not Tbh; glia by
# marker; IPCs, insulin-producing cells. "Other" is the class of cells in none of the six
# others.
TYPES = {
    "ACh": "cholinergic neuron",
    "OlfactoryPNs": "olfactory projection neuron",
    "GABA": "GABAergic neuron",
    "LF-EB": "ellipsoid body large-field ring neuron",
    "SF-EB": "ellipsoid body small-field ring neuron",
    "dFB/vFB": "dorsal and ventral fan-shaped body neuron",
    "mFB": "medial fan-shaped body neuron",
    "Glut": "glutamatergic neuron",
    "yKCs": "gamma Kenyon cell",
    "primeKCs": "alpha'/beta' Kenyon cell",
    "abKCs": "alpha/beta Kenyon cell",
    "DA": "dopaminergic neuron",
    "DA-PAM": "PAM dopaminergic neuron",
    "5HT": "serotonergic neuron",
    "OA": "octopaminergic neuron",
    "TA": "tyraminergic neuron",
    "MA_Other": "other monoaminergic neuron",
    "EnsheathingGlia": "ensheathing glial cell",
    "Astrocytes": "astrocyte",
    "Astrocytes-like": "astrocyte-like cell",
    "CortexGlia": "cortex glial cell",
    "SurfaceGlia": "surface glial cell",
    "GliaOther": "other glial cell",
    "Other-ACh": "other cholinergic neuron",
    "Other-ACh-DA": "other neuron with cholinergic and dopaminergic markers",
    "OtherNeurons": "other neuron",
    "IPCs": "insulin-producing cell",
    "ClockNeurons": "clock neuron",
}


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    clustering = cfg["sample_build"]["clusterings"][0]
    counts: dict[str, Counter[str]] = defaultdict(Counter)
    klass: dict[str, str] = {}
    members = []
    all_types = set()
    with gzip.open(CACHE / "metadata.tsv.gz", "rt") as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = ["cell"] + next(rd)                 # R's write.table: no name for row names
        col = {h: i for i, h in enumerate(head)}
        for r in rd:
            ann, cls = r[col["celltype_ann"]], r[col["celltype"]]
            all_types.add(ann)
            if klass.setdefault(ann, cls) != cls:
                raise SystemExit(f"{ann} in two classes")
            if r[col["stim"]] != "sat00":
                continue
            sample = SAMPLE_OF[r[col["orig.ident"]]]
            barcode = r[col["cell"]].removeprefix(r[col["orig.ident"]] + "_")
            counts[ann][sample] += 1
            members.append((f"{sample}_{barcode}", ann))
    missing = all_types - set(counts)
    if missing:
        raise SystemExit(f"types with no sated cells: {sorted(missing)}")
    anns = []
    for ann in sorted(counts, key=lambda a: (klass[a], int(a.split("_", 1)[0]))):
        key = re.fullmatch(r"\d+_(.+)", ann).group(1)
        anns.append({"label": ann, "type": TYPES[key], "author_class": klass[ann],
                     "clustering": clustering["id"], "clustering_name": clustering["name"],
                     "source_cluster_id": ann, "cell_number": sum(counts[ann].values()),
                     "cells_by_sample": dict(sorted(counts[ann].items()))})
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        fh.writelines(f"{b}\t{c}\n" for b, c in members)
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' Seurat object (GEO GSE207799 supplementary "
                            "Thirst2_SCT_trimPlus.Robj): `celltype_ann`, sated cells only",
            "label_level": "author sub-cluster within 7 classes",
            "validate_against": "paper, Fig. 1F, Fig. S1 and STAR Methods (Annotation)",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(anns)} clusters, {len(members)} sated cells "
          f"({dict(Counter(s for b, _ in members for s in [b[:7]]))})")


if __name__ == "__main__":
    main()
