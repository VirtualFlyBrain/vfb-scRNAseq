#!/usr/bin/env python
"""Cachero et al. 2026: cell_type_annotations.json from the authors' per-cell labels.

The authors integrated all four stages (6, 24, 36, 48 h APF) and annotated each cell once,
across stages, in three objects: all cells (`CellType`: neuron / glia / other), neurons
(`hemilineage`, `birthtime`, `neurotransmitter`, `amines`, `precursorsAnnotation`) and glia
(`GliaCellType`). export_metadata.R writes them per cell to
.cache/cachero_2026/metadata.tsv.gz. One Clustering per annotation set (config.yaml):

  hemilineage       "<hemilineage> <birth time>" (e.g. "06A secondary", "15B primary",
                    "09A early secondary"); hemilineage "Unclassified" and the SEZ
                    hemilineage 27X are held (unannotated), and neurons with a hemilineage
                    but no birth time (stem region) are one held cluster
  neurotransmitter  Acetylcholine / GABA / Glutamate
  amines            dopamine / serotonin / octopamine / tyramine / histamine
  precursors        NB / GMC / earlyNeuron (stem region; "neuron" there is a neuron, not
                    a precursor, and is left out)
  glia              GliaCellType; "unassigned" held (unannotated)

  label / type       as above; labels are unique across clusterings
  source_cluster_id  the author value(s)
  author_class       the authors' object (neuron / glia)
  cells_by_sample    cells per Sample (library), cells_by_stage per stage (h APF)

Also writes .cache/cachero_2026/memberships.tsv.gz (barcode<TAB>cluster; a cell is in one
cluster per clustering, so may have several rows) for the expression build.

Usage:
    uv run python projects/cachero_2026/build_clusters.py
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml

from vfb_scrnaseq.ingest import fetch_series

PROJ = Path(__file__).resolve().parent
CACHE = PROJ.parents[1] / ".cache" / "cachero_2026"
AUTHOR_CELLS, AUTHOR_NEURONS, AUTHOR_GLIA = 379962, 302765, 69796

BIRTH = {"primary": "primary", "secondary": "secondary", "earlysecondary": "early secondary"}
HELD_HEMILINEAGES = {"Unclassified", "27X"}
PRECURSORS = {"NB", "GMC", "earlyNeuron"}


def library_samples(cfg: dict) -> dict[str, str]:
    """10x library name (GSM description "Library name: SITTA2") -> Sample id."""
    samples = json.loads((PROJ / "samples.json").read_text())
    sample_of_gsm = {}
    for a in samples["assays"]:
        sid = next(s["sample_id"] for s in samples["samples"] if s["vfbseq_id"] == a["sample_vfbseq_id"])
        sample_of_gsm[a["accession"]] = sid
    out = {}
    for gsm in fetch_series(cfg["dataset"]["accession"]).samples:
        lib = next(f.rsplit("/", 1)[1].split("_", 1)[1].split(".")[0]
                   for f in gsm.supplementary_files if f.endswith(".csv.gz"))
        out[lib] = sample_of_gsm[gsm.accession]
    return out


def labels(r: dict) -> dict[str, tuple[str, str, bool]]:
    """clustering -> (cluster label, source value, held) for one cell."""
    out = {}
    if r["hemilineage"]:
        h, b = r["hemilineage"], r["birthtime"]
        if h in HELD_HEMILINEAGES:
            out["hemilineage"] = (h, h, True)
        elif not b:
            out["hemilineage"] = ("hemilineage neuron, no birth time", "<hemilineage> / NA", True)
        else:
            out["hemilineage"] = (f"{h} {BIRTH[b]}", f"{h} / {b}", False)
    if r["neurotransmitter"]:
        out["neurotransmitter"] = (r["neurotransmitter"], r["neurotransmitter"], False)
    if r["amines"]:
        out["amines"] = (r["amines"], r["amines"], False)
    if r["precursorsAnnotation"] in PRECURSORS:
        out["precursors"] = (r["precursorsAnnotation"], r["precursorsAnnotation"], False)
    if r["GliaCellType"]:
        g = r["GliaCellType"]
        out["glia"] = (g if g == "astrocytes" else f"{g} glia", g, g == "unassigned")
    return out


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    clusterings = {c["id"]: c for c in cfg["sample_build"]["clusterings"]}
    sample_of_lib = library_samples(cfg)
    cells: dict[tuple[str, str], list[dict]] = defaultdict(list)
    meta: dict[tuple[str, str], tuple[str, bool]] = {}
    n = Counter()
    with gzip.open(CACHE / "metadata.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n["cells"] += 1
            n[r["CellType"]] += 1
            for cl, (lab, src, held) in labels(r).items():
                cells[(cl, lab)].append(r)
                meta[(cl, lab)] = (src, held)
    if (n["cells"], n["neuron"], n["glia"]) != (AUTHOR_CELLS, AUTHOR_NEURONS, AUTHOR_GLIA):
        raise SystemExit(f"expected {AUTHOR_CELLS} cells ({AUTHOR_NEURONS} neurons, {AUTHOR_GLIA} glia): {dict(n)}")
    labs = [lab for _, lab in cells]
    if len(labs) != len(set(labs)):
        raise SystemExit("cluster labels repeat across clusterings")
    order = sorted(cells, key=lambda k: (list(clusterings).index(k[0]), meta[k][1], k[1]))
    anns = []
    for cl, lab in order:
        src, held = meta[(cl, lab)]
        rs = cells[(cl, lab)]
        rec = {"label": lab, "type": lab, "clustering": cl, "clustering_name": clusterings[cl]["name"],
               "source_cluster_id": src, "author_class": "glia" if cl == "glia" else "neuron",
               "cell_number": len(rs),
               "cells_by_sample": dict(sorted(Counter(sample_of_lib[r["library"]] for r in rs).items())),
               "cells_by_stage": {f"{s} h APF": c for s, c in
                                  sorted(Counter(int(r["stage"]) for r in rs).items())}}
        if held:
            rec["unannotated"] = True
        anns.append(rec)
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        for k in order:
            fh.writelines(f"{r['cell']}\t{k[1]}\n" for r in cells[k])
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the authors' per-cell metadata (github.com/FlyNeuroAtlas/DevSeqVNC, metadata/: "
                            "VNC_metadata.rds, VNC_neurons_metadata.rds, VNC_glia_metadata.rds)",
            "label_level": "author annotation sets of the stage-integrated atlas, each cell annotated once "
                           "across 6-48 h APF",
            "validate_against": "the authors' object sizes: 379,962 cells, 302,765 neurons, 69,796 glia",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    per = Counter((a["clustering"], bool(a.get("unannotated"))) for a in anns)
    print(f"wrote {len(anns)} clusters over {n['cells']} cells: "
          + ", ".join(f"{cl} {per[(cl, False)]} (+{per[(cl, True)]} held)" for cl in clusterings))


if __name__ == "__main__":
    main()
