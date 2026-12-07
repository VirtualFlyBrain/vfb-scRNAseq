#!/usr/bin/env python
"""Lee et al. 2025: cell_type_annotations.json from the authors' final cell labels.

The authors integrated the three species' central brain nuclei (RPCA, D. melanogaster as
reference), clustered them (36 clusters at resolution 0.2) and subclustered iteratively
by class; the final labels are the identities of their Seurat object
(TrioBrain.integrated_slim_labeled_final.rds, Zenodo 15016454), exported by
export_seurat.R as `ClusterLabel` in .cache/lee_2025/metadata.tsv.gz. Only the
D. melanogaster nuclei (orig.ident Dmel_rep1-6: 49,839) are used.

Labels are of three kinds:
  - the 107 annotated cell types of the paper (e.g. "γ-KC", "Ach_3", "Tk_sNPF"), each
    with its class (the paper's groups: glia, Kenyon cells, monoaminergic, Clock, OPN,
    Poxn, fru, neuropeptidergic, cholinergic, glutamatergic, GABAergic);
  - "Unanno_<class>": nuclei of a class left in no subcluster type (class recorded);
  - integers: top-level integrated clusters not subclustered or typed (unannotated, held).

  label / type       the authors' label
  source_cluster_id  the authors' label
  author_class       the class (Unanno_<class> and the type prefixes; see CLASS)
  cells_by_sample    nuclei per Sample

Also writes .cache/lee_2025/memberships.tsv.gz (cell<TAB>cluster; cells rep<n>_<barcode>,
as in combine_matrices.py) for the expression build.

Usage:
    uv run python projects/lee_2025/build_clusters.py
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
CACHE = PROJ.parents[1] / ".cache" / "lee_2025"
AUTHOR_DMEL_CELLS, AUTHOR_TYPES = 49839, 107

GLIA = {"AST", "CTX", "ENS", "PRN", "SUB"}
MONOAMINE = {"DOP_1", "DOP_2", "DOP/SER", "SER", "OCTY", "TY_1", "TY_2", "TY_3", "Tbh"}
UNANNO_CLASS = {"Ach": "cholinergic", "GABA": "GABAergic", "Glu": "glutamatergic",
                "MA": "monoaminergic", "NP": "neuropeptidergic", "Poxn": "Poxn", "glia": "glia"}


def author_class(label: str) -> str | None:
    if label.startswith("Unanno_"):
        return UNANNO_CLASS[label[len("Unanno_"):]]
    if label.isdigit():
        return None
    if label in GLIA:
        return "glia"
    if label.endswith("KC") or "-KC" in label:
        return "Kenyon cell"
    if label in MONOAMINE:
        return "monoaminergic"
    for prefix, cls in (("Clock_", "Clock"), ("Poxn_", "Poxn"), ("fru_", "fru"), ("Ach_", "cholinergic"),
                        ("Glu_", "glutamatergic"), ("GABA_", "GABAergic")):
        if label.startswith(prefix):
            return cls
    if label == "OPN":
        return "OPN"
    return "neuropeptidergic"


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    (clustering,) = cfg["sample_build"]["clusterings"]
    samples = json.loads((PROJ / "samples.json").read_text())["samples"]
    sample_of_rep = {s["biorep"]: s["sample_id"] for s in samples}
    cells: dict[str, list[tuple[str, str]]] = defaultdict(list)
    with gzip.open(CACHE / "metadata.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m = re.fullmatch(r"Dmel_rep(\d)", r["orig.ident"])
            if not m:
                continue
            bc = re.fullmatch(r"rep\d_(.+-1)_\d", r["barcode"]).group(1)
            cells[r["ClusterLabel"]].append((m.group(1), bc))
    n = sum(len(v) for v in cells.values())
    typed = [lab for lab in cells if not lab.isdigit() and not lab.startswith("Unanno_")]
    if n != AUTHOR_DMEL_CELLS or len(typed) != AUTHOR_TYPES:
        raise SystemExit(f"expected {AUTHOR_DMEL_CELLS} D. melanogaster nuclei and {AUTHOR_TYPES} types: "
                         f"{n} / {len(typed)}")
    order = sorted(cells, key=lambda lab: (lab.isdigit(), lab.startswith("Unanno_"),
                                            int(lab) if lab.isdigit() else 0, lab))
    anns = []
    for lab in order:
        rec = {"label": lab, "type": lab, "clustering": clustering["id"],
               "clustering_name": clustering["name"], "source_cluster_id": lab,
               "cell_number": len(cells[lab]),
               "cells_by_sample": dict(sorted(Counter(sample_of_rep[rep] for rep, _ in cells[lab]).items()))}
        cls = author_class(lab)
        if cls:
            rec["author_class"] = cls
        if lab.isdigit():
            rec["unannotated"] = True
        anns.append(rec)
    with gzip.open(CACHE / "memberships.tsv.gz", "wt") as fh:
        fh.write("barcode\tcluster\n")
        for lab in order:
            fh.writelines(f"rep{rep}_{bc}\t{lab}\n" for rep, bc in cells[lab])
    out = {
        "source": {"doi": cfg["source"]["doi"], "title": cfg["source"]["title"]},
        "dataset": {
            "accession": cfg["dataset"]["accession"],
            "label_source": "the identities of the authors' Seurat object (Zenodo 15016454, "
                            "TrioBrain.integrated_slim_labeled_final.rds); D. melanogaster nuclei only",
            "label_level": "author cell type (iterative subclustering of the three-species integration)",
            "validate_against": "the authors' cell_type_freq.tsv (Zenodo Processed_Data): per-type D. melanogaster "
                                "frequencies over 49,839 nuclei",
        },
        "annotations": anns,
    }
    (PROJ / "cell_type_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(anns)} clusters ({len(typed)} types), {n} nuclei; "
          f"unannotated {sum(1 for a in anns if a.get('unannotated'))}")


if __name__ == "__main__":
    main()
