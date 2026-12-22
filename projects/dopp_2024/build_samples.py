#!/usr/bin/env python
"""Dopp et al. 2024: samples.json from Supplementary Table 1 (config `sample_build.lines`).

Each GEO run (GSM) is a 10x library pooling the brains of several DGRP lines, one line per
behavioural condition, so a GSM is not a Sample. One Sample per DGRP line x run (the
undisturbed sleep and wake rows only; curator 2026-12-22), with one Assay: that line's
cells of the run's library (GSM, SRX and BioSample as dbxrefs), as Calderon 2022's pooled
wells. The cells per line x run come from the authors' SCope loom (per-cell `Run` and
`Genotype`, from demuxlet), which also gives the Samples each Clustering uses.

Usage:
    uv run python projects/dopp_2024/build_samples.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import h5py
import yaml

from vfb_scrnaseq.ids import IDRegistry

PROJ = Path(__file__).resolve().parent
REPO_ROOT = PROJ.parents[1]
LOOM = REPO_ROOT / ".cache" / "dopp_2024" / "scope" / "Fly_Sleep.loom"


def loom_cells() -> Counter:
    """(run, DGRP line, condition) -> cells, from the loom's per-cell attributes."""
    with h5py.File(LOOM, "r") as f:
        ca = f["col_attrs"]
        dec = lambda k: [x.decode() if isinstance(x, bytes) else str(x) for x in ca[k][:]]
        runs, lines, conds = dec("Run"), dec("Genotype"), dec("Condition")
    return Counter((int(r), "DGRP-" + g.removeprefix("line_"), c) for r, g, c in zip(runs, lines, conds))


def main() -> None:
    cfg = yaml.safe_load((PROJ / "config.yaml").read_text())
    sb, acc = cfg["sample_build"], cfg["dataset"]["accession"]
    cells = loom_cells()

    reg = IDRegistry.load(REPO_ROOT / "id_registry" / "registry.json")
    dataset_id = reg.mint("Dataset", acc, label=cfg["source"]["title"], accession=acc)
    samples, assays = [], []
    for row in sb["lines"]:
        run, line, cond, age = row["run"], row["line"], row["condition"], row["age"]
        n = cells[(run, line, cond)]
        if not n:
            raise SystemExit(f"no cells in the loom for run {run} {line} {cond}")
        sample_id = f"run{run}_{line}"
        svid = reg.mint("Sample", f"{acc}:{sample_id}", label=sample_id)
        avid = reg.mint("Assay", f"{acc}:{sample_id}:10x", label=f"{sample_id} 10x")
        rgeo = sb["runs"][run]
        assays.append({"vfbseq_id": avid, "library_id": sample_id, "accession": rgeo["gsm"],
                       "sra": rgeo["sra"], "biosample": rgeo["biosample"], "n_sources": n,
                       "method": sb["assay_method"], "sample_vfbseq_id": svid,
                       "associated_dataset": dataset_id})
        samples.append({
            "vfbseq_id": svid, "sample_id": sample_id,
            "label": f"{sb['tissue']['label']}, {age}, {sb['sex']}, {line}, "
                     f"{sb['condition_labels'][cond]}, run {run}",
            "tissue_raw": None, "age_raw": age, "timepoint": cond, "genotype": line,
            "stock": sb["stock_map"].get(line), "strain": sb["strain_map"][line],
            "sex": sb["sex"], "stage": sb["age_map"][age], "sample_tissue": [sb["tissue"]],
            "associated_dataset": dataset_id, "assay_vfbseq_ids": [avid], "n_assays": 1,
        })

    # every Clustering counts the S/W cells only, so it uses every Sample with cells
    clusterings = []
    for c in sb["clusterings"]:
        clusterings.append({
            "vfbseq_id": reg.mint("Clustering", f"{acc}:{c['id']}", label=c["name"]),
            "subset": c["id"], "associated_dataset": dataset_id, "name": c["name"],
            "samples": [s["vfbseq_id"] for s in samples],
        })
    out = {"dataset": {"vfbseq_id": dataset_id, "accession": acc, "site": cfg["dataset"]["site"]},
           "samples": samples, "assays": assays, "clusterings": clusterings}
    (PROJ / "samples.json").write_text(json.dumps(out, indent=2) + "\n")
    reg.save()
    print(f"wrote {len(samples)} samples ({sum(a['n_sources'] for a in assays)} cells), "
          f"{len(assays)} assays, {len(clusterings)} clusterings")


if __name__ == "__main__":
    main()
