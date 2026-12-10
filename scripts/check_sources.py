#!/usr/bin/env python
"""Check each project's provenance.json against its config and its build outputs.

Offline (CI). Catches facts written by hand into provenance that disagree with the
config or the generated files:

- the publication data source (`type` publication / preprint whose id is the config's
  `source.doi`) has the config's `source.title` as its label and the config's PMID,
  PMCID and FBrf among its xrefs;
- the config's `dataset.accession` is a data source (its id or url) and its
  `dataset.bioproject` is among that source's xrefs;
- the numbers in `summary` agree with `expression_report.md` (written by
  build_expression.py): "<g> genes x <c> cells / nuclei", "<n> (cluster x gene) rows",
  "total/filtered gene counts <t> / <f>", "<n> (Clusters) loaded" / "<n> mapped to FBbt
  ... and loaded" against the loaded clusters, and "<n> ... held" (summed when the
  summary gives several) against the held clusters. Only these phrasings are read; a
  summary worded otherwise is not checked for that number.

The config's `source` block itself is checked against PubMed, FlyBase and GEO by
scripts/check_sources_online.py (weekly workflow). Writes nothing.

Usage:
    uv run python scripts/check_sources.py [--project P ...]   # exit 1 on a mismatch
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import unicodedata
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
NUM = r"(\d[\d,]*)"


def norm(s) -> str:
    """Case, punctuation and accent-insensitive form for comparing titles."""
    s = unicodedata.normalize("NFKD", str(s or ""))
    return re.sub(r"[^a-z0-9]", "", s.lower())


def _int(s: str) -> int:
    return int(s.replace(",", ""))


def report_numbers(text: str) -> dict:
    """Numbers stated by build_expression.py's expression_report.md."""
    out = {}
    if m := re.search(rf"{NUM} genes x {NUM} cells; {NUM} clusters; {NUM} filtered rows", text):
        out["genes"], out["cells"], out["clusters"], out["rows"] = map(_int, m.groups())
    m = re.search(rf"not loaded: {NUM} held clusters", text)
    out["held"] = _int(m.group(1)) if m else 0
    if m := re.search(rf"total_gene_count \*\*{NUM}\*\*, filtered_gene_count \*\*{NUM}\*\*", text):
        out["total"], out["filtered"] = map(_int, m.groups())
    return out


def summary_problems(summary: str, rep: dict) -> list[str]:
    probs = []

    def cmp(what, said, actual):
        if actual is not None and said != actual:
            probs.append(f"summary says {said:,} {what}, expression_report.md {actual:,}")

    for m in re.finditer(rf"{NUM} genes x {NUM} (?:[a-z]+ )?(?:cells|nuclei)", summary):
        cmp("genes", _int(m.group(1)), rep.get("genes"))
        cmp("cells", _int(m.group(2)), rep.get("cells"))
    for m in re.finditer(rf"{NUM} (?:cluster x gene )?rows", summary):
        cmp("rows", _int(m.group(1)), rep.get("rows"))
    if m := re.search(rf"total/filtered gene counts {NUM} / {NUM}", summary):
        cmp("total genes", _int(m.group(1)), rep.get("total"))
        cmp("filtered genes", _int(m.group(2)), rep.get("filtered"))
    for pat in (rf"{NUM} (?:Clusters |clusters |cell types (?:\([^)]*\) )?)?loaded\b",
                rf"{NUM}(?:,? all)? mapped to (?:FBbt|\d+ distinct FBbt terms)"
                rf"(?: \([^)]*\))? and loaded\b"):
        for m in re.finditer(pat, summary):
            cmp("loaded clusters", _int(m.group(1)), rep.get("clusters"))
    held = [_int(x) for x in re.findall(rf"{NUM}(?: [\w'/-]+){{0,7}} held\b", summary)]
    if re.search(r"\bnone held\b", summary):
        held.append(0)
    if held:
        cmp("held clusters", sum(held), rep.get("held"))
    return probs


def check(project: str) -> list[str]:
    proj = REPO_ROOT / "projects" / project
    cfg = yaml.safe_load((proj / "config.yaml").read_text())
    prov = json.loads((proj / "provenance.json").read_text())
    src, ds = cfg.get("source") or {}, cfg.get("dataset") or {}
    sources = prov.get("data_sources", [])
    probs = []

    doi = str(src.get("doi", "")).lower()
    pubs = [s for s in sources if s.get("type") in ("publication", "preprint")
            and s.get("id", "").lower() == doi]
    if doi and not pubs:
        probs.append(f"no publication data source with id {doi}")
    for s in pubs:
        if src.get("title") and norm(s.get("label")) != norm(src["title"]):
            probs.append(f"publication label {s.get('label')!r} is not the config title "
                         f"{src['title']!r}")
        xrefs = set(s.get("xrefs", []))
        for key, prefix in (("pmid", "PMID:"), ("pmcid", "PMCID:"), ("fbrf", "FlyBase:")):
            if src.get(key) and f"{prefix}{src[key]}" not in xrefs:
                probs.append(f"publication xrefs lack {prefix}{src[key]} (config {key})")

    acc = str(ds.get("accession", ""))
    if acc:
        hits = [s for s in sources if s.get("id") == acc or acc in s.get("url", "")]
        if not hits:
            probs.append(f"dataset accession {acc} is not a data source")
        elif ds.get("bioproject") and not any(
                f"BioProject:{ds['bioproject']}" in s.get("xrefs", []) for s in hits):
            probs.append(f"data source {acc} xrefs lack BioProject:{ds['bioproject']}")

    report = proj / "expression_report.md"
    if report.exists():
        probs += summary_problems(prov.get("summary", ""), report_numbers(report.read_text()))
    return probs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", nargs="*", help="default: every project with provenance.json")
    args = ap.parse_args()
    projects = args.project or sorted(
        p.parent.name for p in (REPO_ROOT / "projects").glob("*/provenance.json"))
    bad = {}
    for project in projects:
        probs = check(project)
        print(f"  {'FAIL' if probs else 'ok  '} {project}")
        if probs:
            bad[project] = probs
    for project, probs in bad.items():
        print(f"\n{project}:")
        for p in probs:
            print(f"    {p}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
