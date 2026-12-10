#!/usr/bin/env python
"""Check each project's config `source` / `dataset` blocks against PubMed, FlyBase and GEO.

Online (weekly workflow, or by hand after a new project's stage 1). The config is the
one place a paper's and a dataset's identifiers are written by hand; provenance.json is
checked against it offline (scripts/check_sources.py). Here:

- PubMed (E-utilities esummary, by `source.pmid`): title, DOI, PMCID, year, first
  author's surname and journal;
- FlyBase Chado (by `source.fbrf`): the FBrf exists, links the PMID, and has the same
  title. `source.fbrf_pending: true` marks an FBrf not yet in a public FlyBase release
  (reported, not failed);
- GEO (esummary of the GDS record, for a GSE `dataset.accession`): the series exists,
  its BioProject is `dataset.bioproject`, its platforms include `dataset.platform`, and
  it lists the PMID if it lists any.

Titles compare case-, punctuation- and accent-insensitively. ArrayExpress datasets and
sources with no PMID (preprints) are skipped for the parts that need them. Writes
nothing.

Usage:
    uv run python scripts/check_sources_online.py [--project P ...]   # exit 1 on a mismatch
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vfb_scrnaseq.chado import psql  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def norm(s) -> str:
    s = unicodedata.normalize("NFKD", str(s or ""))
    return re.sub(r"[^a-z0-9]", "", s.lower())


def _get(url: str, params: dict, tries: int = 3) -> dict:
    url = url + "?" + urllib.parse.urlencode(params)
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def pubmed(pmids: list[str]) -> dict:
    if not pmids:
        return {}
    res = _get(EUTILS + "esummary.fcgi", {"db": "pubmed", "retmode": "json", "id": ",".join(pmids)})
    return res["result"]


def geo(accessions: list[str]) -> dict:
    """{GSE: GDS esummary record}; a GSE's GDS uid is 200000000 + its number."""
    if not accessions:
        return {}
    uids = [str(200000000 + int(a[3:])) for a in accessions]
    res = _get(EUTILS + "esummary.fcgi", {"db": "gds", "retmode": "json", "id": ",".join(uids)})["result"]
    return {res[u]["accession"]: res[u] for u in res.get("uids", [])}


def chado(fbrfs: list[str]) -> dict:
    """{FBrf: (title, {xref db:accession})} for the FBrfs Chado has."""
    if not fbrfs:
        return {}
    q = ("select p.uniquename, p.title, coalesce((select string_agg(lower(db.name)||':'||x.accession, ',') "
         "from pub_dbxref pd join dbxref x using (dbxref_id) join db using (db_id) "
         "where pd.pub_id = p.pub_id), '') from pub p where p.is_obsolete = false and p.uniquename in (%s)"
         % ",".join(f"'{f}'" for f in fbrfs if re.fullmatch(r"FBrf\d{7}", f)))
    for i in range(3):
        r = subprocess.run(psql() + ["-c", q], capture_output=True, text=True)
        if r.returncode == 0:
            break
        time.sleep(5)
    else:
        raise SystemExit(f"Chado query failed: {r.stderr.strip()}")
    out = {}
    for line in r.stdout.strip().splitlines():
        fbrf, title, xrefs = line.split("\t")
        out[fbrf] = (title, set(xrefs.split(",")) if xrefs else set())
    return out


def surname(pubmed_name: str) -> str:
    """'Brunet Avalos C' -> 'Brunet Avalos' (PubMed puts initials last)."""
    parts = pubmed_name.split()
    return " ".join(parts[:-1]) if len(parts) > 1 else pubmed_name


def check(cfg: dict, pm: dict, gd: dict, fb: dict) -> tuple[list[str], list[str]]:
    """(problems, notes) for one project's config."""
    src, ds = cfg.get("source") or {}, cfg.get("dataset") or {}
    probs, notes = [], []
    pmid = str(src.get("pmid") or "")
    if pmid:
        r = pm.get(pmid)
        if not r or "error" in r:
            probs.append(f"PMID {pmid} not found in PubMed")
        else:
            ids = {a["idtype"]: a["value"] for a in r.get("articleids", [])}
            if src.get("title") and norm(r["title"]) != norm(src["title"]):
                probs.append(f"title: PubMed {r['title']!r}, config {src['title']!r}")
            if src.get("doi") and ids.get("doi", "").lower() != str(src["doi"]).lower():
                probs.append(f"doi: PubMed {ids.get('doi')}, config {src['doi']}")
            if src.get("pmcid") and ids.get("pmc") != src["pmcid"]:
                probs.append(f"pmcid: PubMed {ids.get('pmc')}, config {src['pmcid']}")
            years = {r.get("pubdate", "")[:4], r.get("epubdate", "")[:4]} - {""}
            if src.get("year") and str(src["year"]) not in years:
                probs.append(f"year: PubMed {sorted(years)}, config {src['year']}")
            if src.get("first_author") and r.get("authors"):
                fa = surname(r["authors"][0]["name"])
                if norm(fa) != norm(src["first_author"]):
                    probs.append(f"first author: PubMed {fa}, config {src['first_author']}")
            j = norm(src.get("journal"))
            if j and not any(norm(r.get(k)).startswith(j) or j.startswith(norm(r.get(k)))
                             for k in ("source", "fulljournalname")):
                probs.append(f"journal: PubMed {r.get('fulljournalname')}, config {src['journal']}")
    fbrf = src.get("fbrf")
    if fbrf:
        if fbrf not in fb:
            (notes if src.get("fbrf_pending") else probs).append(
                f"{fbrf} not in FlyBase Chado" + (" (fbrf_pending)" if src.get("fbrf_pending") else ""))
        else:
            if src.get("fbrf_pending"):
                notes.append(f"{fbrf} is now in Chado: remove fbrf_pending")
            title, xrefs = fb[fbrf]
            if pmid and f"pubmed:{pmid}" not in xrefs:
                probs.append(f"{fbrf} does not link PMID {pmid} (FlyBase xrefs {sorted(xrefs)})")
            if src.get("title") and norm(title) != norm(src["title"]):
                probs.append(f"title: FlyBase {fbrf} {title!r}, config {src['title']!r}")
    acc = str(ds.get("accession") or "")
    if acc.startswith("GSE"):
        g = gd.get(acc)
        if not g:
            probs.append(f"{acc} not found in GEO")
        else:
            if ds.get("bioproject") and g.get("bioproject") != ds["bioproject"]:
                probs.append(f"bioproject: GEO {acc} {g.get('bioproject') or 'none'}, config {ds['bioproject']}")
            plats = ds.get("platform")
            plats = [plats] if isinstance(plats, str) else (plats or [])
            geo_plats = {f"GPL{p}" for p in str(g.get("gpl", "")).split(";") if p}
            if not set(plats) <= geo_plats:
                probs.append(f"platform: GEO {acc} {sorted(geo_plats)}, config {plats}")
            geo_pmids = {str(p) for p in g.get("pubmedids", [])}
            if pmid and geo_pmids and pmid not in geo_pmids:
                probs.append(f"pmid: GEO {acc} lists {sorted(geo_pmids)}, config {pmid}")
    return probs, notes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", nargs="*", help="default: every project")
    args = ap.parse_args()
    names = args.project or sorted(p.parent.name for p in (REPO_ROOT / "projects").glob("*/config.yaml"))
    cfgs = {n: yaml.safe_load((REPO_ROOT / "projects" / n / "config.yaml").read_text()) for n in names}
    srcs = [c.get("source") or {} for c in cfgs.values()]
    accs = sorted({str((c.get("dataset") or {}).get("accession")) for c in cfgs.values()
                   if str((c.get("dataset") or {}).get("accession", "")).startswith("GSE")})
    pm = pubmed(sorted({str(s["pmid"]) for s in srcs if s.get("pmid")}))
    gd = geo(accs)
    fb = chado(sorted({s["fbrf"] for s in srcs if s.get("fbrf")}))
    failed = 0
    for n, cfg in cfgs.items():
        probs, notes = check(cfg, pm, gd, fb)
        print(f"  {'FAIL' if probs else 'ok  '} {n}")
        for p in probs:
            print(f"         {p}")
        for x in notes:
            print(f"         note: {x}")
        failed += bool(probs)
    print(f"\n{failed} project(s) with mismatches" if failed else "\nOK - every source matches PubMed, FlyBase and GEO.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
