#!/usr/bin/env python
"""Weekly: when FlyBase makes a new release, open one issue listing what to update.

Reads the current FlyBase release from flybase.org. If it is newer than the release
recorded in `checks/flybase_release_check.json`, it checks, for this repo and
vfb-EPseq-ontology (its `main` on GitHub, or a local clone with --epseq):

1. Gene ids: re-classifies each project's input gene ids (or, for h5ad projects,
   symbols without ids) against FlyBase Chado whose `gene_id_map.tsv` is at an older
   release (the committed maps list the inputs, so no source files are needed), and
   counts the ids and symbols used by the expression output that changed.
2. FlyBase ids: every FlyBase id the built metadata files use (alleles, constructs,
   insertions, split combinations, stocks, strains, pubs, and the ids in `VFBexp_`
   driver class ids) is still current in Chado, or what replaced it.
3. FBdv and FBcv terms in the metadata files are not obsolete in the ontologies'
   current releases.

It then opens one issue for the release, with the results, the commands to update
the projects that changed, and the release checklist: the
vfb-scRNAseq-gene-annotations release (which takes the new FlyBase files, downloaded
by hand) and the publish workflows. The issue is opened for every new release,
because the gene annotations need a release even when no id has changed (new labels,
synonyms, GO and gene group annotations). If Chado or the ontologies can't be
reached, the issue says which checks did not run.

Each release is handled once: `checks/flybase_release_check.json` records it.

Usage:
    uv run python scripts/check_flybase_release.py [--dry-run] [--epseq PATH]
Writes `changed=true|false` (checks/ record changed) to $GITHUB_OUTPUT when set.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import importlib.util
import json
import os
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vfb_scrnaseq import flybase_ids as fi  # noqa: E402
from vfb_scrnaseq import gene_ids as ug  # noqa: E402

RECORD = REPO_ROOT / "checks" / "flybase_release_check.json"
SCRNASEQ = "vfb-scRNAseq"
EPSEQ = "vfb-EPseq-ontology"
EPSEQ_GITHUB = "VirtualFlyBrain/vfb-EPseq-ontology"
GENES = "VirtualFlyBrain/vfb-scRNAseq-gene-annotations"
SHOW = 30   # most rows listed per table in the issue

UPDATE_COMMANDS = {
    SCRNASEQ: ["uv run python scripts/update_gene_ids.py    --project {p}",
               "uv run python scripts/check_merged_genes.py --project {p}",
               "uv run python scripts/build_expression.py   --project {p}",
               "uv run python scripts/build_rdf.py          --project {p}"],
    EPSEQ: ["uv run python scripts/update_gene_ids.py --project {p}",
            "ROBOT_JAVA_ARGS=-Xmx12g uv run python scripts/build.py --project {p}"],
}


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _output(**kv) -> None:
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as fh:
            fh.writelines(f"{k}={str(v).lower()}\n" for k, v in kv.items())


def _retry(fn, *args, tries: int = 3, delay: float = 30):
    """fn(*args), tried again after a pause if it fails (a dropped connection to Chado or GitHub)."""
    for attempt in range(1, tries + 1):
        try:
            return fn(*args)
        except Exception as e:  # noqa: BLE001
            if attempt == tries:
                raise
            print(f"  {type(e).__name__} ({str(e)[:80]}); retrying in {delay:.0f}s", file=sys.stderr)
            time.sleep(delay)


# --- inputs: gene id maps and metadata files from both repos ------------------------

def _github(path: str) -> list[dict] | bytes:
    """A GitHub contents listing (list) or a raw file (bytes) from vfb-EPseq-ontology main."""
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN")
    if path.startswith("https://"):
        url, accept = path, "application/octet-stream"
    else:
        url, accept = (f"https://api.github.com/repos/{EPSEQ_GITHUB}/contents/{path}?ref=main",
                       "application/vnd.github+json")
    req = urllib.request.Request(url, headers={"User-Agent": "vfb-scrnaseq/0.0", "Accept": accept,
                                               **({"Authorization": f"Bearer {token}"} if token else {})})
    with urllib.request.urlopen(req, timeout=120) as r:  # noqa: S310
        body = r.read()
    return json.loads(body) if accept.endswith("json") else body


def _epseq_files(local: Path | None) -> tuple[dict[str, str], dict[str, str]]:
    """({project: gene_id_map.tsv text}, {metadata file name: OWL text}) for vfb-EPseq-ontology."""
    if local:
        maps = {p.parent.name: p.read_text() for p in sorted(local.glob("projects/*/gene_id_map.tsv"))}
        owls = {p.name: p.read_text() for p in sorted(local.glob("metadata/*.owl"))}
        return maps, owls
    maps = {}
    for d in _github("projects"):
        if d["type"] == "dir":
            files = {f["name"]: f for f in _github(d["path"])}
            if "gene_id_map.tsv" in files:
                maps[d["name"]] = _github(files["gene_id_map.tsv"]["download_url"]).decode()
    owls = {f["name"]: _github(f["download_url"]).decode()
            for f in _github("metadata") if f["name"].endswith(".owl")}
    return maps, owls


def load_inputs(epseq: Path | None) -> tuple[list[dict], dict[str, dict[str, str]], list[str]]:
    """Gene id maps [{repo, project, header, rows}], metadata texts {repo: {file: text}}, problems."""
    maps, owls, problems = [], {SCRNASEQ: {}, EPSEQ: {}}, []
    for p in sorted(REPO_ROOT.glob("projects/*/gene_id_map.tsv")):
        maps.append({"repo": SCRNASEQ, "project": p.parent.name, "text": p.read_text()})
    owls[SCRNASEQ] = {p.name: p.read_text() for p in sorted(REPO_ROOT.glob("metadata/*.owl"))}
    try:
        emaps, owls[EPSEQ] = _retry(_epseq_files, epseq)
        maps += [{"repo": EPSEQ, "project": k, "text": v} for k, v in emaps.items()]
    except Exception as e:  # noqa: BLE001 - GitHub unavailable / rate limited
        problems.append(f"{EPSEQ} files could not be read ({type(e).__name__}: {str(e)[:120]}), "
                        "so its projects were not checked")
    for m in maps:
        header, _, body = m.pop("text").partition("\n")
        m["header"], m["rows"] = header, list(csv.DictReader(body.splitlines(), delimiter="\t"))
        r = re.search(r"FlyBase (FB\d{4}_\d{2})", header)
        m["release"] = r.group(1) if r else ""
    return maps, owls, problems


# --- checks ---------------------------------------------------------------------------

def compare(old: list[dict], new: list[dict]) -> dict:
    """Changes between a committed map and a re-classification of the same ids."""
    nb = {(r["input_fbgn"], r["input_symbol"]): r for r in new}
    ids, symbols, examples = 0, 0, []
    for r in old:
        n = nb.get((r["input_fbgn"], r["input_symbol"]))
        if n is None:
            continue
        if (n["status"], n["current_fbgn"]) != (r["status"], r["current_fbgn"]):
            ids += 1
            if len(examples) < 5:
                examples.append(f"{r['input_fbgn'] or 'symbol'} ({r['input_symbol']}): {r['status']} "
                                f"{r['current_fbgn'] or '-'} -> {n['status']} {n['current_fbgn'] or '-'}")
        elif n["current_symbol"] != r["current_symbol"]:
            symbols += 1
    return {"ids": ids, "symbols": symbols, "examples": examples}


def check_genes(maps: list[dict], release: str) -> tuple[dict, str]:
    """{(repo, project): compare()} for maps older than the release; '' or why Chado failed."""
    results = {}
    for m in maps:
        if m["release"] == release:
            continue
        try:
            new = _retry(ug.reclassify, [(r["input_fbgn"], r["input_symbol"]) for r in m["rows"]])
        except Exception as e:  # noqa: BLE001 - Chado unreachable / psql missing
            return results, f"{type(e).__name__}: {str(e)[:120]}"
        results[(m["repo"], m["project"])] = r = compare(m["rows"], new)
        print(f"  {m['repo']} {m['project']}: {r['ids']} id change(s), {r['symbols']} symbol change(s)")
    return results, ""


def used_ids(owls: dict[str, dict[str, str]]) -> dict[str, dict[str, set[str]]]:
    """{'flybase' | 'FBdv' | 'FBcv': {id: {'repo file', ...}}} over every metadata file."""
    used: dict[str, dict[str, set[str]]] = {k: defaultdict(set) for k in ("flybase", "FBdv", "FBcv")}
    for repo, files in owls.items():
        for name, text in files.items():
            for kind, ids in fi.referenced_ids(text).items():
                for i in ids:
                    used[kind][i].add(f"{repo} `{name}`")
    return used


def check_ids(used: dict[str, dict[str, set[str]]]) -> tuple[dict, list[str]]:
    """{kind: {id: status}} for ids that are not current, and the checks that could not run."""
    bad, problems = {}, []
    try:
        status = _retry(fi.chado_status, sorted(used["flybase"]))
        bad["flybase"] = {i: s for i, s in status.items() if s["status"] != "current"}
    except Exception as e:  # noqa: BLE001
        problems.append(f"FlyBase ids were not checked: Chado could not be queried ({type(e).__name__})")
    for prefix in ("FBdv", "FBcv"):
        try:
            status = fi.term_status(sorted(used[prefix]), _retry(fi.obo_terms, prefix))
            bad[prefix] = {i: s for i, s in status.items() if s["status"] != "current"}
        except Exception as e:  # noqa: BLE001
            problems.append(f"{prefix} terms were not checked: the ontology could not be read ({type(e).__name__})")
    return bad, problems


# --- the issue ------------------------------------------------------------------------

def _status_text(s: dict) -> str:
    if s["status"] == "replaced":
        return "replaced by " + ", ".join(s["replaced_by"])
    if s.get("consider"):
        return "obsolete (consider " + ", ".join(s["consider"]) + ")"
    return {"obsolete": "obsolete", "missing": "not in FlyBase"}.get(s["status"], s["status"])


def issue_body(full: str, release: str, maps: list[dict], genes: dict, genes_error: str,
               used: dict, bad: dict, problems: list[str]) -> str:
    lines = [f"FlyBase **{full}** is out. This lists what to update in VFB's scRNAseq and "
             "EPseq data, and the release steps.", ""]
    if problems or genes_error:
        lines += ["**Not checked:**", ""] + [f"- {p}" for p in problems]
        if genes_error:
            lines.append(f"- gene ids: Chado could not be queried ({genes_error})")
        lines.append("")

    lines += ["## 1. Gene ids in the expression data", ""]
    changed = {k: r for k, r in genes.items() if r["ids"] or r["symbols"]}
    behind = [m for m in maps if m["release"] != release]
    if not behind:
        lines.append(f"Every project's `gene_id_map.tsv` is already at {release}.")
    elif genes_error:
        lines.append(f"{len(behind)} project(s) have maps older than {release}; re-run the commands "
                     "below for each to see what changed.")
    elif not changed:
        lines.append(f"No gene id or symbol used by the expression output changed "
                     f"({len(genes)} project(s) checked).")
    else:
        lines.append(f"Ids and symbols used by the expression output that changed "
                     f"({len(changed)} of {len(genes)} project(s) checked):")
        lines.append("")
        for (repo, project), r in changed.items():
            lines.append(f"- {repo} `{project}`: {r['ids']} id change(s) (remap / split / withdrawn), "
                         f"{r['symbols']} symbol change(s)")
            lines += [f"  - {ex}" for ex in r["examples"]]
    todo = list(changed) if not genes_error else [(m["repo"], m["project"]) for m in behind]
    for repo in (SCRNASEQ, EPSEQ):
        projects = [p for r, p in todo if r == repo]
        if projects:
            lines += ["", f"To update, in {repo} (needs `psql`; 17 or newer for VFB's Chado copy, and the "
                      "source files in `.cache/`):", "```sh"]
            lines.append(f"for p in {' '.join(projects)}; do")
            lines += ["  " + c.format(p="$p") for c in UPDATE_COMMANDS[repo]]
            lines.append("done")
            lines += ["```", "Then update the projects' provenance and open a PR."]

    lines += ["", "## 2. FlyBase ids, stages and assay terms in the metadata", ""]
    n = {k: len(v) for k, v in used.items()}
    for kind, what in (("flybase", f"{n['flybase']} FlyBase ids (alleles, constructs, insertions, stocks, "
                                   "strains, pubs, driver class parts)"),
                       ("FBdv", f"{n['FBdv']} FBdv terms"), ("FBcv", f"{n['FBcv']} FBcv terms")):
        if kind not in bad:
            continue
        if not bad[kind]:
            lines.append(f"- {what}: all current.")
            continue
        lines += [f"- {what}: {len(bad[kind])} not current:", "",
                  "  | id | status | used in |", "  |---|---|---|"]
        for i, s in list(sorted(bad[kind].items()))[:SHOW]:
            lines.append(f"  | {i} | {_status_text(s)} | {', '.join(sorted(used[kind][i]))} |")
        if len(bad[kind]) > SHOW:
            lines.append(f"  | ... | {len(bad[kind]) - SHOW} more | |")
        lines.append("")
    if any(bad.values()):
        lines += ["", "Fix these in the projects' configs (or, for a driver class, find the new "
                  "`VFBexp_` class) and rebuild."]

    fb = release.lower().replace("fb", "fb_", 1)   # FB2026_04 -> fb_2026_04
    lines += [
        "", "## 3. Release checklist", "",
        "- [ ] Gene id and FlyBase id updates above merged in vfb-scRNAseq and vfb-EPseq-ontology "
        "(or none needed)",
        f"- [ ] [{GENES}](https://github.com/{GENES}) release, following `src/ontology/README-editors.md` "
        "(Release Manager notes), after replacing the FlyBase files in `src/ontology/tmp/`:",
        f"  - [ ] gene groups OBO, by hand (svn login needed): the {release} folder of "
        "https://svn.flybase.org/flybase/release_browse_lists/ -> `tmp/gene_groups.obo`, then "
        "`sh run.sh make components/gene_groups.obo`",
        f"  - [ ] `sh run.sh make fb_downloads FB_RELEASE={release}` (gene/transcript mapping, GO and "
        f"gene group files); check it prints `{fb}` (and a recent GO date)",
        "- [ ] gene-annotations GitHub release (`vYYYY-MM-DD`, the three OWL files attached)",
        "- [ ] `argo -n pipeline submit --from wftmpl/scrnaseq-publish` (the genes file and "
        "vfb-scRNAseq's dataset files)",
        "- [ ] `epseq-publish` if any EPseq project was rebuilt",
        "- [ ] after the next VFB data release: spot-check a renamed gene and a changed id on VFB",
        "", "_Opened automatically by the weekly release check (`scripts/check_flybase_release.py`)._"]
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="print the issue instead of opening it")
    ap.add_argument("--epseq", type=Path, help="local vfb-EPseq-ontology clone (default: its main on GitHub)")
    args = ap.parse_args()

    full = ug.flybase_release()
    m = re.match(r"(FB\d{4}_\d{2})", full)
    if not m:
        print("could not read the FlyBase release from flybase.org")
        _output(changed=False)
        return 1
    release = m.group(1)
    record = json.loads(RECORD.read_text()) if RECORD.exists() else {}
    if record.get("release") == release:
        print(f"FlyBase {full}: already checked on {record.get('checked_at')}; nothing to do")
        _output(changed=False)
        return 0

    print(f"FlyBase {full} (last checked: {record.get('release', 'none')})")
    maps, owls, problems = load_inputs(args.epseq)
    genes, genes_error = check_genes(maps, release)
    used = used_ids(owls)
    bad, id_problems = check_ids(used)
    problems += id_problems
    for kind, ids in bad.items():
        print(f"  {kind}: {len(used[kind])} used, {len(ids)} not current")
    for p in problems:
        print(f"  not checked: {p}")

    body = issue_body(full, release, maps, genes, genes_error, used, bad, problems)
    issue = _script("check_fbbt_release").open_issue(f"FlyBase {release}: update gene ids and annotations",
                                                     body, args.dry_run)
    print(f"  -> {issue}")
    _record(release, full, args.dry_run, issue=issue,
            gene_changes={f"{r} {p}": {"ids": v["ids"], "symbols": v["symbols"]} for (r, p), v in genes.items()},
            ids_not_current={k: sorted(v) for k, v in bad.items()},
            not_checked=problems + ([f"gene ids: {genes_error}"] if genes_error else []))
    return 0


def _record(release: str, full: str, dry_run: bool, **fields) -> None:
    """Write the release record (so the release is handled once), unless a dry run."""
    if dry_run:
        _output(changed=False)
        return
    RECORD.parent.mkdir(exist_ok=True)
    RECORD.write_text(json.dumps({"release": release, "release_text": full,
                                  "checked_at": dt.date.today().isoformat(), **fields}, indent=2) + "\n")
    _output(changed=True)


if __name__ == "__main__":
    sys.exit(main())
