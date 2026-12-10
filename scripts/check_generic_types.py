#!/usr/bin/env python
"""Check no loaded cluster is typed only as a generic cell or neuron.

A cluster that can be typed only as *cell* or *neuron* is held, not loaded with a
generic fallback (CLAUDE.md; docs/DESIGN.md *Held clusters*). This fails on any
`mapping.tsv` row that is not held and whose `fbbt_id` is one of GENERIC_TERMS.

Clusters loaded before this check was added and already published with VFBseq ids
are listed in `checks/generic_type_exceptions.json` (project, cluster_label, fbbt_id,
reason) rather than being dropped. An exception that no longer matches a generic row
is reported too, so the list stays current. Writes nothing.

Usage:
    uv run python scripts/check_generic_types.py   # exit 1 on a generic cluster
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
EXCEPTIONS = REPO_ROOT / "checks" / "generic_type_exceptions.json"

GENERIC_TERMS = {
    "FBbt:00007002": "cell",
    "FBbt:00005106": "neuron",
    "FBbt:00047095": "adult neuron",
    "FBbt:00001446": "larval neuron",
}


def generic_rows(projects_dir: Path) -> list[tuple[str, str, str]]:
    """(project, cluster_label, fbbt_id) of every loaded row typed with a generic term."""
    found = []
    for tsv in sorted(projects_dir.glob("*/mapping.tsv")):
        with tsv.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("kind") == "held":
                    continue
                if row.get("fbbt_id") in GENERIC_TERMS:
                    found.append((tsv.parent.name, row["cluster_label"], row["fbbt_id"]))
    return found


def check(projects_dir: Path, exceptions: list[dict]) -> tuple[list[str], list[str]]:
    """Return (generic rows not excepted, exceptions matching no generic row)."""
    found = generic_rows(projects_dir)
    allowed = {(e["project"], e["cluster_label"], e["fbbt_id"]) for e in exceptions}
    bad = [f"{p}: {lab!r} -> {t} {GENERIC_TERMS[t]}"
           for p, lab, t in found if (p, lab, t) not in allowed]
    stale = [f"{p}: {lab!r} -> {t}" for p, lab, t in sorted(allowed - set(found))]
    return bad, stale


def main() -> int:
    exceptions = json.loads(EXCEPTIONS.read_text()) if EXCEPTIONS.exists() else []
    bad, stale = check(REPO_ROOT / "projects", exceptions)
    for line in bad:
        print(f"  GENERIC {line}")
    for line in stale:
        print(f"  STALE EXCEPTION {line}")
    if bad:
        print("\nHold clusters typeable only as cell or neuron (set best_match to null "
              "in the type/cluster mapping JSON and re-run collate_mapping.py), or map "
              "them to a more specific term the authors or tissue support.")
    if stale:
        print(f"\nRemove the stale entries from {EXCEPTIONS.relative_to(REPO_ROOT)}.")
    if not bad and not stale:
        print(f"OK - no loaded cluster typed as {', '.join(GENERIC_TERMS.values())} "
              f"({len(exceptions)} listed exceptions).")
    return 1 if bad or stale else 0


if __name__ == "__main__":
    sys.exit(main())
