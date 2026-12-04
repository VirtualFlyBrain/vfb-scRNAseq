"""Check that the FlyBase, FBdv and FBcv ids our metadata files use are still current.

Used by ``scripts/check_flybase_release.py`` when FlyBase makes a new release. The ids are
read from the built metadata OWL files (this repo's and vfb-EPseq-ontology's), so every id
a Sample, Dataset or driver class uses is covered, whichever config field it came from:

- FlyBase ids (``http://flybase.org/reports/FB..``: FBal, FBco, FBrf, FBsn, FBst, FBti,
  FBtp ...), plus the FBtp / FBti / FBco ids that make up a ``VFBexp_`` driver class id;
- FBdv and FBcv terms (``http://purl.obolibrary.org/obo/FBdv_..`` / ``FBcv_..``).

FlyBase ids are looked up in FlyBase Chado (features, pubs, stocks and strains); FBdv and
FBcv terms in the ontologies' current releases.
"""

from __future__ import annotations

import re
import subprocess
import urllib.request
from collections import defaultdict

from vfb_scrnaseq.chado import psql as _psql  # VFB's Chado copy first, FlyBase's as fallback

FLYBASE_IRI = re.compile(r"flybase\.org/reports/(FB[a-z]{2}\d{7,})")
VFBEXP = re.compile(r"VFBexp_((?:FB[a-z]{2}\d{7})+)")
VFBEXP_PART = re.compile(r"FB[a-z]{2}\d{7}")
OBO_IRI = re.compile(r"purl\.obolibrary\.org/obo/(FBdv|FBcv)_(\d{7,8})")

OBO_URLS = {
    "FBdv": "http://purl.obolibrary.org/obo/fbdv/fbdv-simple.obo",
    "FBcv": "http://purl.obolibrary.org/obo/fbcv/fbcv-simple.obo",
}

# One row per id that FlyBase knows: (id, kind, 't'/'f' obsolete) for the id's own record, and
# (id, 'replaced', current id) for each current feature that holds the id as a secondary id.
STATUS_QUERY = """
with ids as (select unnest(string_to_array('{ids}', ',')) u)
select u, 'feature', f.is_obsolete::text from ids join feature f on f.uniquename = ids.u
union all select u, 'pub', p.is_obsolete::text from ids join pub p on p.uniquename = ids.u
union all select u, 'stock', s.is_obsolete::text from ids join stock s on s.uniquename = ids.u
union all select u, 'strain', s.is_obsolete::text from ids join strain s on s.uniquename = ids.u
union all select distinct ids.u, 'replaced', f.uniquename from ids
  join dbxref d on d.accession = ids.u
  join db on db.db_id = d.db_id and db.name = 'FlyBase'
  join feature_dbxref fd on fd.dbxref_id = d.dbxref_id and not fd.is_current
  join feature f on f.feature_id = fd.feature_id and not f.is_obsolete and f.uniquename <> ids.u;
"""


def referenced_ids(text: str) -> dict[str, set[str]]:
    """{'flybase': {FlyBase ids}, 'FBdv': {curies}, 'FBcv': {curies}} used in an OWL file's text."""
    found: dict[str, set[str]] = {"flybase": set(), "FBdv": set(), "FBcv": set()}
    found["flybase"].update(FLYBASE_IRI.findall(text))
    for compound in VFBEXP.findall(text):
        found["flybase"].update(VFBEXP_PART.findall(compound))
    for prefix, local in OBO_IRI.findall(text):
        found[prefix].add(f"{prefix}:{local}")
    return found


def classify_rows(ids: list[str], rows: list[tuple[str, str, str]]) -> dict[str, dict]:
    """Status of each id from STATUS_QUERY rows: current, replaced (by `replaced_by`),
    obsolete (with no replacement) or missing (FlyBase has no record of it)."""
    own: dict[str, list[bool]] = defaultdict(list)
    replaced: dict[str, set[str]] = defaultdict(set)
    for u, kind, value in rows:
        if kind == "replaced":
            replaced[u].add(value)
        else:
            own[u].append(value in ("t", "true"))
    out = {}
    for u in ids:
        if own[u] and not all(own[u]):
            out[u] = {"status": "current"}
        elif replaced[u]:
            out[u] = {"status": "replaced", "replaced_by": sorted(replaced[u])}
        else:
            out[u] = {"status": "obsolete" if own[u] else "missing"}
    return out


def chado_status(ids: list[str]) -> dict[str, dict]:
    """classify_rows for FlyBase ids, from FlyBase Chado."""
    ids = sorted(set(ids))
    rows = []
    for i in range(0, len(ids), 2000):
        out = subprocess.run(_psql() + ["-c", STATUS_QUERY.format(ids=",".join(ids[i:i + 2000]))],
                             capture_output=True, text=True, check=True).stdout
        rows += [tuple(line.split("\t")) for line in out.splitlines() if line]
    return classify_rows(ids, rows)


def parse_obo(text: str) -> dict[str, dict]:
    """{id: {label, is_obsolete, replaced_by, consider}} for every [Term] in an OBO file."""
    terms = {}
    for block in text.split("\n[Term]\n")[1:]:
        block = block.split("\n[", 1)[0]
        tid = re.search(r"^id: (\S+)", block, re.M)
        if not tid:
            continue
        name = re.search(r"^name: (.*)$", block, re.M)
        terms[tid.group(1)] = {
            "label": name.group(1) if name else "",
            "is_obsolete": bool(re.search(r"^is_obsolete: true", block, re.M)),
            "replaced_by": re.findall(r"^replaced_by: (\S+)", block, re.M),
            "consider": re.findall(r"^consider: (\S+)", block, re.M),
        }
    return terms


def obo_terms(prefix: str) -> dict[str, dict]:
    """parse_obo of the current FBdv or FBcv release."""
    req = urllib.request.Request(OBO_URLS[prefix], headers={"User-Agent": "vfb-scrnaseq/0.0"})
    with urllib.request.urlopen(req, timeout=300) as r:  # noqa: S310
        return parse_obo(r.read().decode("utf-8"))


def term_status(curies: list[str], terms: dict[str, dict]) -> dict[str, dict]:
    """Status of each term: current, replaced (replaced_by), obsolete (consider) or missing."""
    out = {}
    for c in sorted(set(curies)):
        t = terms.get(c)
        if t is None:
            out[c] = {"status": "missing"}
        elif not t["is_obsolete"]:
            out[c] = {"status": "current"}
        elif t["replaced_by"]:
            out[c] = {"status": "replaced", "replaced_by": t["replaced_by"]}
        else:
            out[c] = {"status": "obsolete", "consider": t["consider"]}
    return out
