"""expand_type_mappings: type-level mappings copied per cluster. Offline."""

import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location(
        "expand_type_mappings", REPO / "scripts" / "expand_type_mappings.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_expand_copies_per_cluster_and_keeps_manual_edits(tmp_path):
    proj, tdir = tmp_path / "p", tmp_path / "types"
    (proj / "mapping").mkdir(parents=True)
    tdir.mkdir()
    (proj / "cell_type_annotations.json").write_text(json.dumps({"annotations": [
        {"label": "wing_hemocyte", "type": "hemocyte"},
        {"label": "leg_hemocyte", "type": "hemocyte"},
        {"label": "leg_glia", "type": "glia"},
        {"label": "leg_unannotated", "type": "unannotated", "unannotated": True},
    ]}))
    (tdir / "hemocyte.fbbt_mapping.json").write_text(json.dumps({"cluster_label": "hemocyte", "x": 1}))
    (tdir / "glia.fbbt_mapping.json").write_text(json.dumps(
        {"cluster_label": "glia", "manual_edit": {"by": "curator", "reason": "type edit"}}))
    (proj / "mapping" / "leg_hemocyte.fbbt_mapping.json").write_text(
        json.dumps({"cluster_label": "leg_hemocyte", "manual_edit": {"by": "curator"}}))
    (proj / "mapping" / "old_label.fbbt_mapping.json").write_text("{}")
    n, kept, missing = _mod().expand(proj, tdir)
    assert n == 2 and kept == ["leg_hemocyte"] and missing == []
    # a type-level curator edit travels with the copy (and is shown in mapping.tsv)
    assert json.loads((proj / "mapping" / "leg_glia.fbbt_mapping.json").read_text())["manual_edit"] == \
        {"by": "curator", "reason": "type edit"}
    assert json.loads((proj / "mapping" / "wing_hemocyte.fbbt_mapping.json").read_text()) == \
        {"cluster_label": "wing_hemocyte", "x": 1}
    assert "manual_edit" in json.loads((proj / "mapping" / "leg_hemocyte.fbbt_mapping.json").read_text())
    assert not (proj / "mapping" / "old_label.fbbt_mapping.json").exists()


def test_type_dirs_from_one_or_several_projects(tmp_path):
    mod = _mod()
    (tmp_path / "p" / "type_mapping").mkdir(parents=True)
    tm = lambda d: tmp_path / d / "type_mapping"  # noqa: E731
    assert mod._type_dirs(tmp_path, "p", {"from": "a"}) == [tm("p"), tm("a")]
    assert mod._type_dirs(tmp_path, "p", {"from": ["a", "b"]}) == [tm("p"), tm("a"), tm("b")]
    assert mod._type_dirs(tmp_path, "q", {"from": ["a", "b"]}) == [tm("a"), tm("b")]
    assert mod._type_dirs(tmp_path, "q", {}) == [tm("q")]
