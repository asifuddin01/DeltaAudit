"""Phase 10: no hand-typed numbers, committed text equals rendered text, prose guarded by claims."""

import copy
import hashlib
import re

import pytest
from conftest import ROOT  # noqa: E402

from deltaaudit.manifest import code_hash
from deltaaudit.report.render import (
    MARKS,
    OUTPUTS,
    check_claims,
    context,
    render_all,
    stray_numbers,
)

TEMPLATES = ["writeup", "site_post", "readme_results", "project_details"]


@pytest.mark.parametrize("name", TEMPLATES)
def test_templates_have_no_hand_typed_numbers(name):
    assert stray_numbers((ROOT / f"reports/{name}_template.md").read_text()) == []


def test_readme_outside_results_block_has_no_numbers():
    text = (ROOT / "README.md").read_text()
    assert stray_numbers(text.split(MARKS[0])[0] + text.split(MARKS[1])[1]) == []


def test_stray_numbers_catches_typed_results():
    text = "M2 scores 0.41 on K562 in 2025, n = {d[n]}, see `x 3`"
    assert stray_numbers(text) == ["0.41"]
    assert stray_numbers("95% of 406") == ["95%", "406"]


def test_committed_reports_match_results_summary():
    for name, text in render_all(ROOT).items():
        assert (ROOT / OUTPUTS[name]).read_text() == text, f"run `make report` ({name})"


def test_missing_key_fails_the_render():
    template = "{c[C9][obs]}"
    with pytest.raises(KeyError):
        template.format(**context(ROOT))


def test_changed_result_fails_the_render():
    k = copy.deepcopy(context(ROOT))
    k["c"]["C3"] |= {"obs": 0.5, "p_holm": 0.001}
    with pytest.raises(ValueError, match="C3 null"):
        check_claims(k)


def test_frozen_artefacts_still_match_preregistration():
    text = (ROOT / "reports/preregistration.md").read_text()
    rows = re.findall(r"^\| `([^`]+)` \| `([0-9a-f]{64})` \|", text, re.M)
    assert len(rows) > 10
    for path, sha in rows:
        if (ROOT / path).exists():  # data/processed is not committed
            got = hashlib.sha256((ROOT / path).read_bytes()).hexdigest()
            assert got == sha, path


def test_code_hash_ignores_report(monkeypatch, tmp_path):
    import deltaaudit.manifest as m

    for rel in ("report/x.py", "eval/y.py"):
        (tmp_path / rel).parent.mkdir()
        (tmp_path / rel).write_text("1")
    monkeypatch.setattr(m, "__file__", str(tmp_path / "manifest.py"))
    a = code_hash()
    (tmp_path / "report/x.py").write_text("2")
    assert code_hash() == a
    (tmp_path / "eval/y.py").write_text("2")
    assert code_hash() != a


def test_project_page_template_has_no_hand_typed_numbers():
    html = (ROOT / "reports/project_page_template.html").read_text()
    body = html.split("<article")[1].split("<!-- references -->")[0]
    text = re.sub(r"<code>.*?</code>|<[^>]+>|&[a-z]+;", " ", body, flags=re.S)
    assert stray_numbers(text) == []


def test_project_page_is_self_contained():
    page = ROOT / "reports/project_page"
    html = (page / "index.html").read_text()
    images = re.findall(r'<img src="([^"]+)" alt="([^"]+)"', html)
    assert len(images) >= 3 and all((page / src).exists() for src, _ in images)
    assert "{" not in re.sub(r"<style>.*?</style>", "", html, flags=re.S)
