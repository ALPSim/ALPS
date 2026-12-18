"""Check the page listing in .github/scripts/website_pages.py."""

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def load_helper():
    spec = importlib.util.spec_from_file_location("website_pages", ROOT / ".github/scripts/website_pages.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_stale_patterns_are_named():
    helper = load_helper()
    page_map = {"entries": [
        {"name": "a", "sources": ["src/a/**", "src/a.h"], "pages": ["a.md"]},
        {"name": "b", "sources": ["src/gone/**"], "pages": ["b.md"]},
    ]}
    gone = helper.stale(page_map, ["src/a/x.cpp", "src/a.h"])
    assert gone == [("b", "src/gone/**")]
    assert "- b: `src/gone/**`" in helper.report([], gone)


def test_affected_entries_list_the_changed_sources():
    helper = load_helper()
    page_map = {"ignored": ["**/tests/**"], "entries": [
        {"name": "fulldiag", "sources": ["src/apps/diag/fulldiag/**", "src/apps/diag/diag.h"],
         "pages": ["ed.md", "fulldiag.md"]},
        {"name": "sparsediag", "sources": ["src/apps/diag/sparsediag/**", "src/apps/diag/diag.h"],
         "pages": ["ed.md", "sparsediag.md"]},
        {"name": "dmrg", "sources": ["src/apps/dmrg/**"], "pages": ["dmrg.md"]},
    ]}
    changed = ["src/apps/diag/fulldiag/main.C", "src/apps/diag/diag.h", "README.md",
               "src/apps/dmrg/tests/test.py"]
    found = helper.affected(page_map, changed)
    assert found == [
        ("fulldiag", ["src/apps/diag/diag.h", "src/apps/diag/fulldiag/main.C"], ["ed.md", "fulldiag.md"]),
        ("sparsediag", ["src/apps/diag/diag.h"], ["ed.md", "sparsediag.md"]),
    ]
    assert helper.affected(page_map, ["README.md", "src/apps/dmrg/tests/test.py"]) == []
    assert "No website pages" in helper.report([])
    text = helper.report(found)
    assert "3 page(s)" in text
    assert "| fulldiag | `src/apps/diag/diag.h`, `src/apps/diag/fulldiag/main.C` | [ed](" in text


class FakeGh:
    """Stands in for gh: answers reads from responses and records the writes."""

    def __init__(self, responses):
        self.responses = responses
        self.writes = []

    def __call__(self, *args, body=None):
        if "-X" in args and args[args.index("-X") + 1] in ("POST", "PATCH"):
            self.writes.append((args[args.index("-X") + 1], args[args.index("-X") + 2], body))
            return {"html_url": "https://github.com/ALPSim/alpsim.github.io/issues/9"}
        return self.responses[next(k for k in self.responses if k in args)]


def comment(body, login="github-actions[bot]"):
    return {"id": 7, "user": {"login": login}, "body": body}


def test_comment_is_added_once_then_updated():
    helper = load_helper()
    text = helper.report([("dmrg", ["src/apps/dmrg/dmrg.h"], ["dmrg.md"])])
    path = "repos/ALPSim/ALPS/issues/5/comments"

    helper.gh = FakeGh({path: [[comment("LGTM", login="someone")]]})
    assert helper.sticky_comment("ALPSim/ALPS", 5, helper.report([])) == "none"
    assert helper.gh.writes == []
    assert helper.sticky_comment("ALPSim/ALPS", 5, text) == "added"
    assert helper.gh.writes == [("POST", path, {"body": helper.MARKER + "\n" + text})]

    helper.gh = FakeGh({path: [[comment(helper.MARKER + "\n" + text)]]})
    assert helper.sticky_comment("ALPSim/ALPS", 5, text) == "unchanged"
    assert helper.sticky_comment("ALPSim/ALPS", 5, helper.report([])) == "updated"
    method, target, body = helper.gh.writes[0]
    assert (method, target) == ("PATCH", "repos/ALPSim/ALPS/issues/comments/7")
    assert "No website pages" in body["body"]


def test_site_issue_is_opened_once_per_pr():
    helper = load_helper()
    text = helper.report([("dmrg", ["src/apps/dmrg/dmrg.h"], ["dmrg.md"])], for_site=True)
    assert "The PR changes files" in text and "once this PR is merged" not in text
    assert "| Area | Changed in ALPS | Pages |" in text

    helper.gh = FakeGh({"search/issues": {"items": [{"title": "ALPS #50: check the website pages"}]},
                        "repos/ALPSim/ALPS/pulls/5": {"title": "dmrg: a fix"}})
    assert helper.site_issue("ALPSim/ALPS", 5, text) == "https://github.com/ALPSim/alpsim.github.io/issues/9"
    method, target, body = helper.gh.writes[0]
    assert (method, target) == ("POST", "repos/ALPSim/alpsim.github.io/issues")
    assert body["title"] == "ALPS #5: check the website pages"
    assert body["body"].startswith("ALPSim/ALPS#5 (dmrg: a fix) was merged")

    helper.gh = FakeGh({"search/issues": {"items": [{"title": "ALPS #5: check the website pages"}]}})
    assert helper.site_issue("ALPSim/ALPS", 5, text) is None
    assert helper.gh.writes == []
