"""Check how .github/scripts/review_cards.py changes cards that may be gone."""

import importlib.util
import json
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
PROJECT = {"id": "PVT_p"}
CHANGES = {
    "remove": lambda helper: helper.remove(PROJECT, {"id": "CARD"}, "a card (PR merged)"),
    "field": lambda helper: helper.set_field(PROJECT, "CARD", "FIELD", {"text": "x"}),
    "title": lambda helper: helper.set_title("CARD", "ALPS #1 x"),
}


def load_helper():
    spec = importlib.util.spec_from_file_location("review_cards", ROOT / ".github/scripts/review_cards.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fail_with(monkeypatch, helper, kind, message):
    def run(args, **kwargs):
        stdout = json.dumps({"errors": [{"type": kind, "message": message}]})
        return subprocess.CompletedProcess(args, 1, stdout, f"gh: {message}\n")
    monkeypatch.setattr(helper.subprocess, "run", run)


@pytest.mark.parametrize("change", CHANGES.values(), ids=CHANGES)
def test_a_card_another_run_removed_is_skipped(monkeypatch, capsys, change):
    # What gh prints when the card no longer exists, as in the run for #568.
    helper = load_helper()
    fail_with(monkeypatch, helper, "NOT_FOUND", "Could not resolve to a node with the global id of 'CARD'")
    change(helper)
    assert "already removed" in capsys.readouterr().out


@pytest.mark.parametrize("kind, message", [
    ("FORBIDDEN", "Resource not accessible by integration"),
    ("NOT_FOUND", "Could not resolve to a node with the global id of 'FIELD'"),
])
def test_other_failures_still_stop_the_run(monkeypatch, capsys, kind, message):
    helper = load_helper()
    fail_with(monkeypatch, helper, kind, message)
    with pytest.raises(subprocess.CalledProcessError):
        CHANGES["field"](helper)
    assert message in capsys.readouterr().err
