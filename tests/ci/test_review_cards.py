"""Check how .github/scripts/review_cards.py removes reviewer cards."""

import importlib.util
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]


def load_helper():
    spec = importlib.util.spec_from_file_location("review_cards", ROOT / ".github/scripts/review_cards.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def failing_gh(stdout, stderr):
    def run(args, **kwargs):
        return subprocess.CompletedProcess(args, 1, stdout, stderr)
    return run


def test_a_card_another_run_removed_is_skipped(monkeypatch, capsys):
    # What gh prints when the item no longer exists, as in the run for #568.
    helper = load_helper()
    monkeypatch.setattr(helper.subprocess, "run", failing_gh(
        '{"data":{"deleteProjectV2Item":null},"errors":[{"type":"NOT_FOUND",'
        '"message":"Could not resolve to a node with the global id of \'PVTI_x\'"}]}',
        "gh: Could not resolve to a node with the global id of 'PVTI_x'\n"))
    helper.remove({"id": "PVT_p"}, {"id": "PVTI_x"}, "a card (PR merged)")
    assert "already removed" in capsys.readouterr().out


def test_other_failures_still_stop_the_run(monkeypatch, capsys):
    helper = load_helper()
    monkeypatch.setattr(helper.subprocess, "run", failing_gh(
        '{"errors":[{"type":"FORBIDDEN","message":"Resource not accessible by integration"}]}',
        "gh: Resource not accessible by integration\n"))
    with pytest.raises(subprocess.CalledProcessError):
        helper.remove({"id": "PVT_p"}, {"id": "PVTI_x"}, "a card (PR merged)")
    assert "Resource not accessible" in capsys.readouterr().err
