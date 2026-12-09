"""Regression checks for interrupted probes and saved-output provenance."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/dev"))
import probe_restraints_survey as survey


@pytest.fixture
def launcher(monkeypatch):
    calls = []

    def run(directory, name, **kwargs):
        assert kwargs == dict(flags=("-t1",), mem="2g", timeout=240)
        calls.append(directory)
        # Synthetic probe output; no deposited data or SHELXL output fixture.
        if directory.name == "missing":
            body = "\n".join(" ** %s **" % e for e in survey.EXPECTED_INPUT_ERRORS["missing"]) + "\n"
            res = ""
        else:
            body = " wR2 = 0.1, GooF = S = 1.0, Restrained GooF = 1.0 for all data\n"
            res = "REM 55 parameters refined using 1 restraints\n"
        footer = " t finished at 12:00:00 Total elapsed time: 0.00 secs\n"
        (directory / "t.lst").write_text(body + footer)
        (directory / "t.res").write_text(res)
        return subprocess.CompletedProcess([], 0, body + footer, "")

    monkeypatch.setattr(survey.shelxl, "run", run)
    return calls


def test_complete_output_is_reused(tmp_path, launcher):
    first = survey.run_one(tmp_path, "dfix", "input", "reflections")
    assert survey.run_one(tmp_path, "dfix", "input", "reflections", True) == first
    assert len(launcher) == 1
    record = json.loads((tmp_path / "dfix/complete.json").read_text())
    assert record["returncode"] == 0
    assert record["outcome"] == "refinement"


def test_input_rejection_is_a_separate_reusable_observation(tmp_path, launcher):
    row = survey.run_one(tmp_path, "missing", "input", "reflections")
    assert row["outcome"] == "input_error"
    assert row["goof"] is None
    survey.run_one(tmp_path, "missing", "input", "reflections", True)
    assert len(launcher) == 1


@pytest.mark.parametrize("damage", [*survey.CACHE_FILES, "missing_marker", "truncated_marker",
                                    "returncode", "status", "outcome", "expected_errors"])
def test_damaged_cache_is_rejected(tmp_path, launcher, damage):
    survey.run_one(tmp_path, "dfix", "input", "reflections")
    directory = tmp_path / "dfix"
    marker = directory / "complete.json"
    if damage in survey.CACHE_FILES:
        with (directory / damage).open("a") as stream:
            stream.write("corruption")
    elif damage == "missing_marker":
        marker.unlink()
    elif damage == "truncated_marker":
        marker.write_text('{"schema":')
    else:
        record = json.loads(marker.read_text())
        record[damage] = {"returncode": 1, "status": "running", "outcome": "input_error",
                          "expected_errors": ["different error"]}[damage]
        marker.write_text(json.dumps(record))
    survey.run_one(tmp_path, "dfix", "input", "reflections", True)
    assert len(launcher) == 2
    assert survey.reusable(directory, "input", "reflections", ())


def test_interruption_between_input_write_and_output_removal(tmp_path, launcher, monkeypatch):
    survey.run_one(tmp_path, "dfix", "old input", "reflections")
    directory = tmp_path / "dfix"
    write_text = Path.write_text

    def interrupted_write(path, *args, **kwargs):
        if path == directory / "t.hkl":
            raise KeyboardInterrupt
        return write_text(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "write_text", interrupted_write)
        with pytest.raises(KeyboardInterrupt):
            survey.run_one(tmp_path, "dfix", "new input", "reflections", True)
    assert (directory / "t.ins").read_text() == "new input"
    assert (directory / "stdout.txt").exists()  # The old output really survived.
    assert not (directory / "complete.json").exists()
    survey.run_one(tmp_path, "dfix", "new input", "reflections", True)
    assert len(launcher) == 2


@pytest.mark.parametrize("failure", ["nonzero", "exception", "unfinished", "unexpected_error"])
def test_failed_execution_cannot_be_reused(tmp_path, launcher, monkeypatch, failure):
    good_run = survey.shelxl.run

    def failed_run(directory, name, **kwargs):
        if failure == "exception":
            raise subprocess.TimeoutExpired("shelxl", 240)
        result = good_run(directory, name, **kwargs)
        if failure == "nonzero":
            result.returncode = 1
        elif failure == "unfinished":
            (directory / "stdout.txt").unlink(missing_ok=True)
            result.stdout = "interrupted"
        else:
            (directory / "t.res").write_text("")
            (directory / "t.lst").write_text(" ** Unexpected failure **\n" + result.stdout.splitlines()[-1])
        return result

    with monkeypatch.context() as patch:
        patch.setattr(survey.shelxl, "run", failed_run)
        with pytest.raises((RuntimeError, subprocess.TimeoutExpired)):
            survey.run_one(tmp_path, "dfix", "input", "reflections")
    assert not (tmp_path / "dfix/complete.json").exists()
    survey.run_one(tmp_path, "dfix", "input", "reflections", True)
    assert survey.reusable(tmp_path / "dfix", "input", "reflections", ())
