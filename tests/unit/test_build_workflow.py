"""The workflow that builds the executables (.github/workflows/build.yml) and the plan of which
platforms it builds (scripts/dev/ci_matrix.py).  The workflow cannot be run here; these tests read it
for the rules that matter for what it does with the repository's token and with the runners' minutes."""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/dev"))
import ci_matrix  # noqa: E402
import release_notes  # noqa: E402

yaml = pytest.importorskip("yaml")


@pytest.fixture(scope="module")
def workflow():
    return yaml.safe_load((ROOT / ".github/workflows/build.yml").read_text(encoding="utf-8"))


# ---- the plan -----------------------------------------------------------------------------------

def platforms(plan):
    return [entry["platform"] for entry in plan["include"]]


def test_a_draft_release_builds_the_four_folders():
    for apple in (False, True):
        assert platforms(ci_matrix.matrix(True, apple)) == ["applesilicon", "linux_x86_64", "linux_arm64", "windows_x86_64"]


def test_the_artifact_mode_builds_three_folders_and_the_mac_one_only_when_asked():
    assert platforms(ci_matrix.matrix(False, False)) == ["linux_x86_64", "linux_arm64", "windows_x86_64"]
    assert platforms(ci_matrix.matrix(False, True)) == ["applesilicon", "linux_x86_64", "linux_arm64", "windows_x86_64"]


def test_the_plan_agrees_with_the_names_of_the_release_files():
    assert [e["platform"] for e in ci_matrix.PLATFORMS] == [p for p, *_ in release_notes.PLATFORMS]
    for entry, (platform, suffix, has_lgpl, _) in zip(ci_matrix.PLATFORMS, release_notes.PLATFORMS):
        assert entry["archive"] == suffix, platform
        assert (entry["lgpl"] != "none") == has_lgpl, platform
    # the notes say the Mac folder was tried on macOS 15, which is the runner
    (mac,) = [e for e in ci_matrix.PLATFORMS if e["platform"] == "applesilicon"]
    assert mac["os"] == "macos-15" and mac["arch"] == "arm64"


def test_every_platform_has_a_size_limit_for_its_one_file_and_the_build_checks_it(workflow):
    for entry in ci_matrix.matrix(True, True)["include"]:
        assert isinstance(entry.get("max_mb"), int) and entry["max_mb"] > 0, entry["platform"]
    (check,) = [s for j, s in steps_of(workflow) if j == "build" and "check_left_out.py" in str(s.get("run", ""))]
    assert '--max-mb "${{ matrix.max_mb }}"' in check["run"]


def test_the_plan_command_writes_the_matrix_for_github_output(tmp_path, monkeypatch, capsys):
    out = tmp_path / "output"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    assert ci_matrix.main(["--draft", "false", "--applesilicon", "false"]) == 0
    line = out.read_text(encoding="utf-8")
    assert line.startswith("matrix=") and line.count("\n") == 1
    assert platforms(json.loads(line[len("matrix="):])) == ["linux_x86_64", "linux_arm64", "windows_x86_64"]
    assert capsys.readouterr().out == line
    with pytest.raises(SystemExit):
        ci_matrix.main(["--draft", "yes", "--applesilicon", "false"])


# ---- the workflow -------------------------------------------------------------------------------

def steps_of(workflow):
    for job_name, job in workflow["jobs"].items():
        for step in job["steps"]:
            yield job_name, step


def test_no_checkout_leaves_the_token_in_the_clone(workflow):
    checkouts = [(j, s) for j, s in steps_of(workflow) if str(s.get("uses", "")).startswith("actions/checkout")]
    assert [j for j, _ in checkouts] == ["plan", "prepare", "build", "finalize"]
    for job, step in checkouts:
        assert step.get("with", {}).get("persist-credentials") is False, job


def test_the_token_goes_only_to_the_steps_that_call_the_release_api(workflow):
    for job_name, job in workflow["jobs"].items():
        assert "GH_TOKEN" not in job.get("env", {}) and "GITHUB_TOKEN" not in job.get("env", {}), job_name
    for job_name, step in steps_of(workflow):
        has_token = "GH_TOKEN" in step.get("env", {})
        calls_api = "release_assets.py" in step.get("run", "")
        assert has_token == calls_api, "%s / %s" % (job_name, step.get("name"))


def test_the_write_permission_is_only_on_the_jobs_that_put_things_in_the_draft(workflow):
    assert workflow["permissions"] == {"contents": "read"}
    writers = [name for name, job in workflow["jobs"].items() if job.get("permissions", {}).get("contents") == "write"]
    assert writers == ["prepare", "build", "finalize"]
    assert workflow["jobs"]["plan"]["permissions"] == {"contents": "read"}


def test_the_build_takes_its_platforms_from_the_plan(workflow):
    build = workflow["jobs"]["build"]
    assert build["strategy"]["matrix"] == "${{ fromJSON(needs.plan.outputs.matrix) }}"
    assert "plan" in build["needs"] and "prepare" in build["needs"]
    assert "needs.plan.result == 'success'" in build["if"]
    (plan_step,) = [s for s in workflow["jobs"]["plan"]["steps"] if s.get("id") == "matrix"]
    assert "ci_matrix.py" in plan_step["run"]
    assert workflow["jobs"]["plan"]["outputs"]["matrix"] == "${{ steps.matrix.outputs.matrix }}"


def test_the_applesilicon_input_is_a_boolean_that_is_off_by_default(workflow):
    inputs = workflow[True]["workflow_dispatch"]["inputs"]       # YAML reads the key `on` as True
    assert inputs["applesilicon"]["type"] == "boolean" and inputs["applesilicon"]["default"] is False
    assert inputs["draft_release"]["type"] == "boolean" and inputs["draft_release"]["default"] is False
