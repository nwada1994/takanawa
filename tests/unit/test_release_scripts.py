"""The helpers of the release workflow (scripts/dev/release_notes.py and release_assets.py):
the names of the files, the checksums, the text, and the calls to the GitHub API made against a
small local server that stands in for it (no network, no token)."""
import hashlib
import json
import re
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import release_assets  # noqa: E402
import release_notes  # noqa: E402

VERSION = "0.1.0"


# ---- release_notes ------------------------------------------------------------------------------

def test_the_names_of_the_files_of_a_release():
    names = release_notes.asset_names(VERSION)
    assert names == [
        "takanawa-0.1.0-applesilicon.tar.gz", "takanawa-0.1.0-applesilicon-lgpl-sources.tar.gz",
        "takanawa-0.1.0-linux_x86_64.tar.gz", "takanawa-0.1.0-linux_x86_64-lgpl-sources.tar.gz",
        "takanawa-0.1.0-linux_arm64.tar.gz",
        "takanawa-0.1.0-windows_x86_64.zip",
        "SHA256SUMS.txt"]


def test_the_notes_name_every_archive_and_leave_no_placeholder():
    text = release_notes.notes(VERSION, {"applesilicon": "11.0", "linux_x86_64": "2.17", "linux_arm64": "2.17"})
    for platform, *_ in release_notes.PLATFORMS:
        assert release_notes.archive_name(VERSION, platform) in text
    assert "macOS on Apple Silicon (arm64), macOS 11.0 or later" in text
    assert "Linux x86_64, glibc 2.17 or later" in text
    assert "Windows x86_64 |" in text            # no floor is stated for Windows
    assert not re.search(r"@[A-Z]+@", text)
    assert "takanawa-0.1.0-<platform>-lgpl-sources.tar.gz" in text
    # the points of the owner's list: unsigned, the quarantine command, SmartScreen, the redistributable, BSD, SHELX
    for needle in ("xattr -d com.apple.quarantine takanawa", "SmartScreen", "Visual C++ Redistributable", "BSD 3-Clause",
                   "not affiliated with", "SHA256SUMS.txt", "Each archive has one file in it", "%LOCALAPPDATA%\\takanawa",
                   "releases/download/v0.1.0/takanawa-0.1.0-applesilicon.tar.gz"):
        assert needle in text


def test_the_notes_without_floors_state_none():
    text = release_notes.notes(VERSION)
    assert "or later" not in text
    assert not re.search(r"@[A-Z]+@", text)


def test_the_text_while_building_says_not_to_publish():
    text = release_notes.notes(VERSION, building=True)
    assert "0.1.0" in text and "not complete" in text and not re.search(r"@[A-Z]+@", text)


def test_the_notes_command_checks_the_floor_option(tmp_path):
    out = tmp_path / "notes.md"
    release_notes.main(["notes", VERSION, "--floor", "applesilicon=11.0", "--output", str(out)])
    assert "macOS 11.0 or later" in out.read_text(encoding="utf-8")
    with pytest.raises(SystemExit):
        release_notes.main(["notes", VERSION, "--floor", "windows_x86_64=10"])
    with pytest.raises(SystemExit):
        release_notes.main(["notes", VERSION, "--floor", "applesilicon="])


def make_release_files(directory, skip=()):
    for name in release_notes.checked_files(VERSION):
        if name not in skip:
            (directory / name).write_bytes(name.encode() * 3)


def test_the_checksums_are_in_the_form_of_sha256sum(tmp_path):
    make_release_files(tmp_path)
    lines = release_notes.write_checksums(VERSION, tmp_path)
    written = (tmp_path / "SHA256SUMS.txt").read_text(encoding="ascii")
    assert "".join(lines) == written
    assert len(lines) == 6                       # the archives and the LGPL sources of the three platforms that have them
    for line in lines:
        digest, two_blanks, name = line.rstrip("\n").partition("  ")
        assert two_blanks and digest == hashlib.sha256((tmp_path / name).read_bytes()).hexdigest()
    assert [line.split("  ")[1].strip() for line in lines] == sorted(release_notes.checked_files(VERSION))
    assert "\r" not in written


def test_the_checksums_stop_when_a_file_is_missing(tmp_path):
    make_release_files(tmp_path, skip=("takanawa-0.1.0-windows_x86_64.zip",))
    with pytest.raises(SystemExit, match="windows_x86_64.zip"):
        release_notes.write_checksums(VERSION, tmp_path)


# ---- release_assets -----------------------------------------------------------------------------

class FakeGitHub(BaseHTTPRequestHandler):
    """Just enough of the REST API of releases: lists, creation, deletion, assets, upload, download."""

    state = None

    def log_message(self, *args):
        pass

    def reply(self, status, payload=None, raw=None):
        body = raw if raw is not None else (json.dumps(payload).encode() if payload is not None else b"")
        self.send_response(status)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def release_json(self, release):
        return dict(release, upload_url=self.state["base"] + "/uploads/%d/assets{?name,label}" % release["id"])

    def asset_json(self, asset):
        return {k: asset[k] for k in ("id", "name", "size", "state")}

    def body(self):
        return self.rfile.read(int(self.headers.get("Content-Length") or 0))

    def authorised(self):
        if self.headers.get("Authorization") != "Bearer secret-token":
            self.reply(401, {"message": "bad credentials"})
            return False
        self.state["authorisations"].append(self.path)
        return True

    def route(self, method):
        state = self.state
        path, _, query = self.path.partition("?")
        if not self.authorised():
            return
        repo = "/repos/owner/name/"
        page = int(re.search(r"(?:^|&)page=(\d+)", query).group(1)) if "&page=" in "&" + query else 1
        if path.startswith("/uploads/") and method == "POST":
            release_id = int(path.split("/")[2])
            name = re.search(r"name=([^&]+)", query).group(1)
            data = self.body()
            if state["fail_uploads"] > 0:
                state["fail_uploads"] -= 1
                return self.reply(502, {"message": "bad gateway"})
            asset = {"id": state["next_id"], "name": name, "size": len(data), "state": "uploaded", "data": data,
                     "release": release_id}
            state["next_id"] += 1
            state["assets"].append(asset)
            return self.reply(201, self.asset_json(asset))
        if not path.startswith(repo):
            return self.reply(404, {"message": "not found " + path})
        rest = path[len(repo):]
        if rest == "releases" and method == "GET":
            items = [self.release_json(r) for r in state["releases"]]
            return self.reply(200, items[(page - 1) * 100: page * 100])
        if rest == "releases" and method == "POST":
            made = json.loads(self.body())
            state["create_posts"] += 1
            mode = state["create_failures"].pop(0) if state["create_failures"] else None
            if mode == "reject":                       # a 5xx answer, and nothing made
                return self.reply(502, {"message": "bad gateway"})
            if mode == "refuse":
                return self.reply(422, {"message": "validation failed"})
            release = dict(made, id=state["next_id"], html_url="https://example.invalid/r/%d" % state["next_id"])
            state["next_id"] += 1
            state["releases"].append(release)
            if mode == "lose":                         # made, and the answer is a 5xx
                return self.reply(502, {"message": "bad gateway"})
            return self.reply(201, self.release_json(release))
        m = re.fullmatch(r"releases/(\d+)", rest)
        if m:
            release = next((r for r in state["releases"] if r["id"] == int(m.group(1))), None)
            if release is None:
                return self.reply(404, {"message": "no release"})
            if method == "GET":
                return self.reply(200, self.release_json(release))
            if method == "DELETE":
                state["releases"].remove(release)
                state["assets"] = [a for a in state["assets"] if a["release"] != release["id"]]
                return self.reply(204)
            if method == "PATCH":
                payload = json.loads(self.body())
                state["patches"] += 1
                release.update(payload)
                # what GitHub does: a draft edited without a tag gets the tag `untagged-<hash>`; "untag_patches"
                # makes the next edits do that even with a tag
                if release["draft"] and ("tag_name" not in payload or state["untag_patches"] > 0):
                    state["untag_patches"] = max(state["untag_patches"] - 1, 0)
                    release["tag_name"] = "untagged-0123456789abcdef"
                return self.reply(200, self.release_json(release))
        m = re.fullmatch(r"releases/(\d+)/assets", rest)
        if m and method == "GET":
            items = [self.asset_json(a) for a in state["assets"] if a["release"] == int(m.group(1))]
            return self.reply(200, items[(page - 1) * 100: page * 100])
        m = re.fullmatch(r"releases/assets/(\d+)", rest)
        if m:
            asset = next((a for a in state["assets"] if a["id"] == int(m.group(1))), None)
            if asset is None:
                return self.reply(404, {"message": "no asset"})
            if method == "DELETE":
                state["assets"].remove(asset)
                return self.reply(204)
            if method == "GET" and "octet-stream" in self.headers.get("Accept", ""):
                if state["fail_downloads"] > 0:
                    state["fail_downloads"] -= 1
                    return self.reply(502, {"message": "bad gateway"})
                return self.reply(200, raw=asset["data"])
        if rest.startswith("git/matching-refs/tags/") and method == "GET":
            return self.reply(200, [{"ref": "refs/tags/" + t} for t in state["tags"]])
        return self.reply(404, {"message": "not found %s %s" % (method, path)})

    def do_GET(self):
        self.route("GET")

    def do_POST(self):
        self.route("POST")

    def do_DELETE(self):
        self.route("DELETE")

    def do_PATCH(self):
        self.route("PATCH")


@pytest.fixture
def github(monkeypatch):
    state = {"releases": [], "assets": [], "next_id": 100, "tags": [], "fail_uploads": 0, "authorisations": [],
             "untag_patches": 0, "create_failures": [], "create_posts": 0, "fail_downloads": 0, "patches": 0}
    FakeGitHub.state = state
    server = ThreadingHTTPServer(("127.0.0.1", 0), FakeGitHub)
    state["base"] = "http://127.0.0.1:%d" % server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    monkeypatch.setenv("GITHUB_API_URL", state["base"])
    monkeypatch.setenv("GITHUB_REPOSITORY", "owner/name")
    monkeypatch.setenv("GH_TOKEN", "secret-token")
    monkeypatch.setattr(release_assets.time, "sleep", lambda seconds: None)
    yield state
    server.shutdown()
    server.server_close()


def existing(tag, draft, release_id, name=None):
    return {"id": release_id, "tag_name": tag, "draft": draft, "name": name or "",
            "html_url": "https://example.invalid/%d" % release_id}


def test_begin_makes_a_draft_at_the_commit(github, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    (made,) = github["releases"]
    assert made["id"] == release_id
    assert (made["tag_name"], made["target_commitish"], made["name"], made["body"]) == (
        "v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert made["draft"] is True and made["prerelease"] is False


def test_begin_replaces_a_draft_with_the_tag_and_keeps_other_releases(github, capsys):
    github["releases"] += [existing("v0.1.0", True, 5), existing("v0.0.9", False, 6), existing("v0.1.1", True, 7)]
    github["assets"].append({"id": 50, "name": "old", "size": 1, "state": "uploaded", "data": b"x", "release": 5})
    release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert sorted(r["id"] for r in github["releases"] if r["tag_name"] != "v0.1.0") == [6, 7]
    assert [r["draft"] for r in github["releases"] if r["tag_name"] == "v0.1.0"] == [True]
    assert 5 not in [r["id"] for r in github["releases"]] and github["assets"] == []
    assert "deleting the draft release v0.1.0" in capsys.readouterr().out


def test_begin_stops_for_a_published_release_and_changes_nothing(github):
    github["releases"] += [existing("v0.1.0", True, 5), existing("v0.1.0", False, 6)]
    with pytest.raises(release_assets.Stop, match="published release v0.1.0 exists"):
        release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert sorted(r["id"] for r in github["releases"]) == [5, 6]


def test_begin_stops_for_an_existing_git_tag_and_changes_nothing(github):
    github["tags"] = ["v0.1.0"]
    github["releases"].append(existing("v0.1.0", True, 5, "takanawa 0.1.0"))
    with pytest.raises(release_assets.Stop, match="the git tag v0.1.0 exists"):
        release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert [r["id"] for r in github["releases"]] == [5] and github["create_posts"] == 0


def test_begin_goes_on_when_only_a_longer_tag_exists(github):
    github["tags"] = ["v0.1.0-rc1", "v0.1.01"]
    release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert [r["tag_name"] for r in github["releases"]] == ["v0.1.0"]


def test_begin_deletes_the_drafts_with_the_title_also_when_they_lost_the_tag(github, capsys):
    github["releases"] += [
        existing("untagged-b8dc1b9eb8b52393bb5b", True, 5, "takanawa 0.1.0"),   # the leftover of a run whose edit untagged it
        existing("v0.1.0", True, 6, "takanawa 0.1.0"),
        existing("v0.1.0", True, 7, "another title"),                          # the tag is the same: ours
        existing("untagged-0123456789abcdef", True, 8, "something else"),      # another person's draft
        existing("v0.0.9", False, 9, "takanawa 0.1.0"),                        # published, another tag: not touched
        existing("v0.1.1", True, 10, "takanawa 0.1.1")]
    release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert sorted(r["id"] for r in github["releases"] if r["id"] < 100) == [8, 9, 10]
    out = capsys.readouterr().out
    assert out.count("deleting the draft release") == 3 and "untagged-b8dc1b9eb8b52393bb5b" in out


def test_begin_never_deletes_a_published_release(github):
    github["releases"] += [existing("v0.0.9", False, 5, "takanawa 0.1.0"), existing("v0.0.8", False, 6, "")]
    release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert sorted(r["id"] for r in github["releases"] if r["id"] < 100) == [5, 6]


def test_begin_reads_every_page_of_releases(github):
    github["releases"] += [existing("v0.0.%d" % n, False, 1000 + n) for n in range(130)]
    github["releases"].append(existing("v0.1.0", True, 5))
    release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert 5 not in [r["id"] for r in github["releases"]] and len(github["releases"]) == 131


def test_the_creation_is_not_sent_again_when_the_answer_was_lost_but_the_draft_was_made(github, capsys):
    github["create_failures"] = ["lose"]
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    (made,) = github["releases"]
    assert made["id"] == release_id and github["create_posts"] == 1
    assert "::warning::the draft release v0.1.0 was made although the answer was 502" in capsys.readouterr().out


def test_the_creation_is_sent_again_after_a_5xx_when_nothing_was_made(github):
    github["create_failures"] = ["reject", "reject"]
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert [r["id"] for r in github["releases"]] == [release_id] and github["create_posts"] == 3
    github["releases"].clear()
    github["create_posts"] = 0
    github["create_failures"] = ["reject"] * 5
    with pytest.raises(release_assets.Stop, match="POST .* answered 502"):
        release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert github["releases"] == [] and github["create_posts"] == 3


def test_the_creation_is_not_sent_again_after_a_refusal(github):
    github["create_failures"] = ["refuse"]
    with pytest.raises(release_assets.Stop, match="answered 422"):
        release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert github["create_posts"] == 1 and github["releases"] == []


def test_the_creation_stops_when_the_drafts_it_finds_are_not_its_own(github):
    github["create_failures"] = ["reject"]
    github["releases"].append(existing("v0.1.0", True, 5, "someone's"))      # appears while the POST failed
    github["releases"][0]["target_commitish"] = "other-commit"
    client = release_assets.Client()
    with pytest.raises(release_assets.Stop, match="draft\\(s\\) with the tag v0.1.0 exist"):
        client.create_draft("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    assert github["create_posts"] == 1


def test_an_upload_or_a_body_edit_never_touches_a_published_release(github, tmp_path):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    github["releases"][0]["draft"] = False                   # the owner pressed Publish
    path = tmp_path / "one"
    path.write_bytes(b"data")
    with pytest.raises(release_assets.Stop, match="published, not a draft"):
        release_assets.Client().upload(release_id, path)
    with pytest.raises(release_assets.Stop, match="published, not a draft"):
        release_assets.Client().set_body(release_id, "text\n", "v0.1.0", "abc123", "takanawa 0.1.0")
    assert github["assets"] == [] and github["patches"] == 0
    assert github["releases"][0]["draft"] is False and github["releases"][0]["body"] == "interim"
    assert release_assets.main(["body", str(release_id), str(path), "--tag", "v0.1.0"]) == 1


def test_an_upload_puts_the_file_in_and_replaces_one_of_the_same_name(github, tmp_path):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    path = tmp_path / "takanawa-0.1.0-linux_arm64.tar.gz"
    path.write_bytes(b"first")
    client = release_assets.Client()
    client.upload(release_id, path)
    path.write_bytes(b"second version")
    client.upload(release_id, path)
    (asset,) = github["assets"]
    assert asset["name"] == path.name and asset["data"] == b"second version"


def test_an_upload_is_tried_again_after_a_server_error(github, tmp_path, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    path = tmp_path / "SHA256SUMS.txt"
    path.write_bytes(b"data")
    github["fail_uploads"] = 2
    release_assets.Client().upload(release_id, path)
    assert [a["name"] for a in github["assets"]] == ["SHA256SUMS.txt"]
    assert capsys.readouterr().out.count("upload of SHA256SUMS.txt failed") == 2
    github["fail_uploads"] = 5
    with pytest.raises(release_assets.Stop, match="could not upload"):
        release_assets.Client().upload(release_id, path)


def test_download_writes_every_asset_and_checks_the_size(github, tmp_path):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    files = {"a.tar.gz": b"alpha" * 1000, "b.zip": b"beta"}
    source = tmp_path / "src"
    source.mkdir()
    for name, data in files.items():
        (source / name).write_bytes(data)
        release_assets.Client().upload(release_id, source / name)
    target = tmp_path / "got"
    release_assets.Client().download(release_id, target)
    assert {p.name: p.read_bytes() for p in target.iterdir()} == files
    github["assets"][0]["size"] += 1                     # GitHub states another size than it sends
    with pytest.raises(release_assets.Stop, match="bytes downloaded"):
        release_assets.Client().download(release_id, tmp_path / "again")


def test_download_is_tried_again_after_a_server_error(github, tmp_path, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    (tmp_path / "a.bin").write_bytes(b"alpha")
    release_assets.Client().upload(release_id, tmp_path / "a.bin")
    github["fail_downloads"] = 2
    release_assets.Client().download(release_id, tmp_path / "got")
    assert (tmp_path / "got" / "a.bin").read_bytes() == b"alpha"
    assert capsys.readouterr().out.count("download of a.bin answered 502") == 2
    github["fail_downloads"] = 5
    with pytest.raises(release_assets.Stop, match="a.bin: answered 502"):
        release_assets.Client().download(release_id, tmp_path / "again")


def test_the_body_is_set_on_the_release(github):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    release_assets.Client().set_body(release_id, "the final text\n", "v0.1.0", "abc123", "takanawa 0.1.0")
    (release,) = github["releases"]
    assert release["body"] == "the final text\n"
    assert (release["tag_name"], release["target_commitish"], release["name"], release["draft"]) == (
        "v0.1.0", "abc123", "takanawa 0.1.0", True)


def test_a_body_edit_without_the_tag_loses_the_tag_of_a_draft_as_on_github(github):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    release_assets.Client().set_body(release_id, "text\n")
    assert github["releases"][0]["tag_name"].startswith("untagged-")
    with pytest.raises(release_assets.Stop, match="not v0.1.0"):
        release_assets.Client().verify(release_id, [], "v0.1.0")


def test_the_tag_is_set_again_when_the_first_edit_loses_it(github, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    github["untag_patches"] = 1
    release_assets.Client().set_body(release_id, "text\n", "v0.1.0", "abc123")
    assert github["releases"][0]["tag_name"] == "v0.1.0"
    assert "::warning::the tag of the draft is untagged-" in capsys.readouterr().out


def test_the_body_stops_when_the_tag_cannot_be_kept(github):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    github["untag_patches"] = 5
    with pytest.raises(release_assets.Stop, match="could not be set"):
        release_assets.Client().set_body(release_id, "text\n", "v0.1.0", "abc123")


def test_the_body_and_verify_commands_take_the_tag(github, tmp_path, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    (tmp_path / "one").write_bytes(b"data")
    release_assets.Client().upload(release_id, tmp_path / "one")
    text = tmp_path / "text.md"
    text.write_text("final\n", encoding="utf-8")
    assert release_assets.main(["body", str(release_id), str(text), "--tag", "v0.1.0", "--target", "abc123",
                                "--name", "takanawa 0.1.0"]) == 0
    assert release_assets.main(["verify", str(release_id), "--tag", "v0.1.0", "one"]) == 0
    assert release_assets.main(["verify", str(release_id), "--tag", "v9.9.9", "one"]) == 1
    assert "the tag of the draft release is v0.1.0, not v9.9.9" in capsys.readouterr().err


def test_verify_wants_exactly_the_named_assets_of_a_draft(github, tmp_path, capsys):
    release_id = release_assets.Client().begin("v0.1.0", "abc123", "takanawa 0.1.0", "interim")
    for name in ("one", "two"):
        (tmp_path / name).write_bytes(b"data")
        release_assets.Client().upload(release_id, tmp_path / name)
    release_assets.Client().verify(release_id, ["one", "two"])
    with pytest.raises(release_assets.Stop, match="missing: three"):
        release_assets.Client().verify(release_id, ["one", "two", "three"])
    with pytest.raises(release_assets.Stop, match="not expected: two"):
        release_assets.Client().verify(release_id, ["one"])
    github["assets"][0]["size"] = 0
    with pytest.raises(release_assets.Stop, match="0 bytes"):
        release_assets.Client().verify(release_id, ["one", "two"])
    github["assets"][0]["size"] = 4
    github["releases"][0]["draft"] = False
    with pytest.raises(release_assets.Stop, match="not a draft"):
        release_assets.Client().verify(release_id, ["one", "two"])


def test_the_token_and_the_repository_are_needed(monkeypatch):
    monkeypatch.delenv("GH_TOKEN", raising=False)
    monkeypatch.delenv("GITHUB_TOKEN", raising=False)
    monkeypatch.setenv("GITHUB_REPOSITORY", "owner/name")
    with pytest.raises(release_assets.Stop):
        release_assets.Client()


def test_main_prints_the_release_id_in_the_form_of_github_output(github, tmp_path, capsys):
    body = tmp_path / "body.md"
    body.write_text("interim\n", encoding="utf-8")
    assert release_assets.main(["begin", "--tag", "v0.1.0", "--target", "abc", "--name", "t", "--body-file", str(body)]) == 0
    assert capsys.readouterr().out.strip() == "release_id=%d" % github["releases"][0]["id"]
    github["releases"][0]["draft"] = False
    assert release_assets.main(["begin", "--tag", "v0.1.0", "--target", "abc", "--name", "t", "--body-file", str(body)]) == 1
    assert "::error::release_assets.py: a published release v0.1.0 exists" in capsys.readouterr().err


# ---- the wording that README.md, the text of the release and the folder READMEs share -------------

ROOT = Path(__file__).resolve().parents[2]


def squeezed(text):
    return " ".join(text.split())


def test_the_release_text_and_the_readmes_say_the_same_about_the_redistributable_and_the_oldest_systems():
    notes = squeezed(release_notes.notes(VERSION, {"applesilicon": "11.0", "linux_x86_64": "2.17",
                                                    "linux_arm64": "2.17"}))
    readme = squeezed((ROOT / "README.md").read_text(encoding="utf-8"))
    assert release_notes.VCREDIST in notes and release_notes.VCREDIST in readme
    # the Windows folder README says it in its own words
    folder = squeezed((ROOT / "packaging/readme/windows_x86_64.txt").read_text(encoding="utf-8"))
    assert "does not contain Microsoft's Visual C++ run-time" in folder
    assert "Install the latest version even when an older one is installed" in folder
    # the oldest macOS is what the files declare, and the folder was tried on macOS 15 only
    assert "what the program files in each archive declare" in notes and "macOS 15 for Apple Silicon" in notes
    assert "macOS 11.0 or later" in notes
    assert "declare" in readme and "macOS 15 for Apple Silicon" in readme
    mac = squeezed((ROOT / "packaging/readme/applesilicon.txt").read_text(encoding="utf-8"))
    assert "declare is macOS @MACOS@" in mac and "tried only on the macOS 15 of the build runner" in mac
    # the notes without the floors (the text while building) do not say it
    assert "declare" not in release_notes.notes(VERSION)


def test_the_notes_have_the_changes_of_their_version_only():
    import takanawa
    text = release_notes.notes(takanawa.__version__)
    assert "### What is new" in text and not re.search(r"@[A-Z]+@", text)
    assert "**Faster.**" in release_notes.notes("0.2.0") and "Parsons" not in release_notes.notes("0.2.0")
    assert "Parsons' method" in release_notes.notes("0.3.0") and "**Faster.**" not in release_notes.notes("0.3.0")
    assert "### What is new" not in release_notes.notes("0.1.0")
