"""The draft GitHub release of a takanawa version, through the REST API (for .github/workflows/build.yml).

    release_assets.py begin    --tag v0.1.0 --target SHA --name TITLE --body-file FILE
    release_assets.py upload   RELEASE_ID FILE...
    release_assets.py download RELEASE_ID DIR
    release_assets.py body     RELEASE_ID FILE [--tag TAG --target SHA --name TITLE]
    release_assets.py verify   RELEASE_ID [--tag TAG] NAME...

The token is `GH_TOKEN` (or `GITHUB_TOKEN`) and the repository `GITHUB_REPOSITORY` (owner/name); `GITHUB_API_URL`
changes the API (default https://api.github.com).  Only the standard library is used, so it runs with any python
of the runners.  Nothing here goes through GitHub's artifacts: a release's assets do not count against the storage
of a private repository on the Free plan, which the four folders (more than 500 MB together) would exceed.

begin     makes the draft release for TAG.  It stops when a published release with that tag exists, deletes the
          draft releases with that tag (the leftovers of an earlier run), and creates a new draft at commit TARGET.
          It prints `release_id=<id>` (the line that a workflow appends to $GITHUB_OUTPUT).
upload    puts each FILE in the release as an asset of its own name (an asset of the same name is replaced; an
          upload is tried 3 times).
download  writes every asset of the release into DIR and checks the size of each against the one GitHub states.
body      sets the text of the release to the content of FILE.  GitHub turns the tag of a draft whose tag does
          not exist yet into `untagged-<hash>` when the draft is edited without a tag, so give --tag (and
          --target, --name): they are sent again with the text, and the tag is read back (it stops when the tag
          is not TAG after a second try).
verify    stops unless the release is a draft whose assets are exactly NAME... (each uploaded and not empty),
          and, with --tag, whose tag is TAG.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

USER_AGENT = "takanawa-release-build (+https://github.com/nwada1994/takanawa)"
API_VERSION = "2022-11-28"


class Stop(Exception):
    """Something that a person has to look at: the message is printed and the exit code is 1."""


class DropAuthorizationOnOtherHost(urllib.request.HTTPRedirectHandler):
    """The download of an asset is redirected to another host (a signed URL), which must not get the token."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None and urllib.parse.urlsplit(newurl).netloc != urllib.parse.urlsplit(req.full_url).netloc:
            new.headers.pop("Authorization", None)
            new.unredirected_hdrs.pop("Authorization", None)
        return new


class Client:
    def __init__(self, repository=None, token=None, api=None):
        self.repository = repository or os.environ.get("GITHUB_REPOSITORY", "")
        self.token = token or os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN", "")
        self.api = (api or os.environ.get("GITHUB_API_URL") or "https://api.github.com").rstrip("/")
        if not self.repository or not self.token:
            raise Stop("GITHUB_REPOSITORY and GH_TOKEN must be set")
        self.opener = urllib.request.build_opener(DropAuthorizationOnOtherHost)

    def request(self, method, url, data=None, headers=None, length=None, timeout=300):
        """(status, body bytes); an HTTP error status is returned, not raised."""
        all_headers = {"Authorization": "Bearer " + self.token, "Accept": "application/vnd.github+json",
                       "X-GitHub-Api-Version": API_VERSION, "User-Agent": USER_AGENT}
        all_headers.update(headers or {})
        if length is not None:
            all_headers["Content-Length"] = str(length)
        request = urllib.request.Request(url, data=data, method=method, headers=all_headers)
        try:
            with self.opener.open(request, timeout=timeout) as response:
                return response.status, response.read()
        except urllib.error.HTTPError as error:
            return error.code, error.read()

    def call(self, method, path, payload=None, expect=(200,), attempts=3):
        """The JSON answer of `path` (under /repos/<repository>/); stops on a status that is not expected."""
        url = "%s/repos/%s/%s" % (self.api, self.repository, path)
        data = json.dumps(payload).encode() if payload is not None else None
        headers = {"Content-Type": "application/json"} if payload is not None else None
        for attempt in range(attempts):
            try:
                status, body = self.request(method, url, data, headers, timeout=120)
            except OSError as error:
                status, body = 0, str(error).encode()
            if status in expect:
                return json.loads(body) if body.strip() else None
            if status and status < 500 and status != 429:
                break
            time.sleep(5 * (attempt + 1))
        raise Stop("%s %s answered %s: %s" % (method, url, status, body.decode("utf-8", "replace")[:300]))

    def pages(self, path):
        """Every item of a list that GitHub gives in pages of 100."""
        items, page = [], 1
        while True:
            chunk = self.call("GET", "%s%sper_page=100&page=%d" % (path, "&" if "?" in path else "?", page))
            items.extend(chunk)
            if len(chunk) < 100:
                return items
            page += 1

    # -- the operations
    def begin(self, tag, target, name, body):
        releases = [r for r in self.pages("releases") if r["tag_name"] == tag]
        published = [r for r in releases if not r["draft"]]
        if published:
            raise Stop("a published release %s exists (%s): it is not replaced" % (tag, published[0].get("html_url")))
        for release in releases:
            print("deleting the draft release %s (id %s) left by an earlier run" % (tag, release["id"]), flush=True)
            self.call("DELETE", "releases/%d" % release["id"], expect=(204,))
        refs = self.call("GET", "git/matching-refs/tags/" + urllib.parse.quote(tag)) or []
        if any(ref["ref"] == "refs/tags/" + tag for ref in refs):
            print("::warning::the git tag %s exists already: publishing the release will use it, not %s" % (tag, target),
                  flush=True)
        made = self.call("POST", "releases", {"tag_name": tag, "target_commitish": target, "name": name, "body": body,
                                              "draft": True, "prerelease": False}, expect=(201,))
        return made["id"]

    def assets(self, release_id):
        return self.pages("releases/%d/assets" % release_id)

    def upload(self, release_id, path, attempts=3):
        path = Path(path)
        name, size = path.name, path.stat().st_size
        release = self.call("GET", "releases/%d" % release_id)
        base = re.sub(r"\{.*\}$", "", release["upload_url"])
        url = "%s?name=%s" % (base, urllib.parse.quote(name))
        last = None
        for attempt in range(attempts):
            # an earlier attempt may have left an asset of this name (and a release cannot have two)
            for asset in self.assets(release_id):
                if asset["name"] == name:
                    self.call("DELETE", "releases/assets/%d" % asset["id"], expect=(204,))
            try:
                with open(path, "rb") as handle:
                    status, body = self.request("POST", url, handle, {"Content-Type": "application/octet-stream"},
                                                length=size, timeout=900)
            except OSError as error:
                status, body = 0, str(error).encode()
            if status == 201:
                made = json.loads(body)
                if made["size"] != size or made["state"] != "uploaded":
                    raise Stop("%s: GitHub has %s bytes in state %s, not %d uploaded" % (name, made["size"], made["state"], size))
                print("uploaded %s (%d bytes)" % (name, size), flush=True)
                return made
            last = "%s %s" % (status, body.decode("utf-8", "replace")[:300])
            print("upload of %s failed (%s)" % (name, last), flush=True)
            time.sleep(10 * (attempt + 1))
        raise Stop("could not upload %s: %s" % (name, last))

    def download(self, release_id, directory):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        for asset in self.assets(release_id):
            url = "%s/repos/%s/releases/assets/%d" % (self.api, self.repository, asset["id"])
            request = urllib.request.Request(url, headers={
                "Authorization": "Bearer " + self.token, "Accept": "application/octet-stream",
                "X-GitHub-Api-Version": API_VERSION, "User-Agent": USER_AGENT})
            target = directory / asset["name"]
            try:
                with self.opener.open(request, timeout=300) as response, open(target, "wb") as out:
                    for block in iter(lambda: response.read(1 << 20), b""):
                        out.write(block)
            except urllib.error.HTTPError as error:
                raise Stop("download of %s answered %s" % (asset["name"], error.code))
            if target.stat().st_size != asset["size"]:
                raise Stop("%s: %d bytes downloaded, GitHub states %d" % (asset["name"], target.stat().st_size, asset["size"]))
            print("downloaded %s (%d bytes)" % (asset["name"], asset["size"]), flush=True)

    def set_body(self, release_id, text, tag=None, target=None, name=None):
        payload = {"body": text, "draft": True}
        for key, value in (("tag_name", tag), ("target_commitish", target), ("name", name)):
            if value:
                payload[key] = value
        self.call("PATCH", "releases/%d" % release_id, payload)
        if not tag:
            return
        release = self.call("GET", "releases/%d" % release_id)
        if release["tag_name"] != tag:
            print("::warning::the tag of the draft is %s after the edit, not %s: setting it again"
                  % (release["tag_name"], tag), flush=True)
            again = {"tag_name": tag, "draft": True}
            if target:
                again["target_commitish"] = target
            self.call("PATCH", "releases/%d" % release_id, again)
            release = self.call("GET", "releases/%d" % release_id)
            if release["tag_name"] != tag:
                raise Stop("the tag of the draft is %s, not %s, and could not be set" % (release["tag_name"], tag))

    def verify(self, release_id, expected, tag=None):
        release = self.call("GET", "releases/%d" % release_id)
        if not release["draft"]:
            raise Stop("the release %s is not a draft" % release["tag_name"])
        if tag and release["tag_name"] != tag:
            raise Stop("the tag of the draft release is %s, not %s" % (release["tag_name"], tag))
        assets = {a["name"]: a for a in self.assets(release_id)}
        problems = ["missing: %s" % name for name in expected if name not in assets]
        problems += ["not expected: %s" % name for name in assets if name not in expected]
        problems += ["%s is %s with %d bytes" % (a["name"], a["state"], a["size"])
                     for a in assets.values() if a["state"] != "uploaded" or a["size"] <= 0]
        for name in sorted(assets):
            print("  %-60s %12d bytes  %s" % (name, assets[name]["size"], assets[name]["state"]))
        if problems:
            raise Stop("the assets of the draft release %s are not as expected: %s" % (release["tag_name"], "; ".join(problems)))
        print("the draft release %s has all %d assets: %s" % (release["tag_name"], len(expected), release.get("html_url")))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    begin = commands.add_parser("begin")
    begin.add_argument("--tag", required=True)
    begin.add_argument("--target", required=True)
    begin.add_argument("--name", required=True)
    begin.add_argument("--body-file", required=True)
    upload = commands.add_parser("upload")
    upload.add_argument("release_id", type=int)
    upload.add_argument("files", nargs="+")
    download = commands.add_parser("download")
    download.add_argument("release_id", type=int)
    download.add_argument("directory")
    body = commands.add_parser("body")
    body.add_argument("release_id", type=int)
    body.add_argument("file")
    body.add_argument("--tag")
    body.add_argument("--target")
    body.add_argument("--name")
    verify = commands.add_parser("verify")
    verify.add_argument("release_id", type=int)
    verify.add_argument("--tag")
    verify.add_argument("names", nargs="+")
    args = parser.parse_args(argv)
    try:
        client = Client()
        if args.command == "begin":
            print("release_id=%d" % client.begin(args.tag, args.target, args.name,
                                                  Path(args.body_file).read_text(encoding="utf-8")))
        elif args.command == "upload":
            for file in args.files:
                client.upload(args.release_id, file)
        elif args.command == "download":
            client.download(args.release_id, args.directory)
        elif args.command == "body":
            client.set_body(args.release_id, Path(args.file).read_text(encoding="utf-8"),
                            args.tag, args.target, args.name)
        elif args.command == "verify":
            client.verify(args.release_id, args.names, args.tag)
    except Stop as error:
        print("::error::release_assets.py: %s" % error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
