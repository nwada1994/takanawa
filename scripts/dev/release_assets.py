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

begin     makes the draft release for TAG.  It stops when a published release with that tag exists, and when the
          git tag exists (publishing would then use that tag, not the commit of this run).  It deletes the draft
          releases that are the leftovers of an earlier run: a draft with that tag, and a draft with the title
          TITLE (also one whose tag is `untagged-<hash>`: GitHub does that to a draft that was edited without its
          tag).  Only drafts are deleted.  It then creates a new draft at commit TARGET (the creation is not
          simply tried again after a 5xx answer or a lost answer: the release may have been made; the list of
          drafts is looked at first) and prints `release_id=<id>` (the line that a workflow appends to
          $GITHUB_OUTPUT).
upload    puts each FILE in the release as an asset of its own name (an asset of the same name is replaced; an
          upload is tried 3 times).  It stops first unless the release is a draft.
download  writes every asset of the release into DIR and checks the size of each against the one GitHub states
          (each is tried 3 times).
body      sets the text of the release to the content of FILE.  It stops first unless the release is a draft (the
          edit sends `draft: true`, which would turn a published release back into a draft).  GitHub turns the
          tag of a draft whose tag does not exist yet into `untagged-<hash>` when the draft is edited without a
          tag, so give --tag (and --target, --name): they are sent again with the text, and the tag is read back
          (it stops when the tag is not TAG after a second try).
verify    stops unless the release is a draft whose assets are exactly NAME... (each uploaded and not empty),
          and, with --tag, whose tag is TAG.

Nothing here can change a published release: every operation that writes to a release looks at it first and
stops unless it is a draft, so that running an old workflow run again cannot touch what the owner published.
"""

from __future__ import annotations

import argparse
import http.client
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

TRANSIENT = (OSError, http.client.HTTPException)      # a lost connection, a timeout, a cut answer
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
            except TRANSIENT as error:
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
    def draft(self, release_id):
        """The release `release_id`, which must be a draft: what is written to a release goes through this."""
        release = self.call("GET", "releases/%d" % release_id)
        if not release["draft"]:
            raise Stop("the release %s (id %s) is published, not a draft: it is not changed (%s)"
                       % (release["tag_name"], release_id, release.get("html_url")))
        return release

    def begin(self, tag, target, name, body):
        releases = self.pages("releases")
        published = [r for r in releases if r["tag_name"] == tag and not r["draft"]]
        if published:
            raise Stop("a published release %s exists (%s): it is not replaced" % (tag, published[0].get("html_url")))
        refs = self.call("GET", "git/matching-refs/tags/" + urllib.parse.quote(tag)) or []
        if any(ref["ref"] == "refs/tags/" + tag for ref in refs):
            raise Stop("the git tag %s exists already: publishing the release would use it, not the commit %s; "
                       "delete the tag (or use another version) first" % (tag, target))
        # the leftovers of an earlier run: drafts with the tag, and drafts with the title (GitHub gives a draft
        # that was edited without its tag the tag `untagged-<hash>`, so the tag does not find those)
        for release in releases:
            if release["draft"] and (release["tag_name"] == tag or release.get("name") == name):
                print("deleting the draft release %s '%s' (id %s) left by an earlier run"
                      % (release["tag_name"], release.get("name"), release["id"]), flush=True)
                self.call("DELETE", "releases/%d" % release["id"], expect=(204,))
        return self.create_draft(tag, target, name, body)

    def create_draft(self, tag, target, name, body, attempts=3):
        """Make the draft and return its id.  A POST that failed with a 5xx answer or a lost connection may have
        made the release all the same, so it is not sent again before the list of releases has been looked at."""
        url = "%s/repos/%s/releases" % (self.api, self.repository)
        payload = json.dumps({"tag_name": tag, "target_commitish": target, "name": name, "body": body,
                              "draft": True, "prerelease": False}).encode()
        last = None
        for attempt in range(attempts):
            try:
                status, answer = self.request("POST", url, payload, {"Content-Type": "application/json"}, timeout=120)
            except TRANSIENT as error:
                status, answer = 0, str(error).encode()
            if status == 201:
                return json.loads(answer)["id"]
            last = "%s %s" % (status, answer.decode("utf-8", "replace")[:300])
            if status and status < 500 and status != 429:
                break                                              # GitHub refused it: sending it again would not help
            made = [r for r in self.pages("releases") if r["draft"] and r["tag_name"] == tag]
            if made:
                if len(made) == 1 and made[0].get("target_commitish") == target:
                    print("::warning::the draft release %s was made although the answer was %s; using it (id %s)"
                          % (tag, status or "lost", made[0]["id"]), flush=True)
                    return made[0]["id"]
                raise Stop("POST releases answered %s and then %d draft(s) with the tag %s exist (ids %s): "
                           "look at them" % (status, len(made), tag, ", ".join(str(r["id"]) for r in made)))
            time.sleep(5 * (attempt + 1))
        raise Stop("POST %s answered %s" % (url, last))

    def assets(self, release_id):
        return self.pages("releases/%d/assets" % release_id)

    def upload(self, release_id, path, attempts=3):
        path = Path(path)
        name, size = path.name, path.stat().st_size
        release = self.draft(release_id)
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
            except TRANSIENT as error:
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

    def download(self, release_id, directory, attempts=3):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        for asset in self.assets(release_id):
            url = "%s/repos/%s/releases/assets/%d" % (self.api, self.repository, asset["id"])
            target = directory / asset["name"]
            last = None
            for attempt in range(attempts):
                request = urllib.request.Request(url, headers={
                    "Authorization": "Bearer " + self.token, "Accept": "application/octet-stream",
                    "X-GitHub-Api-Version": API_VERSION, "User-Agent": USER_AGENT})
                try:
                    with self.opener.open(request, timeout=300) as response, open(target, "wb") as out:
                        for block in iter(lambda: response.read(1 << 20), b""):
                            out.write(block)
                except urllib.error.HTTPError as error:
                    last = "answered %s" % error.code
                    if error.code < 500 and error.code != 429:
                        break                                      # a refusal: it would be the same again
                except TRANSIENT as error:
                    last = "failed (%s)" % error
                else:
                    if target.stat().st_size == asset["size"]:
                        last = None
                        break
                    last = "%d bytes downloaded, GitHub states %d" % (target.stat().st_size, asset["size"])
                print("download of %s %s" % (asset["name"], last), flush=True)
                time.sleep(5 * (attempt + 1))
            if last is not None:
                raise Stop("%s: %s" % (asset["name"], last))
            print("downloaded %s (%d bytes)" % (asset["name"], asset["size"]), flush=True)

    def set_body(self, release_id, text, tag=None, target=None, name=None):
        self.draft(release_id)                  # the edit sends `draft: true`: never on a published release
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
            self.draft(release_id)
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
