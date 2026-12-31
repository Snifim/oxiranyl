"""Select hosted Mac regressions for the checked-out GitHub revision."""
import json
import os
from pathlib import Path
import re
import subprocess


def git(*args):
    return subprocess.check_output(["git", *args])


def native_inputs():
    # build.rs reads this file directly. Also follow literal Rust includes,
    # without treating every file tracked for provenance as a build input.
    paths = {"chemflow/web/research.js"}
    include = re.compile(r'include_(?:str|bytes)!\(\s*"([^"]+)"')
    for source in Path("native").glob("src/**/*.rs"):
        for name in include.findall(source.read_text(encoding="utf-8")):
            paths.add(os.path.normpath(source.parent / name))
    return paths


def changed_paths(before, payload):
    if before == "0" * 40:
        # New branch. Compare with the common ancestor of the default branch.
        # An initial import has no earlier tree, so inspect all tracked files.
        default = payload["repository"]["default_branch"]
        if payload["ref"] == "refs/heads/" + default:
            return git("ls-files", "-z")
        common = subprocess.run(["git", "merge-base", "HEAD", "refs/remotes/origin/" + default],
                                stdout=subprocess.PIPE)
        if common.returncode == 1:  # Unrelated history.
            return git("ls-files", "-z")
        common.check_returncode()
        before = common.stdout.strip().decode()
    if not re.fullmatch("[0-9a-f]{40}", before):
        raise ValueError("Missing or invalid comparison commit")
    # Do not collapse renames. Both the old and new paths matter.
    return git("diff", "--no-renames", "--name-only", "-z", before, "HEAD", "--")


def needs_mac(event, payload):
    if event == "push":
        if payload["deleted"]:
            return False
        if "[mac-build]" in (payload.get("head_commit") or {}).get("message", "").lower():
            return True
        if payload["ref"].startswith("refs/tags/"):
            return False  # A tag alone is not a build request.
        before = payload["before"]
    elif event == "pull_request":
        # Checkout tests GitHub's merge commit. Exclude base-only changes.
        before = payload["pull_request"]["base"]["sha"]
    else:
        raise ValueError("Unsupported validation event")

    paths = {os.fsdecode(p) for p in changed_paths(before, payload).split(b"\0") if p}
    return any(p.startswith("native/") for p in paths) or bool(paths & native_inputs())


if __name__ == "__main__":
    event = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_bytes())
    required = needs_mac(os.environ["GITHUB_EVENT_NAME"], event)
    print("Native Mac validation", "required" if required else "skipped")
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
        print("native=" + str(required).lower(), file=output)
