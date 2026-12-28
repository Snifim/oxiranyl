"""Main's local coordination board. No network, dispatch, review or application writes."""
from contextlib import closing
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import re
import sqlite3
import subprocess
import sys
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[1]
ROLES = {"main": {"engineering", "qa"},
         "science": {"chemistry", "structure", "evidence", "ml_statistics"},
         "graphics": {"visualization", "ux", "engineering"}}
PRIORITY = ("critical", "high", "medium", "low")
OPEN = ("Assigned", "In progress")
REQUEST = {"job_id", "build", "work", "assignment", "profile", "priority", "question",
           "read_paths", "acceptance_criteria", "stop_conditions", "dependencies", "deliverable"}
REPORT = {"job_id", "revision", "attempt", "assignment", "executor", "severity",
          "finding", "evidence", "action", "acceptance", "uncertainty"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def strict(pairs):
    require(len(pairs) == len(dict(pairs)), "Duplicate JSON key")
    return dict(pairs)


def decode(s):
    return json.loads(s, object_pairs_hook=strict)


def encode(value):
    return json.dumps(value, allow_nan=False, sort_keys=True, separators=(",", ":"))


def shape(obj, keys):
    require(isinstance(obj, dict) and obj.keys() == keys, "Missing or unexpected fields")


def token(s):
    require(isinstance(s, str) and re.fullmatch(r"[a-z0-9][a-z0-9._-]{0,119}", s),
            "Expected a stable lowercase identifier")
    return s


def prose(s):
    require(isinstance(s, str) and s.strip(), "Missing text")
    return s


def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root, stderr=subprocess.DEVNULL).decode().strip()


def fingerprint(root, paths):
    """Only regular tracked files explicitly listed by Main. Include local edits."""
    require(isinstance(paths, list) and paths and len(set(paths)) == len(paths), "Check read paths")
    result = {}
    for s in sorted(paths):
        p = PurePosixPath(prose(s))
        require(s == str(p) and not p.is_absolute() and p.parts and ".." not in p.parts
                and "\\" not in s and ":" not in s and not any(ord(c) < 32 for c in s),
                "Unsafe read path")
        f = root / p
        require(f.resolve() == f and f.is_file() and f.stat().st_nlink == 1, "Linked or missing input")
        git(root, "--literal-pathspecs", "ls-files", "--error-unmatch", "--", s)
        result[s] = sha256(f.read_bytes()).hexdigest()
    return result


def check_current(root, jobs, key):
    """Verify the whole prerequisite chain, including edits at the same HEAD."""
    revision = git(root, "rev-parse", "HEAD")
    seen, paths, pending = set(), {}, [key]
    while pending:
        current = pending.pop()
        if current in seen:
            continue
        seen.add(current)
        job = jobs[current]
        if current != key:
            require(job["state"] == "Completed" and job.get("decision") == "accept",
                    "Dependency outstanding")
        task = job["task"]
        require(revision == task["revision"], "Stale revision")
        for path, digest in task["approved_inputs"].items():
            require(paths.setdefault(path, digest) == digest, "Changed input")
        pending.extend(task["dependencies"])
    require(fingerprint(root, list(paths)) == paths, "Changed input")


def plan(root, state, spec):
    require(isinstance(spec, dict) and isinstance(spec.get("read_paths"), list)
            and spec["read_paths"] and all(isinstance(s, str) for s in spec["read_paths"]),
            "Expected explicit input paths")
    shape(spec, REQUEST | (spec.keys() & {"transport", "classification"}))
    for field in ("job_id", "work", "build"):
        token(spec[field])
    for field in ("question", "deliverable"):
        prose(spec[field])
    for field in ("acceptance_criteria", "stop_conditions", "dependencies"):
        values = spec[field]
        require(isinstance(values, list) and (values or field == "dependencies"), "Expected a list")
        for value in values:
            prose(value)
    jobs = state["jobs"]
    key, role, profile = spec["job_id"], spec["assignment"], spec["profile"]
    require(key not in jobs, "Task ID already used")
    require(role in ROLES and profile in ROLES[role], "Unsupported adviser")
    require(spec["priority"] in PRIORITY, "Unknown priority")
    for dep in spec["dependencies"]:
        require(dep in jobs, "Unknown dependency")
    transport = spec.get("transport", "thread" if role != "main" else "native")
    require(transport == "native" or (transport == "thread" and role != "main" and
            state["tabs"].get(role)), "Unbound coordinator")
    revision = git(root, "rev-parse", "HEAD")
    question = " ".join(spec["question"].casefold().split())
    for job in jobs.values():
        old = job["task"]
        if job["state"] != "Blocked" and old["revision"] == revision:
            require(old["work"] != spec["work"] and " ".join(old["question"].casefold().split()) != question,
                    "Duplicate work. Reuse the existing finding or narrow the question.")
    classification = spec.get("classification", "synthetic")
    require(classification in ("synthetic", "public"), "Private or unknown classification")
    paths = sorted(set(spec["read_paths"]) | {".codex/agents/" + profile + ".toml"})
    task = dict(spec, revision=revision, transport=transport, classification=classification,
                allowed_actions=["read scoped sources", "return advisory findings only"],
                read_paths=paths, approved_inputs=fingerprint(root, paths))
    jobs[key] = dict(task=task, state="Pending")
    return [key]


def reserve(root, state, payload):
    shape(payload, {"ids"})
    ids, jobs = payload["ids"], state["jobs"]
    require(isinstance(ids, list) and 1 <= len(ids) <= 3 and len(set(ids)) == len(ids),
            "Reserve one to three distinct tasks")
    require(not any(j["state"] in (*OPEN, "Findings ready") for j in jobs.values()),
            "Reconcile the previous wave first")
    channels = set()
    wave = uuid4().hex
    for key in ids:
        job = jobs[key]
        t = job["task"]
        require(job["state"] == "Pending", "Task already reserved")
        check_current(root, jobs, key)
        if t["transport"] == "thread":
            require(t["assignment"] not in channels, "One assignment per destination per wave")
            channels.add(t["assignment"])
        job["wave"] = wave
        job["attempt"] = sha256(encode([t, wave]).encode()).hexdigest()
        job["state"] = "Assigned"
    return ids


def change(root, state, op, data):
    jobs = state["jobs"]
    if op == "plan":
        return plan(root, state, data)
    if op == "reserve":
        return reserve(root, state, data)
    key = data["job_id"]
    job = jobs[key]
    t, phase = job["task"], job["state"]
    if op == "block":
        shape(data, {"job_id", "reason", "stopped"})
        require(phase not in ("Completed", "Blocked") and data["stopped"] is True,
                "Reconcile delivery and confirm the task stopped first")
        job.update(state="Blocked", reason=prose(data["reason"]))
    elif op == "finish":
        shape(data, {"job_id", "outcome"})
        require(phase == "Integrated", "Record Main's decision before closing")
        job.update(state="Completed", outcome=prose(data["outcome"]))
    else:
        check_current(root, jobs, key)
        if op == "start":
            shape(data, {"job_id", "destination", "turn", "attempt"})
            require(phase == "Assigned" and data["attempt"] == job["attempt"], "Wrong dispatch")
            dest, turn = prose(data["destination"]), prose(data["turn"])
            if t["transport"] == "thread":
                require(dest == state["tabs"][t["assignment"]], "Wrong project chat")
            else:
                require(dest not in state["tabs"].values(), "Expected native agent")
            require(not any(j.get("turn") == turn and j.get("destination") == dest
                            for j in jobs.values()), "Delivery already recorded")
            job.update(state="In progress", destination=dest, turn=turn)
        elif op == "report":
            shape(data, {"job_id", "destination", "turn", "report"})
            require(phase == "In progress" and job["destination"] == data["destination"]
                    and job["turn"] == data["turn"], "Unexpected or repeated delivery")
            r = data["report"]
            shape(r, REPORT)
            for value in r.values():
                prose(value)
            require(all(r[k] == t[k] for k in ("job_id", "revision", "assignment"))
                    and r["attempt"] == job["attempt"] and r["executor"] == t["profile"]
                    and r["severity"] in PRIORITY, "Unmatched finding")
            job.update(state="Findings ready", report=r)
        elif op == "decide":
            shape(data, {"job_id", "decision", "reason"})
            require(phase == "Findings ready" and all(j["state"] not in OPEN for j in jobs.values()),
                    "Wait for all findings or resolve blocked tasks")
            require(data["decision"] in ("accept", "defer", "reject"), "Unknown disposition")
            job.update(state="Integrated", decision=data["decision"], reason=prose(data["reason"]))
        else:
            raise ValueError("Unknown action")
    return [key]


def snapshot(state, ids):
    if ids:
        return {key: state["jobs"][key] for key in ids}
    return {key: [job["task"]["assignment"], job["state"]]
            for key, job in state["jobs"].items() if job["state"] not in ("Blocked", "Completed")}


def board(root, actor, op, generation=None, data=None):
    """Compare and swap under a SQLite write transaction. Main supplies verified host IDs."""
    root = root.resolve()
    folder = root / "build" / "coordination"
    path = folder / "board.sqlite3"
    for f in (folder.parent, folder, path, *(folder / (path.name + suffix)
            for suffix in ("-journal", "-wal", "-shm"))):
        require(not f.is_symlink() and (not f.is_file() or f.stat().st_nlink == 1),
                "Linked board path")
    require(folder.resolve() == folder, "Unexpected coordination root")
    if op in ("init", "rebind"):
        shape(data, {"science", "graphics"})
        bound = [prose(s) for s in [actor, *data.values()] if s is not None]
        require(len(set(bound)) == len(bound), "Duplicate binding")
    if op == "init":
        require(type(generation) is int and generation == 0, "Initialization starts at zero")
        folder.mkdir(mode=0o700, parents=True, exist_ok=False)
    else:
        require(path.is_file(), "Board missing. Reconcile native history before setup.")
    mode = "rwc" if op == "init" else "ro" if op == "status" else "rw"
    with closing(sqlite3.connect(path.as_uri() + "?mode=" + mode, uri=True)) as con, con:
        if op != "status":
            con.execute("BEGIN IMMEDIATE")
        if op == "init":
            con.execute("CREATE TABLE board (seq INTEGER PRIMARY KEY, body TEXT NOT NULL)")
            seq, state = 0, dict(schema=1, tabs={"main": prose(actor), **data}, jobs={})
        else:
            seq, body = con.execute("SELECT seq,body FROM board").fetchone()
            state = decode(body)
        require(state["schema"] == 1 and actor == state["tabs"]["main"], "Main only")
        if op == "status":
            return dict(generation=seq, tabs=state["tabs"], jobs=snapshot(state, data))
        require(type(generation) is int and generation == seq, "Stale generation")
        if op == "rebind":
            require(all(j["state"] in ("Completed", "Blocked") for j in state["jobs"].values()),
                    "Resolve outstanding assignments before rebinding")
            state["tabs"].update(data)
        ids = [] if op in ("init", "rebind") else change(root, state, op, data)
        for key in ids:
            job = state["jobs"][key]
            job.setdefault("history", []).append([seq + 1, job["state"], datetime.now(timezone.utc).isoformat()])
        con.execute("DELETE FROM board")
        con.execute("INSERT INTO board VALUES (?,?)", (seq + 1, encode(state)))
        return dict(generation=seq + 1, jobs=snapshot(state, ids))


def main(args):
    actor = os.environ.get("CODEX_THREAD_ID")
    require(actor, "No Codex thread identity. Use the documented fallback.")
    require(args, "Use status [TASK ...] or ACTION GENERATION with JSON on stdin")
    op, *rest = args
    if op == "status":
        result = board(ROOT, actor, op, data=rest)
    else:
        require(len(rest) == 1, "Expected current generation")
        result = board(ROOT, actor, op, int(rest[0]), decode(sys.stdin.read()))
    if op != "status":
        result["jobs"] = {k: v["state"] for k, v in result["jobs"].items()}
    print(encode(result))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (KeyError, TypeError, ValueError, OSError, sqlite3.Error, subprocess.CalledProcessError) as exc:
        sys.exit("Stopped. " + (str(exc) if isinstance(exc, ValueError) else type(exc).__name__))
