"""Read a complete validation ZIP from trusted operator storage. No network or dispatch."""
from io import BytesIO
import json
import os
from pathlib import Path
import re
import stat
from tempfile import TemporaryDirectory
from zipfile import ZipFile, BadZipFile, ZIP_STORED, ZIP_DEFLATED
import zlib

import review_gate as gate
from verify_phase1 import require, sha


FILES = {"checks.txt", "evidence.json"}
for folder in ("synthetic1", "synthetic2", "pair1", "pair2"):
    source = "source.mol" if folder.startswith("synthetic") else "source.sdf"
    FILES.update(folder + "/" + name for name in ("report.md", "report.json", source))
ROOTS = {"review-request.json", "rehearsal.json"}
MAX_ZIP = 2_000_000
MAX_MEMBER = 1_000_000
MAX_CONTENTS = 6_000_000


def checked_bytes(path, maximum):
    require(not any(p.is_symlink() for p in (path, *path.parents)), "Linked intake path")
    info = path.stat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1 and
            0 < info.st_size <= maximum, "Unsupported intake file")
    with path.open("rb") as stream:
        actual = os.fstat(stream.fileno())
        require(os.path.samestat(info, actual) and actual.st_nlink == 1, "Input replaced")
        data = stream.read(maximum + 1)
    require(len(data) == info.st_size, "Input changed during intake")
    return data


def contents(data):
    """Accept the workflow's two complete runs only. Never use ZIP paths to extract files."""
    files, names, total = {}, set(), 0
    try:
        with ZipFile(BytesIO(data)) as archive:
            require(len(archive.infolist()) == 2 * len(FILES) + len(ROOTS), "Unexpected file count")
            for member in archive.infolist():
                name = member.filename
                require(name == member.orig_filename and name not in files and
                        stat.S_IFMT(member.external_attr >> 16) in (0, stat.S_IFREG) and
                        not member.external_attr & 0x10 and not member.flag_bits & 1 and
                        member.compress_type in (ZIP_STORED, ZIP_DEFLATED), "Invalid archive member")
                if name not in ROOTS:
                    folder, _, relative = name.partition("/")
                    require(re.fullmatch(r"verify-[a-z0-9_-]{1,64}", folder) and
                            relative in FILES, "Unexpected archive path")
                    names.add(folder)
                total += member.file_size
                require(0 < member.file_size <= (4096 if name in ROOTS else MAX_MEMBER)
                        and total <= MAX_CONTENTS, "Unsupported expanded size")
                files[name] = archive.read(member)
                require(len(files[name]) == member.file_size, "Truncated entry")
    except (BadZipFile, RuntimeError, NotImplementedError, EOFError, zlib.error) as exc:
        raise ValueError("Unreadable archive") from exc
    require(len(names) == 2 and set(files) == ROOTS | {n+"/"+f for n in names for f in FILES},
            "Two complete software records required")
    return files, sorted(names)


def check_metadata(meta, binding):
    """The host must authenticate these values independently of the ZIP."""
    artifact = meta["artifact"]
    for key in ("run", "attempt", "latestAttempt", "artifactId", "size"):
        require(type(meta[key]) is int and meta[key] > 0, "Invalid hosted metadata")
    expected = {k: binding[k] for k in ("repository", "workflow", "event", "ref", "revision",
                                        "run", "attempt", "workflowSHA256", "roster", "tree")}
    require(all(meta[k] == v for k,v in expected.items()) and meta["status"] == "completed" and
            meta["conclusion"] == "success" and meta["attempt"] == meta["latestAttempt"] and
            meta["unique"] is True and meta["expired"] is False and
            artifact == f'software-evidence-{binding["revision"]}-{binding["attempt"]}' and
            re.fullmatch("sha256:[a-f0-9]{64}", meta["digest"]), "Unexpected hosted event")


def read_pair(files, names):
    raw = files["review-request.json"]
    origin = gate.record(raw)
    rehearsal = gate.record(files["rehearsal.json"])
    require(rehearsal["schema"] == "oxiranyl-review-intake/1" and rehearsal["mode"] == "rehearsal"
            and rehearsal["assigned"] is rehearsal["approved"] is rehearsal["scientificPromotion"] is False
            and type(rehearsal["outer_exit"]) is int and rehearsal["outer_exit"] == 0
            and rehearsal["requestSHA256"] == sha(raw)
            and json.dumps(rehearsal["source"],sort_keys=True) == json.dumps(origin,sort_keys=True),
            "Mismatched rehearsal")
    repeat = rehearsal["controllerRun"]
    hashes = {n: dict(evidence=sha(files[n+"/evidence.json"]), log=sha(files[n+"/checks.txt"])) for n in names}
    matches = [n for n,h in hashes.items() if all(h[k] == origin[k] for k in h)]
    require(len(matches) == 1, "Missing or ambiguous original")
    original = matches[0]
    other, = set(names) - {original}
    require(hashes[other] == repeat and all(repeat[k] != origin[k] for k in repeat),
            "Unexpected or reused second result")
    return raw, origin, original, other, repeat


def reconcile(api, archive, metadata, **job):
    meta = gate.record(checked_bytes(metadata, 8192))
    expected = api.binding(job["revision"], job["run_id"], job["attempt"])
    check_metadata(meta, expected)
    data = checked_bytes(archive, MAX_ZIP)
    require(meta["size"] == len(data) and meta["digest"] == "sha256:"+sha(data), "Wrong artifact")
    files, names = contents(data)
    raw, origin, first, second, repeat = read_pair(files, names)
    with TemporaryDirectory(prefix="oxiranyl-hosted-") as scratch:
        root = Path(scratch).resolve()
        for folder in names:
            for relative in FILES:
                path = root / folder / relative
                path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
                with path.open("xb") as stream:
                    stream.write(files[folder+"/"+relative])
        api.corroborate(root/second, origin | repeat)
        item = api.prepare(raw, hosted=root/first, hosted_repeat=repeat, **job)
    return dict(item, artifactId=meta["artifactId"], artifactDigest=meta["digest"], hostedRepeat=repeat)
