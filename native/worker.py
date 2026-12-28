"""One explicit operation over stdin/stdout. No server or shared session."""
import base64
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

# The Mac file worker is launched with -I and a fixed script inside the app.
# Only its own packaged modules are added to the isolated interpreter.
BUNDLED = sys.flags.isolated and "__file__" in globals()
if BUNDLED:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
else:
    from chemflow import custom, studies
from chemflow.intake import records_from_bytes
from chemflow.report import report_files


def dispatch(job):
    action = job["action"]
    if BUNDLED and action == "project":
        from contextlib import redirect_stdout
        from chemflow.projects import dispatch as project, encode
        with redirect_stdout(sys.stderr):
            root = Path.home() / "Library/Application Support/Oxiranyl/Projects"
            return encode(project(job, root)).encode()
    if BUNDLED and action.startswith("study_"):
        from contextlib import redirect_stdout
        with redirect_stdout(sys.stderr):
            if action == "study_motion":
                from chemflow.dynamics import process
            else:
                from chemflow.mac_study import process
            return json.dumps(process(job), allow_nan=False, ensure_ascii=False, separators=(",", ":")).encode()
    if BUNDLED and action not in ("report", "bundle", "properties", "preview", "scheme"):
        raise ValueError("Unsupported bundled file operation")
    if not BUNDLED and action in custom.TOOLS:
        if action != "dock":
            return custom.execute(json.dumps(job).encode())
        model = json.loads(custom.execute(json.dumps(dict(job, action="structure")).encode()))
        result = json.loads(custom.execute(json.dumps(job).encode()))
        if result["source"]["sha256"] != model["sha256"]:
            raise ValueError("Mismatched receptor frame")
        result["model"] = model
        return json.dumps(result).encode()
    if action == "benchmark":
        if job.get("confirmed") is not True or job["type"] not in ("docking", "bbb"):
            raise ValueError("Review the benchmark first")
        studies.execute(job["type"])
        return studies.latest(job["type"]).read_bytes()
    if action == "grid":
        return studies.grid(job["probe"], job["run"])
    path = Path(job["name"])
    if path.name != job["name"]:
        raise ValueError("Expected a filename only")
    raw = base64.b64decode(job["bytes"], validate=True)
    if not 0 < len(raw) <= 8 * 1024 * 1024:
        raise ValueError("Choose a file up to 8 MiB")
    if action == "scheme":
        from chemflow.scheme import scheme_json
        return scheme_json(raw, path.suffix.lower())
    graphs = None
    if BUNDLED or action == "preview":
        from chemflow.molecules import read, preview
        records, graphs = read(raw, path.suffix.lower())
        if action == "preview":
            return preview(records, graphs, job.get("index"), raw, path.suffix)
    else:
        records = records_from_bytes(raw, path.suffix.lower())
    if action == "properties":
        from chemflow.properties import properties_json
        return properties_json(path, raw, records, graphs)
    files = report_files(path, raw, records)
    if action == "bundle":
        archive = io.BytesIO()
        with ZipFile(archive, "w") as z:
            for name, content in files.items():
                z.writestr(name, content)
        return json.dumps({"zip": base64.b64encode(archive.getvalue()).decode()}).encode()
    if action != "report":
        raise ValueError("Unsupported operation")
    return files["report.json"]


if __name__ == "__main__":
    if BUNDLED and sys.argv[1:] in (["--solvent"], ["--solvent-check"]):
        from contextlib import redirect_stdout
        with redirect_stdout(sys.stderr):
            from chemflow.dynamics.solvent_runs import serve
            serve(sys.stdin.buffer, sys.__stdout__.buffer, sys.argv[1]=="--solvent-check")
        sys.exit(0)
    if BUNDLED and sys.argv[1:] == ["--refinement"]:
        from contextlib import redirect_stdout
        with redirect_stdout(sys.stderr):
            from chemflow.dynamics.refinement import serve
            serve(sys.stdin.buffer, sys.__stdout__.buffer)
        sys.exit(0)
    try:
        reply = dispatch(json.load(sys.stdin.buffer))
    except (ValueError, OSError, KeyError, ImportError, RuntimeError) as exc:
        reply = json.dumps({"error": str(exc)[:240] if isinstance(exc, ValueError)
                            else "Check the local tools and public inputs."}).encode()
    except Exception:
        reply = json.dumps({"error": "Input could not be processed. Check structure and format."}).encode()
    sys.stdout.buffer.write(reply)
