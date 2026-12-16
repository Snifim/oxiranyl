import hashlib
import json
import platform

from . import __version__
from .intake import inspect


def report_files(path, raw, records):
    model = dict(
        input=path.name, sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw),
        archive="source" + path.suffix.lower(), records=records,
        chemflow=__version__, python=platform.python_version(), schema=1,
        configuration="offline-structure/2" if records and "format" in records[0] else "offline-v2000/1", validation="Supported layout checks passed",
        evidence=["references.md#scope"],
        limitations=["No chemical validation, modeling or predictions"],
        endpoints={name: "unassessed" for name in (
            "biochemical inhibition", "cellular effects", "ADMET", "CNS exposure",
            "therapeutic efficacy")},
    )
    body = json.dumps(model, indent=2, sort_keys=True) + "\n"
    markdown = "# ChemFlow inspection\n\n## Input, checks and limitations\n\n~~~json\n" + body + "~~~\n"
    return {model["archive"]: raw, "report.json": body.encode(), "report.md": markdown.encode()}


def generate(path, output):
    raw, records = inspect(path)
    files = report_files(path, raw, records)
    output.mkdir(parents=True, exist_ok=False)
    for name, content in files.items():
        with (output / name).open("xb") as stream:
            stream.write(content)
