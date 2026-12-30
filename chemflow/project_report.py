"""Read one project revision without running a search or a trajectory."""
from html import escape
from collections import defaultdict

from . import project_links as links, projects as pr
from .project_assays import check

# Reserve space for escaped HTML, the JSON envelope and the worker pipe.
MAX_PROJECTION = 8_000_000


def reference(item):
    check(type(item.get("imported", False)) is bool, "Invalid import status.")
    return dict(id=item["id"], created=item["created"], blob=item["blob"],
                imported=item.get("imported", False))


def usage(saved, imported):
    """For an already verified summary. A link never contains a resumable system."""
    reason = None
    if imported or saved["imported"]:
        reason = "Imported origin unverified"
    elif saved["historical"]:
        reason = "Historical summary without readings"
    elif not saved["runs"] or saved["complete"] != len(saved["runs"]):
        reason = "Incomplete schedule"
    else:
        groups = defaultdict(set)
        for row in saved["runs"]:
            if (row["status"] != "Recorded" or row.get("flagsAvailable") is not True
                    or row.get("flags") != [] or row.get("late") != 5):
                reason = "Review warnings or missing diagnostics"
                break
            groups[row["temperature"]].add(row["seed"])
        if not reason and (sum(map(len, groups.values())) != len(saved["runs"])
                           or min(map(len, groups.values())) < 2):
            reason = "Need distinct replicate seeds per temperature"
    return dict(view=True, resume=False, compare=reason is None, reason=reason)


def snapshot(item, doc, summary):
    runs = summary.get("runs")
    if runs is None:
        # A /1 document contains claims about diagnostics, without underlying readings.
        runs = []
        for row in doc["rows"]:
            run = {k: row[k] for k in ("temperature", "seed", "status")}
            if run["status"] != "Pending":
                diag = row["diagnostics"] or {}
                run.update(samples=row["observed"]["samples"], flagsAvailable="flags" in diag,
                           flags=diag.get("flags", []))
            runs.append(run)
    return dict(**reference(item), revision=summary["revision"], analysis=doc["analysisVersion"],
                complete=summary["complete"], historical="runs" not in summary, runs=runs)


def checked_study(item, state, children, get, batches, account):
    info, spec, archive = pr.read_archive(get(item["blob"]))
    check(links.matches(state, spec) and pr.encode(info) == pr.encode(item["summary"]),
          "Archive or ligand changed. Check the original study.")
    attempts = [{k: a[k] for k in ("run", "seed", "status", "count")} for a in archive["attempts"]]
    account([reference(item), info, attempts])
    poses = [dict(pose, batches=[]) for pose in info["poses"]]
    check(len({p["id"] for p in poses}) == len(poses) == sum(a["count"] for a in attempts),
          "Incomplete or ambiguous pose inventory.")
    for child in children:
        doc = pr.decode(get(child["blob"]))
        summary = links.verify_evidence(doc, lambda: archive)
        check(pr.encode(child["summary"]) == pr.encode(summary), "Saved MD summary differs from its record.")
        pose = pr.by_id(poses, summary["pose"])
        key = summary["key"]
        identity = pr.digest(links.immutable_batch(doc))
        if key not in batches:
            prep = doc["source"]["preparationRecord"]
            batch = dict(key=key, preparation=summary["preparation"], build=doc["originalBuild"],
                         field=prep.get("field"), notes=prep.get("notes"), snapshots=[])
            account(batch)
            batches[key] = (identity, set(), batch)
            pose["batches"].append(batch)
        expected, revisions, batch = batches[key]
        check(identity == expected and summary["revision"] not in revisions,
              "Batch key conflict or repeated revision. Review the linked records.")
        revisions.add(summary["revision"])
        saved = snapshot(child, doc, summary)
        saved["usage"] = usage(saved, item.get("imported", False))
        account(saved)
        batch["snapshots"].append(saved)
    return dict(**reference(item), archive=info["archive"], receptor=info["receptor"],
                model=info["model"], attempts=attempts, poses=poses)


def check_source(state, get):
    from .molecules import read, identity
    b = state["binding"]
    text = get(b["sourceSHA256"])
    if state["original"] != b["sourceSHA256"]:
        check(pr.smiles_mol(get(state["original"])) == text, "Converted ligand differs from the original.")
    raw = text.encode()
    _, graphs = read(raw, b["suffix"])
    i = b["record"]
    check(type(i) is int and 0 <= i < len(graphs)
          and pr.encode(identity(raw, b["suffix"], i, graphs[i])) == pr.encode(b),
          "Ligand graph no longer matches its source.")


def build(project, state, get):
    remaining = MAX_PROJECTION

    def account(value):
        nonlocal remaining
        remaining -= len(pr.encode(value).encode())
        check(remaining >= 0, "Study history too large. Export individual records.")

    binding = state["binding"]
    check_source(state, get)
    rows = project["results"]
    check(len({r["id"] for r in rows}) == len(rows), "Duplicate saved result ID.")
    studies, linked, batches = {}, defaultdict(list), {}
    for item in rows:
        if item["state"] != state["id"] or item["kind"] not in ("study", "evidence"):
            continue
        archive = item["summary"]["archive"]
        if item["kind"] == "study":
            check(archive not in studies, "Repeated docking archive.")
            studies[archive] = item
        else:
            linked[archive].append(item)
    check(linked.keys() <= studies.keys(), "Missing docking archive for this state.")
    archives = [checked_study(item, state, linked[key], get, batches, account) for key, item in studies.items()]
    for item in rows:
        if item["state"] != state["id"]:
            check(not (item["kind"] == "evidence" and item["summary"]["key"] in batches)
                  and not (item["kind"] in ("study", "evidence") and item["summary"]["archive"] in studies),
                  "Another state shares this archive or batch key.")
    poses = [p for a in archives for p in a["poses"]]
    counts = dict(archives=len(archives), poses=len(poses), linkedPoses=sum(bool(p["batches"]) for p in poses),
                  batches=len(batches), revisions=sum(len(revs) for _, revs, _ in batches.values()))
    return dict(schema="oxiranyl-study-report/1", project=project["id"], title=project["name"],
                rev=project["rev"], archived=project["archived"], state=state["id"], name=state["name"],
                original=state["original"], source=binding["sourceSHA256"], record=binding["record"]+1,
                counts=counts, archives=archives)


def html(r):
    def h(x):
        return escape(str(x))

    def count(n, singular, plural):
        return f"{n} {singular if n == 1 else plural}"

    counts = r["counts"]
    out = ["""<!doctype html><html lang="en"><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Oxiranyl · Saved study links</title><style>
:root{color-scheme:light dark}body{font:1rem/1.55 system-ui;margin:auto;max-width:52rem;
padding:4%;overflow-wrap:anywhere}article,section{border-top:1px solid #8888;margin-top:1.4em}
small{display:block}h2,h3,h4,h5,small{break-after:avoid}h5{font-size:1rem;margin-bottom:0}li,p{break-inside:avoid}
@media print{:root{color-scheme:light}body{font-size:10pt;padding:0}}</style><body>""",
           f'<h1>{h(r["name"])} · Saved studies</h1>',
           f'<p>{h(r["title"])} · revision {r["rev"]}{" · archived" if r["archived"] else ""}<br>',
           f'Project {h(r["project"])} · State {h(r["state"])} · Record {r["record"]}</p>',
           f'<small>Source SHA-256 {h(r["source"])}<br>Original SHA-256 {h(r["original"])}</small>',
           f'<h2>{count(counts["archives"], "archive", "archives")} · {counts["linkedPoses"]} of {count(counts["poses"], "pose", "poses")} linked</h2>',
           f'<p>{count(counts["batches"], "MD batch", "MD batches")} · {count(counts["revisions"], "saved revision", "saved revisions")}</p>',
           '<p>Saved links in registry order. Revisions can repeat the same runs. Live progress and original '
           'trajectories were not checked. A Vina score cannot establish affinity. Diagnostics cannot '
           'establish equilibration or convergence. Scientific validity remains unassessed.</p>']
    if not r["archives"]:
        out.append("<p>No saved docking archive for this state.</p>")

    def provenance(item):
        imported = " · Imported, origin unverified" if item["imported"] else ""
        out.append(f'<small>Linked {h(item["created"])}{imported} · ID {h(item["id"])}'
                   f'<br>File SHA-256 {h(item["blob"])}</small>')

    for a in r["archives"]:
        out.append(f'<article><h2>Archive {h(a["archive"])}</h2>')
        provenance(a)
        out.append(f'<small>Receptor {h(a["receptor"])}<br>Model {h(a["model"])}</small><ul>')
        for t in a["attempts"]:
            out.append(f'<li>Run {t["run"]} · Docking seed {t["seed"]} · {h(t["status"])} · {count(t["count"], "pose", "poses")}</li>')
        out.append('</ul>')
        for p in a["poses"]:
            out.append(f'<section><h3>Run {p["run"]} · Pose {p["rank"]} · Vina {h(p["score"])} kcal/mol</h3>'
                       f'<small>Pose ID {h(p["id"])}</small>')
            if not p["batches"]:
                out.append("<p>No saved MD link</p>")
            for b in p["batches"]:
                out.append(f'<h4>Batch {h(b["key"])} · {count(len(b["snapshots"]), "saved revision", "saved revisions")}</h4>'
                           f'<small>Prepared in {h(b["build"])} · {h(b["field"] or "Force field unavailable")}'
                           f'<br>Preparation {h(b["preparation"])}</small>')
                if b["notes"] is None:
                    out.append("<p>Preparation warnings unavailable</p>")
                for note in b["notes"] or []:
                    out.append(f'<p>{h(note)}</p>')
                for index, s in enumerate(b["snapshots"], 1):
                    scope = "Historical summary · readings unavailable" if s["historical"] else "Saved readings rechecked"
                    out.append(f'<h5>Link {index} of {len(b["snapshots"])} · {scope} · {s["complete"]} of {len(s["runs"])} complete</h5>'
                               f'<small>Analysis {h(s["analysis"])} · Revision {h(s["revision"])}</small>')
                    provenance(s)
                    why = s["usage"]["reason"]
                    comparison = ("Comparison withheld · " + h(why) if why else
                                  "Descriptive replicate comparison only · equilibrium unproven")
                    out.append(f"<p>View saved summary · Resume requires original checkpoint · {comparison}</p>")
                    out.append("<ul>")
                    for run in s["runs"]:
                        out.append(f'<li>{h(run["temperature"])} K · MD seed {h(run["seed"])} · {h(run["status"])}')
                        if run["status"] != "Pending":
                            out.append(f' · {h(run["samples"])} samples')
                            if "late" in run:
                                out.append(f' · {run["late"]} of 5 late NPT readings')
                            if not run["flagsAvailable"]:
                                out.append(" · Warnings unavailable")
                            for flag in run["flags"]:
                                out.append(f'<br>{h(flag)}')
                            if "recordSHA256" in run:
                                out.append(f'<small>Record SHA-256 {h(run["recordSHA256"])}</small>')
                        out.append(f'<small>Batch {h(b["key"])} · Link {index} · {h(s["revision"][:8])}</small></li>')
                    out.append("</ul>")
            out.append("</section>")
        out.append("</article>")
    return "".join(out)+"</body></html>"
