"""Project-scoped, bounded receptor × ligand × starting conformer campaigns."""
import signal

from . import project_assays, project_links, project_report, projects as pr, research
from .project_assays import check


def selection(items, ids, limit):
    check(type(ids) is list and 1 <= len(ids) <= limit and all(type(k) is str for k in ids)
          and len(set(ids)) == len(ids), "Check selection size and duplicate IDs.")
    return [pr.by_id(items, k) for k in ids]


def assays(project, state):
    out = []
    for a in project["assays"]:
        r = a["row"]
        if r["state"] == state["id"]:
            project_assays.validate(r, {state["id"]}, historical=True)
            out.append(dict(id=a["id"], row=r, label=research.measurement(r)))
    return out


def archive_data(project, item, get):
    check(item["kind"] == "study", "Choose a portable docking study.")
    info, spec, data = pr.read_archive(get(item["blob"]))
    state = pr.by_id(project["states"], item["state"])
    check(project_links.matches(state, spec) and pr.encode(info)==pr.encode(item["summary"]),
          "The study does not match its source.")
    return data


def saved_bbb(project, state, get):
    """Check only the newest saved decision for the exact state. Never substitute a different form."""
    item = next((r for r in reversed(project["results"])
                 if r["kind"]=="bbb" and r["state"]==state["id"]), None)
    if not item:
        return None
    row=project_report.reference(item)
    if row["imported"]:
        return dict(row,status="Historical import",reason="Recompute locally before comparison.")
    try:
        payload=pr.decode(get(item["blob"]))
        summary=pr.result_summary("bbb",payload,state)
        check(pr.encode(summary)==pr.encode(item["summary"]), "Changed BBB result.")
    except (ValueError, KeyError, TypeError, AttributeError, IndexError, OSError, RuntimeError):
        return dict(row,status="Evidence withheld",reason="Latest report failed verification.")
    return dict(row,**summary,version="0.24")


def contrast(rows, sar=None):
    """Ordered state comparison. Only the project-wide adjudication may supply a point."""
    import math
    a, b = rows
    descriptors = []
    for key in ("molar_mass_g_mol", "clogp", "tpsa_A2", "formal_charge", "hbd", "hba",
                "rotatable_bonds", "rings", "fractionCSP3"):
        x, y = (s["properties"].get(key) for s in rows)
        if all(type(v) in (int, float) and math.isfinite(v) for v in (x, y)):
            descriptors.append(dict(key=key, a=x, b=y, delta=y-x))
    result = dict(a=a["state"], b=b["state"], descriptors=descriptors, reasons=[],
                  activity=None, transformation=None, scope=None,
                  limits="B minus A. Descriptive measurements only. No error propagation or mechanism inferred.")
    reasons = result["reasons"]
    if any(s["warnings"] for s in rows):
        reasons.append("Review chemistry warnings before comparing activity.")
    if a["canonical"] == b["canonical"]:
        reasons.append("The two records have the same chemical graph.")
    if not sar:
        reasons.append("Choose a reference measurement to compare activity.")
        return result
    result["scope"] = sar["scope"]
    result["reference"] = sar["reference"]
    if sar["scope"] == "compound" and a["compound"] == b["compound"]:
        reasons.append("Two states of the same compound cannot supply two compound measurements.")
    if sar["withheld"]:
        reasons.append(sar["withheld"])
    points = []
    for label, state in zip("AB", rows):
        sid = state["state"]
        primary = {item["id"] for item in sar["ledger"] if item["state"] == sid
                   and item["role"] == "primary" and item["scope"] == sar["scope"]}
        matches = [r for r in sar["rows"] if r["state"] == sid and r["id"] in primary]
        if len(primary) != 1 or len(matches) != 1:
            reasons.append(f"{label} needs one eligible primary point. Check exclusions and replicates.")
            continue
        point = matches[0]
        check(any(o["id"] == point["id"] and o["row"] == point["row"] for o in state["assays"])
              and point["row"]["state"] == sid and research.potency(point["row"]) == point["y"],
              "Series point lost its observation.")
        points.append(point)
    if reasons:
        return result
    x, y = points
    ids = [x["id"], y["id"]]
    delta = y["y"] - x["y"]
    result["activity"] = dict(ids=ids, endpoint=sar["context"]["endpoint"],
                              a=x["y"], b=y["y"], delta=delta,
                              tenfold=research.tenfold(x["row"], y["row"]),
                              readings=[research.measurement(r["row"]) for r in points])
    # Existing structural pairs are sorted by potency, not the requested A/B order.
    for item in sar.get("pairs", []):
        if set(item["ids"]) == set(ids):
            change = item["change"]
            if change and item["ids"] != ids:
                change = [change[0], change[2], change[1]]
            result["transformation"] = dict(tanimoto=item["tanimoto"], change=change,
                                             cliff=item["cliff"], ambiguous=item["ambiguous"])
            break
    return result


def comparison(project, job, get):
    """Join exact stored observations and verified pose links without estimating affinity."""
    rows = []
    remaining = project_report.MAX_PROJECTION
    for state in selection(project["states"], job["states"], 12):
        r = project_report.build(project, state, get)
        r.update(parent=state["parent"], compound=state["compound"], canonical=state["canonical"], properties=state["properties"],
                 warnings=state["warnings"], assays=assays(project,state), bbb=saved_bbb(project,state,get))
        for a in r["archives"]:
            item = pr.by_id(project["results"], a["id"])
            raw = archive_data(project,item,get)
            review, ana = raw["review"], raw["analysis"]
            a.update(embeddingSeed=review.get("embeddingSeed",1700),
                     preparation=review["ligandPDBQTSHA256"], atomMapUnique=review["sourceMap"]["unique"],
                     search=review["searchSHA256"], settings=review["settings"],
                     center=review["center"], side=review["size"], families=ana["families"],
                     topHits=ana.get("rankOneHits"), anyHits=ana.get("anyHits"))
            if not ana["rows"]:
                a["unavailable"] = ana.get("reason","Pose families unavailable")
                continue
            for pose, detail in zip(a["poses"], ana["rows"], strict=True):
                check(pose["id"] == detail["id"], "Pose rank mismatch.")
                pose.update(detail)
        remaining -= len(pr.encode(r).encode())
        check(remaining >= 0, "Series too large. Select fewer states.")
        rows.append(r)
    out = dict(schema="oxiranyl-series/1", project=project["id"], rev=project["rev"], states=rows,
               limits="Measurements retain material and scope. RMSD hits use geometry only. "
                      "Seeds and saved revisions are not independent systems. Scores do not establish affinity.")
    sar = None
    if job.get("reference"):
        ref = pr.by_id(project["assays"],job["reference"])
        check(ref["row"]["state"] in job["states"], "Choose a selected reference state.")
        # Resolve duplicates across the complete project before subsetting.
        analysis = pr.research_report(project,dict(state=ref["row"]["state"],reference=ref["id"]),get)
        sar = analysis["sar"]
        out["sar"] = dict(context=sar["context"], scope=sar["scope"], withheld=sar["withheld"],
                          ledger=[r for r in sar["ledger"] if r["state"] in job["states"]])
    if len(rows) == 2:
        out["contrast"] = contrast(rows, sar)
    check(len(pr.encode(out).encode()) <= project_report.MAX_PROJECTION,
          "Series too large. Select fewer states.")
    return out


def prepare(project, job, get, tasks):
    from .mac_study import process
    from .study_plan import settings
    check(project["archived"] is False, "Restore the project before scheduling searches.")
    states = selection(project["states"], job["states"],12)
    templates = selection(project["results"],job["templates"],4)
    count = job["starts"]
    check(type(count) is int and 1<=count<=3, "Use one to three embedding seeds.")
    opts = settings(job["settings"])
    cells = len(states)*len(templates)*count
    check(cells<=12 and cells*opts["runs"]<=36, "Limit each campaign to 12 combinations and 36 searches.")
    report = dict(schema="oxiranyl-campaign/1",project=project["id"],rev=project["rev"],
                  settings=opts, states=[], templates=[], cells=[])
    saved = {}
    for state in states:
        project_report.check_source(state,get)
        report["states"].append(dict(origin=project_links.origin(project,state),
            label=state["name"], canonical=state["canonical"], warnings=state["warnings"],
            observations=[a["id"] for a in assays(project,state)]))
    for item in project["results"]:
        if item["kind"]=="study" and item["state"] in job["states"]:
            d = archive_data(project,item,get)
            if all(a["status"]=="complete" for a in d["attempts"]):
                saved[item["state"],d["review"]["review"]] = item["id"]
    seen = set()
    size = 0
    for item in templates:
        d = archive_data(project,item,get)
        p, files = d["review"], d["inputs"]
        key = pr.digest(pr.encode([p["receptorSHA256"],p["center"],p["size"]]))
        check(key not in seen, "Repeated receptor and box. Select a single copy.")
        seen.add(key)
        common = {k:p[k] for k in ("modelIndex","originalSHA256","center","size","site","anchor")}
        common.update({k:files[k] for k in ("protein","coordinates","receptor")})
        common.update(portable=True,settings=opts,reference="",sameFrame=False)
        if p["site"]=="atom":
            common["atomIndex"]=p["atomIndex"]
        scope = d["model"].get("receptorScope")
        if scope:
            common["receptorSelection"]=scope["selection"]
        report["templates"].append(dict(id=item["id"], archive=d["archiveSHA256"], box=p["center"],
            side=p["size"], receptor=p["receptorSHA256"], scope=scope, excluded=p["excluded"],
            site=p["site"],anchor=p["anchor"],atomIndex=p.get("atomIndex"),
            component=d["model"]["components"][p["anchor"]] if p["site"]=="component" else None))
        size += sum(len(files[k].encode()) for k in ("coordinates","receptor"))
        for state in states:
            b = state["binding"]
            text = get(b["sourceSHA256"])
            size += len(text.encode())
            check(size<=96_000_000, "Campaign inputs exceed 96 MB. Use smaller batches.")
            for seed in range(1700,1700+count):
                cell = dict(template=item["id"], state=state["id"], embeddingSeed=seed)
                report["cells"].append(cell)
                draft = dict(common,action="study_review", ligand=text,record=b["record"],
                             suffix=b["suffix"],embeddingSeed=seed)
                try:
                    review = process(draft)
                except ValueError as exc:
                    cell.update(status="Blocked",reason=str(exc)[:200])
                    continue
                check(review["receptorSHA256"]==p["receptorSHA256"] and
                      review["modelSHA256"]==p["modelSHA256"], "Receptor changed. Review it again.")
                cell.update(review=review["review"],formula=review["formula"],charge=review["charge"],
                            mapped=review["sourceMap"]["unique"],prepared=review["ligandPDBQTSHA256"])
                prior = saved.get((state["id"],cell["review"]))
                if prior:
                    cell.update(status="Saved",result=prior)
                else:
                    cell.update(status="Ready")
                    if tasks is not None:
                        tasks.append((cell, draft))
    report["searches"] = opts["runs"]*sum(c["status"]=="Ready" for c in report["cells"])
    report["review"] = pr.digest(pr.encode(report))
    return report


def run(job, root):
    """Release the read snapshot before any engine work. Commit one checked archive per job."""
    from .mac_study import process
    check(job.get("confirmed") is True, "Review and authorize the campaign first.")
    tasks = []
    receipt = pr.dispatch(dict(job,op="campaign_plan"),root,_tasks=tasks)["campaign"]
    check(tasks and receipt["review"]==job.get("review"), "Campaign changed. Review again.")
    pid, rev = receipt["project"], receipt["rev"]
    ledger = [dict(c, status="Pending") if c["status"]=="Ready" else dict(c) for c in receipt["cells"]]
    pending = [c for c in ledger if c["status"]=="Pending"]
    stopped = False
    def cancel(*_):
        nonlocal stopped
        stopped = True
    previous = signal.signal(signal.SIGTERM,cancel)
    try:
        for (cell, draft), row in zip(tasks,pending,strict=True):
            if stopped:
                break
            result = process(dict(draft,action="study_dock",confirmed=True,
                                  review=cell["review"],_campaignStop=lambda: stopped,_cancelCampaign=cancel))
            if any(a["status"]=="cancelled" or a["status"]=="skipped" for a in result["attempts"]):
                stopped = True
            saved = pr.dispatch(dict(op="attach",project=pid,rev=rev,target=cell["state"],
                                     text=pr.encode(result)),root)
            rev = saved["current"]["rev"]
            row.update(status=result["status"], archive=result["archiveSHA256"],
                       attempts=[{k:a[k] for k in ("status","count","run","seed","error")}
                                 for a in result["attempts"]])
    finally:
        signal.signal(signal.SIGTERM,previous)
    reply = pr.dispatch(dict(op="catalog",project=pid),root)
    reply.update(op="campaign_run", campaign=dict(plan=receipt,ledger=ledger,throughRevision=rev),
                 message="Stopped. Review again to skip completed studies." if stopped else
                         "Campaign finished. Check the ledger for failed or blocked combinations.")
    return reply
