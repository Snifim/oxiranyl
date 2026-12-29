"""Self-contained print view of an exact read-only comparison. No scripts or remote resources."""
from html import escape


def text(value):
    if value is None or value == "":
        return "—"
    if isinstance(value, float):
        value = f"{value:.5g}"
    return escape(str(value))


def table(title, columns, rows):
    head = "".join(f"<th scope=col>{text(c)}</th>" for c in columns)
    body = "".join("<tr>"+"".join(f"<td>{text(v)}</td>" for v in row)+"</tr>" for row in rows)
    if not body:
        return ""
    return f"<table><caption>{text(title)}</caption><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def render(report):
    out = ["""<!doctype html><html lang=en><meta charset=utf-8>
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name=viewport content="width=device-width,initial-scale=1"><title>Oxiranyl · Series evidence</title>
<style>
:root{color-scheme:light dark}body{font:15px/1.48 -apple-system,system-ui,sans-serif;max-width:1100px;margin:auto;padding:4%;overflow-wrap:anywhere}
header,section{border-top:1px solid #8888;padding:18px 0}header{border-top:4px solid}
h1,h2{letter-spacing:-.03em;margin:0 0 .35em}small{display:block;margin:.4em 0}h3,caption{font-size:1.05em;text-align:left;font-weight:600}
table{border-collapse:collapse;width:100%;margin:20px 0;font-size:14px;font-variant-numeric:tabular-nums}
th,td{padding:8px 6px;text-align:left;border-bottom:1px solid #8886;vertical-align:top}
thead,aside{background:#8881}aside{border-left:3px solid #888;padding:10px 16px}tr{break-inside:avoid}
@media print{body{padding:0;color:black;background:white;font-size:11pt}table{font-size:9pt}section{break-before:page}caption,h2,h3{break-after:avoid}}
</style><body><header>OXIRANYL &nbsp; / &nbsp; DEVELOPMENT STUDY<h1>Series evidence</h1>"""]
    add = out.append
    states = report["states"]
    add(f'<strong>{text(states[0]["title"])}</strong> · revision {text(report["rev"])} · {len(states)} states')
    add(f'<small>Project {text(report["project"])} · measurement anchor {text(report["reference"])}</small>')
    add(f'<aside>{text(report["limits"])}</aside></header>')
    add(table("Selected states in order",
              ["Name","Charge","Measurements","Archives","Linked poses","MD batches","Saved BBB"],
              [(s["name"],s["properties"].get("formal_charge"),len(s["assays"]),s["counts"]["archives"],
                s["counts"]["linkedPoses"],s["counts"]["batches"],
                (s["bbb"] or {}).get("label") or (s["bbb"] or {}).get("status")) for s in states]))
    sar = report.get("sar") or {}
    if sar:
        add(f'<h3>Measurement context · {text(sar["scope"])}</h3>')
        add(" · ".join(text(k)+" "+text(v) for k,v in (sar.get("context") or {}).items()))
        if sar["withheld"]:
            add(f'<aside>{text(sar["withheld"])}</aside>')
    pair = report.get("contrast")
    if pair:
        add(f'<h3>A → B · {text(states[0]["name"])} → {text(states[1]["name"])}</h3>')
        if pair["activity"]:
            a=pair["activity"]
            add(f'<p>Δp{text(a["endpoint"])} {text(a["delta"])} · {text(a["readings"][0])} → {text(a["readings"][1])}</p>')
        else:
            add("<aside>Activity difference withheld. "+text(" ".join(pair["reasons"]))+"</aside>")
        add(table("Computed descriptors",["Descriptor","A","B","B − A"],
                  ((d["key"],d["a"],d["b"],d["delta"]) for d in pair["descriptors"])))
        add(f'<small>{text(pair["limits"])}</small>')
    add("<p>Pose agreement compares different starts of the same chemical state at matching search seeds. "
        "First compares rank one. Closest uses all returned rank pairs and can improve with more poses. "
        "Both use symmetry-aware heavy-atom RMSD in the receptor frame, without fitting. "
        "A distance ≤2 Å measures proximity. A supplied reference can test recovery only if it is valid and in the same frame. Its independence is unverified.</p>")
    decisions={r["id"]:r["disposition"] for r in sar.get("ledger",[])}
    for idx,s in enumerate(states,1):
        e=s["evidence"]
        b=s["bbb"] or {}
        add(f'<section><h2>{idx} · {text(s["name"])}</h2><small>State {text(s["state"])} · record {s["record"]}</small>')
        add(f'<p>{text(s["canonical"])}</p><small>Source SHA-256 {text(s["source"])}</small>')
        for note in s["warnings"]:
            add(f'<strong>{text(note)}</strong>')
        if e["actions"]:
            add("<aside><strong>Review next</strong><ul>"+"".join(f'<li>{text(note)}</li>' for note in e["actions"])+"</ul></aside>")
        d=e["decisions"]
        add(f'<p>{text(d["activity"])} · {d["paired"]} paired · {d["excluded"]} excluded in selected context</p>')
        if b:
            add(f'<p>BBB support · {text(d["fit"])} · {text(d["domain"])}. Similarity cannot establish independence or exposure.</p>')
        add(table("Experimental records",["Target","Endpoint","Reading","Material / scope","Assay / conditions","Source","Use"],
                  ((a["row"]["target"],a["row"]["endpoint"],a["label"],
                    f'{a["row"]["material"]} · {a["row"]["scope"] or "state"}',
                    f'{a["row"]["assay"]} · {a["row"]["conditions"]}',a["row"]["source"],
                    decisions.get(a["id"],"No anchor")) for a in s["assays"])))
        if b:
            add(table("Latest saved BBB report · uncalibrated, state-specific",["Status","Label","Raw","Similarity","Policy minimum","Source parent","Fit overlap","Reason"],
                      [(b.get(k) for k in ("status","label","score","similarity","domainThreshold","sourceParent","usedForFit","reason"))]))
            add(f'<small>Saved result {text(b.get("id"))} · model {text(b.get("model"))}</small>')
        lookup = {a["id"]:i for i,a in enumerate(s["archives"],1)}
        for i,a in enumerate(s["archives"],1):
            add(f'<h3>Study {i} · start {a["embeddingSeed"]} · {text(a["id"])}</h3>')
            add(f'<small>Archive {text(a["archive"])}<br>Receptor {text(a["receptor"])}<br>Search {text(a["search"])}</small>')
            add(f'<p>Center {text(a["center"])} Å · side {text(a["side"])} Å</p>')
            add(f'<p>History use · {text(a["historyUse"])}. Archive-specific results below retain original counts.</p>')
            if a["coordinateReview"]:
                add("<aside>Modeled or alternate coordinates. Inspect the study recipe before interpretation.</aside>")
            if a.get("comparisonHold"):
                add("<aside>"+text(a["comparisonHold"])+"</aside>")
            if a["referenceSHA256"]:
                add(f'<p>Reference {text(a["referenceSHA256"])} · first hits {text(a["topHits"])} · any hits {text(a["anyHits"])}</p>')
            add(table("Search accounting",["Run","Seed","Status","Returned"],
                      ((t["run"],t["seed"],t["status"],t["count"]) for t in a["attempts"])))
            if any("proximity" in pose for pose in a["poses"]):
                add(table("Model heavy atoms · geometric screen only · no bond or clash assigned",
                          ["Run.rank","Nearest receptor","Ligand pose atom","Distance Å","Residues ≤4 Å"],
                          ((pose["id"],v["protein"],v["ligand"],round(v["nearest"],3),v["residues"])
                           for pose in a["poses"] if (v:=pose.get("proximity")))))
            for pose in a["poses"]:
                for batch in pose["batches"]:
                    for view in batch["snapshots"]:
                        add(table(f'Pose {pose["id"]} · batch {batch["key"]} · revision {view["revision"]}',
                                  ["K","Seed","Status","Samples","Diagnostics"],
                                  ((r["temperature"],r["seed"],r["status"],r.get("samples"),
                                    "Historical, readings unavailable" if view["historical"] else " · ".join(r.get("flags",[])))
                                   for r in view["runs"])))
        for r in e["recovery"]:
            add(table(f'Study {lookup[r["archive"]]} · reference recovery ≤2 Å · {r["top"]} of {r["planned"]} first · {r["lower"]} lower only',
                      ["Seed","Outcome","Status","First","RMSD Å","Nearest","RMSD Å"],
                      ((t["seed"],t["outcome"],t["status"],t.get("leader"),t.get("leaderRmsd"),t.get("best"),t.get("bestRmsd")) for t in r["rows"])))
        for m in e["md"]["batches"]:
            add(table(f'Batch {m["id"]} · distinct unflagged seeds in first saved view · repeat coverage {"recorded" if m["repeatCoverage"] else "unresolved"}',
                      ["Temperature K","Seeds"], ((c["temperature"],c["seeds"]) for c in m["coverage"])))
            if m["issues"]:
                add(f'<aside>Batch {text(m["id"])} · {text(" · ".join(m["issues"]))}</aside>')
        g=e["agreement"]
        if lookup:
            add(f'<h3>Start agreement · {g["inputs"]} distinct search inputs · {g["groups"]} compatible groups</h3>')
            add(f'<p>{g["raw"]} raw schedule entries · {g["planned"]} unique planned searches · {g["finished"]} completed once · {g["held"]} withheld for history</p>')
            for h in g["histories"]:
                if len(h["ids"])>1:
                    add("<p>Duplicate search input in studies "+", ".join(str(lookup[k]) for k in h["ids"])+
                        " · representative "+str(lookup.get(h["representative"],"none"))+" · "+text(h["reason"])+"</p>")
        for pair in g["pairs"]+g["withheld"]:
            title=f'Studies {lookup[pair["a"]]} and {lookup[pair["b"]]} · starts {pair["startA"]} and {pair["startB"]}'
            if "reason" in pair:
                add(f'<p>{text(title)} · {text(pair["reason"])}</p>')
                continue
            add(table(f'{title} · {pair["paired"]}/{pair["planned"]} seeds paired · {pair["top"]} first and {pair["any"]} closest within 2 Å',
                      ["Seed","Poses A / B","First Å","Closest Å","Closest run.rank A / B"],
                      ((r["seed"],f'{r["countA"]} / {r["countB"]}',r.get("leader"),r.get("minimum"),
                        f'{r["poseA"]} / {r["poseB"]}' if "poseA" in r else "Missing") for r in pair["rows"])))
            if "reference" in pair:
                add(table(f'Same reference · {pair["sharedMiss"]} agreeing first pairs with both outside 2 Å',
                          ["Seed","First A Å","First B Å","Closest pair A Å","Closest pair B Å","Best A Å","Best B Å"],
                          ((r["seed"],r.get("firstA"),r.get("firstB"),r.get("closestA"),r.get("closestB"),r.get("bestA"),r.get("bestB")) for r in pair["rows"])))
                add(f'<p>Among {pair["any"]} closest pairs within 2 Å, both recover the reference in {pair["jointRecovery"]} and both miss in {pair["closestMiss"]}. Best is the independent minimum to the reference within each search.</p>')
        add("</section>")
    return "".join(out)+"</body></html>"
