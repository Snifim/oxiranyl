"""Offline academic source reconciliation. Local row-level audit never ships."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem
from benchmarks.expand_bbb import (atlas, components, family, ft, legacy, packed,
                                   pinned, PINS, skeleton, src)
from chemflow.custom import check

PLAN = "01b49e03d271f2c60f6c1e66100eea04daa4ab9e7f149fb4c63fdddcd20dd87d"
LEDGER = "c71709f19b032952f47113b65604cc3451656a428cbdb8e44bb7cf52904d173b"
SOURCES = "6c1f14002dee832be35efc6b77c9d105fc9a97b71e9489d3bc8ec169d7617ce8"


def digest(x):
    return sha256(x.encode()).hexdigest()


def dispositions(records, families, groups, conflicts, unresolved, blocked):
    seen = set()
    reasons = {}
    for i, row in sorted(enumerate(records), key=lambda item: item[1]):
        p = row[2]
        if families[p] in conflicts:
            reason = "discordantFamily"
        elif families[p] in unresolved:
            reason = "unresolvedFamily"
        elif groups[p] in blocked:
            reason = "archivedLink"
        elif p in seen:
            reason = "duplicateParent"
        else:
            reason = "retained"
            seen.add(p)
        reasons[i] = reason
    return [reasons[i] for i in range(len(records))]


def audit(old, folder, ledger):
    pinned(Path("docs/bbb-092-plan.md"), PLAN)
    sources = json.loads(pinned(Path("benchmarks/bbb-sources.json"), SOURCES))
    pins = json.loads(pinned(Path("benchmarks/atlas-091.json"), PINS))
    data = json.loads(pinned(ledger, LEDGER))
    records = [r for r, _ in data["records"]]
    for name in ("bbb_martins.tab", "B3DB.tsv"):
        pinned(old/name, sources[name]["sha256"])
    martins, _ = legacy.read_table(old/"bbb_martins.tab", True)
    b3, _ = legacy.read_table(old/"B3DB.tsv", False)
    locked = legacy.filtered(b3, Counter(), set(martins), {r[0][3] for r in martins.values()})
    protected = {r[0] for r in locked}
    check(len(protected) == 1424, "Historical roster changed")
    observations = []
    studies = {(e["source"], int(e["row"])): e["sourceStudy"]
               for e in data["ledger"]["observations"] if e["endpoint"] == "bbb"}
    for name, srcrows in (("bbb_martins.tab", martins), ("B3DB.tsv", b3)):
        for key, rows in srcrows.items():
            for idx, s, y, g, _ in rows:
                observations.append(dict(source=name, row=idx, state=s, label=y, parent=digest(key),
                                         scaffold=g, study=studies[name, idx],
                                         protected=name == "B3DB.tsv" and idx in protected))
    unsupported = []
    for key, row, y in atlas(folder, pins, "qualitative"):
        try:
            s = src.accepted(row["smiles"])
            check(src.accepted(row["canonical_smiles"]) == s, "Identity disagreement")
            p, g = ft.identity(Chem.MolFromSmiles(s))
        except (ValueError, RuntimeError):
            unsupported.append(key)
            continue
        observations.append(dict(source="Atlas", row=key, state=s, label=y, parent=p,
                                 scaffold=g, study=None, protected=False))
    by_parent = defaultdict(lambda: defaultdict(set))
    for o in observations:
        by_parent[o["parent"]][o["source"]].add(o["label"])
    shared = {p: x for p, x in by_parent.items() if "Atlas" in x and len(x) > 1}
    conflicts = {p for p, x in shared.items() if len(set.union(*x.values())) > 1}
    affected = conflicts & {r[2] for r in records}
    check((len(shared), len(conflicts), len(affected)) == (3292, 190, 49), "Conflict audit drift")
    print("Shared conflicts reconciled", len(conflicts), len(affected), flush=True)
    # Tautomer links govern exclusion. Broader chemical links govern partitioning only.
    links, chem, unresolved, memo = [], [], set(), {}
    for o in observations:
        p, g, s = o["parent"], o["scaffold"], o["state"]
        if s not in memo:
            mol = legacy.FRAGMENT.choose(Chem.MolFromSmiles(s))
            canonical = Chem.MolToSmiles(mol)
            try:
                t, h = family(canonical)
            except (ValueError, RuntimeError):
                t, h = None, None
            memo[s] = (t, h, skeleton(canonical))
        t, h, sk = memo[s]
        row = ["p:"+p]
        if t is None:
            unresolved.add(p)
        else:
            row.append("p:"+t)
        chem.append(row)
        # B3DB stores multiple R-number references separated by pipes.
        study = ["study:"+k for k in (o["study"] or "").split("|") if k]
        links.append(row + ["g:"+g, sk] + (["g:"+h] if h is not None else []) + study)
    def mapping(keys):
        return {o["parent"]: digest(root) for o, root in zip(observations, components(keys), strict=True)}
    families, groups = mapping(chem), mapping(links)
    labels = defaultdict(set)
    for o in observations:
        labels[families[o["parent"]]].add(o["label"])
    bad = {f for f, v in labels.items() if len(v) > 1}
    blocked = {groups[o["parent"]] for o in observations if o["protected"]}
    reasons = dispositions(records, families, groups, bad, {families[p] for p in unresolved}, blocked)
    good = [(r, groups[r[2]]) for r, reason in zip(records, reasons, strict=True) if reason == "retained"]
    kept = {r[2] for r, _ in good}
    check(len(kept) == len(good) and not kept & affected and not {g for _, g in good} & blocked,
          "Partition or quarantine failure")
    for r, _ in good:
        check(ft.identity(Chem.MolFromSmiles(r[0])) == (r[2], r[3]) and
              labels[families[r[2]]] == {r[1]}, "State or label mismatch")
    summary = dict(original=len(records), shared=len(shared), discordant=len(conflicts),
                   withinSource=sum(any(len(v)>1 for v in shared[p].values()) for p in conflicts),
                   betweenUnanimousSources=sum(all(len(v)==1 for v in shared[p].values()) for p in conflicts),
                   retainedBefore=len(affected), retainedAfter=len(affected & kept),
                   archived=len(protected), unresolvedParents=len(unresolved),
                   atlasUnresolved=len(unsupported), unknownStudy=sum(not o["study"] for o in observations),
                   observations=len(observations), dispositions=dict(Counter(reasons)),
                   groups=len({g for _, g in good}), sources=dict(Counter(r[4] for r, _ in good)))
    return dict(summary=summary, observations=observations, unsupported=unsupported,
                families=families, groups=groups, reasons=reasons, records=good, plan=PLAN, ledger=LEDGER)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for name in ("old", "atlas", "ledger", "output"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    result = audit(args.old, args.atlas, args.ledger)
    with args.output.open("xb") as file:
        file.write(packed(result))
    print(result["summary"])
