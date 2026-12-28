"""Source audit and synthetic preflight of the frozen BBB eligibility rules.

No cohort reader, chemistry, prediction or release action. A custodian must supply
canonical linkage keys from a separately reviewed process. A component count
is a clustering diagnostic and cannot establish effective sample size.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path

LINKS = ("parent", "stereoFamily", "tautomerFamily", "scaffold", "study")
STRATUM = ("species", "assay", "definition", "rule", "time", "units")
MINIMUM = 385


def audit():
    meta = json.loads(Path(__file__).with_name("bbb-intake-093.json").read_text(encoding="utf8"))
    if (meta["admitted"] != 0 or meta["primary"] != "0.24" or
            meta["minimumEffectivePerClass"] != MINIMUM or not meta["sources"]):
        raise ValueError("Unreviewed change to audit scope")
    refs = set()
    for source in meta["sources"]:
        values = source["counts"].values()
        if (not all(type(v) is int and v >= 0 for v in values)
                or sum(values) != source["n"] or source["n"] <= 0
                or not all(source[k].strip() for k in ("rights","overlap","endpoint","decision"))
                or not source["reference"].startswith("https://") or source["reference"] in refs):
            raise ValueError("Inconsistent publication record")
        refs.add(source["reference"])
    return meta


def token(value):
    if not isinstance(value, str):
        return ""
    v = value.strip().casefold()
    return "" if v in {"unknown", "none", "n/a", "na", "not reported", "null", "unresolved", "?", "-"} else v


def link(row, key):
    v = token(row.get(key))
    if key == "study":
        for prefix in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/", "doi:"):
            if v.startswith(prefix):
                v = token(v[len(prefix):])
                if not v.startswith("10.") or "/" not in v or v.endswith("/"):
                    return ""
                break
        if "://" in v or "doi.org/" in v or v.startswith("doi:"):
            return ""
    return v


def preflight(rows):
    """Exercise linkage with synthetic opaque keys, including prior and excluded bridges.

    Rows are assumed to include all relevant history. The caller cannot use the
    result to declare external independence, authorize cohort access or score.
    """
    rows = tuple(rows)
    if not rows:
        raise ValueError("Empty crosswalk")
    roots = {}
    owners = {}
    reasons = defaultdict(set)
    labels = defaultdict(set)
    strata = {}
    def find(k):
        while roots[k] != k:
            roots[k] = roots[roots[k]]
            k = roots[k]
        return k
    for row in rows:
        key = token(row.get("id"))
        if not key or key in roots:
            raise ValueError("Unique record IDs required")
        roots[key] = key
        if row.get("history") != "unseen":
            reasons[key].add("seen or unknown history")
        # Never discard a bridge just because its chemistry or assay failed.
        for field in LINKS:
            value = link(row, field)
            if not value:
                reasons[key].add("incomplete linkage")
                continue
            peer = owners.setdefault((field, value), key)
            a, b = find(key), find(peer)
            roots[max(a,b)] = min(a,b)
        if any(row.get(k) is not True for k in ("rights","identity","eligibleForm")):
            reasons[key].add("unverified rights or chemistry")
        strata[key] = tuple(row[k].strip() if k == "units" and token(row.get(k)) else token(row.get(k))
                            for k in STRATUM)
        if not all(strata[key]) or row.get("endpoint") != "binary-penetration":
            reasons[key].add("incompatible or incomplete endpoint")
        if type(row.get("label")) is not int or row["label"] not in (0,1):
            reasons[key].add("unresolved class")
        else:
            for field in ("parent","tautomerFamily"):
                if value := link(row, field):
                    labels[field, value, strata[key]].add(row["label"])

    blocked = defaultdict(set)
    for row in rows:
        key = token(row["id"])
        if any(len(labels[k,link(row,k),strata[key]]) > 1 for k in ("parent","tautomerFamily")):
            reasons[key].add("discordant class")
        blocked[find(key)].update(reasons[key])

    # A missing linkage key can hide an edge anywhere, including to prior use.
    incomplete = any("incomplete linkage" in r for r in reasons.values())
    disposition = []
    by_class = defaultdict(lambda: [set(), Counter()])
    by_study = defaultdict(Counter)
    study_components = defaultdict(set)
    seen = set()
    for row in sorted(rows, key=lambda r: token(r["id"])):
        key = token(row["id"])
        group = find(key)
        reason = sorted(blocked[group])
        parent = (strata[key], link(row,"parent"))
        if incomplete:
            reason.append("incomplete crosswalk")
        if reason:
            status = "held"
        elif parent in seen:
            status = "duplicate"
        else:
            status = "provisional"
            seen.add(parent)
            slot = by_class[strata[key],row["label"]]
            slot[0].add(parent)
            slot[1][group] += 1
        study = link(row,"study") or "unresolved"
        by_study[study][status] += 1
        study_components[study].add(group)
        disposition.append(dict(id=row["id"], component=group, status=status, reasons=reason))
    if len(disposition) != len(rows):
        raise ValueError("Lost record during linkage")
    support = []
    for stratum in sorted(set(strata.values())):
        for label in (0,1):
            parents, groups = by_class[stratum,label]
            support.append(dict(stratum=dict(zip(STRATUM,stratum)), label=label,
                                parents=len(parents), components=len(groups),
                                parentsPerComponent=dict(sorted(groups.items())),
                                minimumParentShortfall=max(0, MINIMUM-len(parents))))
    studies = [dict(study=k,counts=dict(sorted(v.items())),rows=sum(v.values()),
                    components=sorted(study_components[k])) for k,v in sorted(by_study.items())]
    return dict(rows=disposition, studies=studies, counts=dict(Counter(r["status"] for r in disposition)),
                support=support, independentValidation=False, effectiveN=None)


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, ensure_ascii=False))
