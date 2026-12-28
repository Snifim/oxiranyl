"""Opt-in, invented BBB accounting exercise. No cohort reader or models.

Run from the repository root only with fresh authorization for synthetic checks.
The fictional custodian and analyst are simulated in one process. No signatures,
independent data, performance conclusions or permission to promote can result.
"""
import argparse
from dataclasses import dataclass
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import platform
import random
import re

from benchmarks.bbb_intake import MINIMUM, STRATUM, link, preflight, token
from benchmarks.bbb_reporting import decision, fingerprint, paired

DRAWS = 10_000
SEED = 260
ARMS = ("primary", "candidate")
MOCK_PREVALENCE = 0.60  # Fixed invented development fraction, never estimated on the examples.
RULES = {
    "primary": dict(negative=0.45, positive=0.70, similarity=0.2177754677754678),
    "candidate": dict(negative=0.35, positive=0.70, similarity=0.21428571428571427),
}
MODELS = {
    "primary": "459471e03d007af59f6d005457f46987a3dfedaa3d1d1ee1b4e4682a806964ea",
    "candidate": "f304f8f6c687c2f2364a3c5b533d254f106060310bbc2434dc6e426e9813ab0b",
}


def require(condition, issue):
    if not condition:
        raise ValueError(issue)


def check_protocol():
    # Public rule metadata only. Neither model is opened or called.
    base = Path(__file__).resolve().parents[1] / "benchmarks"
    for arm, version, key in (("primary", "024", "forest"), ("candidate", "025", "bundle")):
        public = json.loads((base / f"mac-bbb-{version}.json").read_bytes())
        require(public[key] == MODELS[arm] and public["rule"] == RULES[arm], "Frozen rule mismatch")


def opaque(value):
    return isinstance(value, str) and re.fullmatch(r"mock-[0-9]{3}", value)


# The two invented endpoints are declared before screening. They may never
# contribute to a pooled contrast, even if they share parents or components.
STRATA = (("fictional", "mock", "mock", "mock", "mock", "mock"),
          ("fictional", "other", "mock", "mock", "mock", "mock"))
PROTOCOL = fingerprint([MODELS, RULES, SEED, DRAWS, MOCK_PREVALENCE, STRATA])


def screen(rows, batch="mock-001"):
    """Mock custodian only. The first return value alone goes to the analyst."""
    require(opaque(batch) and all(opaque(r["id"]) and opaque(r["object"]) for r in rows),
            "Use invented IDs")
    ledger = preflight(rows)  # Always link the entire history before filtering.
    parents = {}
    for row in rows:
        parent = link(row, "parent")
        require(parents.setdefault(row["object"], parent) == parent,
                "Conflicting parent for identical object")
    original = {r["id"]:r for r in rows}
    groups = {s:[] for s in STRATA}
    representatives = {}
    objects = {}
    for entry in ledger["rows"]:
        key = entry["id"]
        r = original[key]
        s = tuple(r[k].strip() if k == "units" and token(r.get(k)) else token(r.get(k))
                  for k in STRATUM)
        entry.update(stratum=dict(zip(STRATUM, s)), representative=None)
        if entry["status"] == "held":
            continue
        require(s in STRATA, "Unexpected eligible stratum")
        parent = (s, link(r, "parent"))
        if entry["status"] == "provisional":
            representatives[parent] = key
            groups[s].append((key,r["label"],entry["component"]))
            objects[key] = r["object"]  # Stand-in for structure bytes.
        entry["representative"] = representatives[parent]
        require(original[representatives[parent]]["object"] == r["object"],
                "Duplicate structure mismatch")
    # No hashes of labels, source rows or component membership in this view.
    plan = dict(scope="fictional-v2", batch=batch, objects=objects,
                ids=sorted(objects), protocolDigest=PROTOCOL)
    return plan, ledger, groups


@dataclass(frozen=True)
class Witness:
    """Private, simulated prior record. An external custodian is still required."""
    batch: str
    source: str
    pair: str


def witness(rows, plan, receipts):
    require(plan == screen(rows, plan["batch"])[0] and set(receipts) == set(ARMS),
            "Wrong batch or missing receipt")
    return Witness(plan["batch"], fingerprint(sorted(rows,key=lambda r:r["id"])),
                   fingerprint([plan, receipts]))


def valid_number(value):
    return type(value) in (int, float) and 0 <= value <= 1


def freeze(plan, arm, rows):
    """Input rows contain only opaque ID, score and that arm's similarity."""
    require(arm in ARMS and set(plan) == {"scope","ids","objects","batch","protocolDigest"}
            and plan["scope"] == "fictional-v2" and opaque(plan["batch"])
            and sorted(plan["objects"]) == plan["ids"] and all(opaque(k) for k in plan["objects"].values())
            and plan["protocolDigest"] == PROTOCOL, "Unexpected plan")
    require(plan["ids"] and all(opaque(k) for k in plan["ids"])
            and plan["ids"] == sorted(set(plan["ids"])), "Invalid roster")
    for row in rows:
        require(type(row) is dict and set(row) == {"id","score","similarity"}
                and opaque(row["id"]), "Unexpected prediction fields")
        score, similarity = row["score"], row["similarity"]
        require((score is None or valid_number(score)) and
                (valid_number(similarity) or score is similarity is None), "Invalid prediction")
    ordered = sorted(rows, key=lambda r:r["id"])
    require([r["id"] for r in ordered] == plan["ids"], "Changed, duplicate or missing prediction")
    seen = {}
    for r in ordered:
        value = r["score"], r["similarity"]
        require(seen.setdefault(plan["objects"][r["id"]], value) == value,
                "Different predictions for identical object")
    return fingerprint(dict(plan=plan, arm=arm, rule=RULES[arm], model=MODELS[arm], predictions=ordered))


def ratio(n, total):
    return n/total if total else None


def difference(a, b):
    return None if a is None or b is None else b-a


def scored(pairs, bins=False):
    """Rank ties split credit. All finite common scores enter, including deferrals."""
    groups = defaultdict(Counter)
    parts = [[] for _ in range(10)]
    for y, s in pairs:
        groups[s][y] += 1
        if bins:
            parts[min(9, int(s*10))].append((y,s))
    negatives = positives = twice_wins = 0
    for s in sorted(groups):
        n, p = groups[s][0], groups[s][1]
        twice_wins += (2*negatives+n)*p
        negatives += n
        positives += p
    result = dict(auc=ratio(twice_wins, 2*negatives*positives),
                  brier=ratio(math.fsum((s-y)**2 for y,s in pairs), len(pairs)))
    if bins:
        result["tenths"] = [dict(index=i, n=len(part), sparse=len(part)<30,
            observed=ratio(sum(y for y,_ in part), len(part)),
            predicted=ratio(math.fsum(s for _,s in part), len(part))) for i,part in enumerate(parts)]
    return result


def rates(rows, index):
    counts = Counter((r[1], r[index]) for r in rows)
    tn, fp, dn = (counts[0,c] for c in range(3))
    fn, tp, dp = (counts[1,c] for c in range(3))
    pos, neg = tp+fn+dp, tn+fp+dn
    return dict(eligibleFPR=ratio(fp, neg), eligibleTNR=ratio(tn, neg), eligibleRecall=ratio(tp, pos),
                precision=ratio(tp, tp+fp), coverage=ratio(tp+tn+fp+fn, pos+neg),
                negativeCoverage=ratio(tn+fp,neg), positiveCoverage=ratio(tp+fn,pos),
                calledSensitivity=ratio(tp,tp+fn), calledSpecificity=ratio(tn,tn+fp))


def metrics(rows):
    common = [r for r in rows if r[4] is not None and r[5] is not None]
    arms = [dict(rates(rows,i+2), **scored([(r[1],r[i+4]) for r in common])) for i in range(2)]
    return dict(primary=arms[0], candidate=arms[1],
                delta={k:difference(arms[0][k],arms[1][k]) for k in arms[0]})


def interval(draws):
    require(len(draws)==DRAWS, "Lost bootstrap draw")
    values = sorted(v for v in draws if v is not None)
    require(all(math.isfinite(v) for v in values), "Nonfinite statistic")
    def quantile(q):
        # Linear interpolation on the zero-based sorted sample.
        k = (len(values)-1)*q
        i = int(k)
        return values[i] + (k-i)*(values[math.ceil(k)]-values[i])
    return dict(defined=len(values), undefined=DRAWS-len(values),
                bounds=[quantile(.025),quantile(.975)] if len(values)*20>=19*DRAWS else None)


def paired_draw(grouped, keys, rng):
    """Sample as many components as observed, retaining each member of every draw."""
    return [row for _ in keys for row in grouped[rng.choice(keys)]]


def independent_support(rows, arm, metric):
    """Necessary replication only. Never infer effective n from group counts."""
    if arm == "delta":
        return min(independent_support(rows, a, metric) for a in ARMS)
    idx = ARMS.index(arm)+2
    selected = rows
    if metric in {"brier", "auc"}:
        selected = [r for r in rows if None not in r[4:]]
    elif metric == "precision":
        selected = [r for r in rows if r[idx] == 1]
    elif metric in {"calledSensitivity", "calledSpecificity"}:
        selected = [r for r in rows if r[idx] != 2]
    if metric in {"eligibleFPR", "eligibleTNR", "negativeCoverage", "calledSpecificity"}:
        selected = [r for r in selected if r[1] == 0]
    if metric in {"eligibleRecall", "positiveCoverage", "calledSensitivity"}:
        selected = [r for r in selected if r[1] == 1]
    if metric == "auc":
        return min(len({r[0] for r in selected if r[1] == y}) for y in (0,1))
    return len({r[0] for r in selected})


def availability(rows, label):
    selected = [r for r in rows if r[1] == label]
    counts = Counter((r[4] is not None, r[5] is not None) for r in selected)
    return dict(label=label, eligible=len(selected), common=counts[True,True],
                primaryOnly=counts[True,False], candidateOnly=counts[False,True],
                bothFailed=counts[False,False])


def calibration_bins(rows, arm):
    result = scored([(r[1], r[arm+4]) for r in rows], True)
    for part in result["tenths"]:
        sizes = Counter(r[0] for r in rows if min(9,int(r[arm+4]*10)) == part["index"])
        largest = max(sizes.values(), default=0)
        part.update(components=len(sizes), largestComponent=largest,
                    majorityFromOneComponent=2*largest > part["n"])
    return result


def bootstrap(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row[0]].append(row)
    keys = sorted(grouped)
    rng = random.Random(SEED)
    samples = {arm:defaultdict(list) for arm in (*ARMS, "delta")}
    for _ in range(DRAWS):
        # Repeated draws of a component repeat every parent, in both arms.
        batch = paired_draw(grouped, keys, rng)
        for arm, result in metrics(batch).items():
            for key, value in result.items():
                samples[arm][key].append(value)
    out = {}
    for arm, stats in samples.items():
        out[arm] = {}
        for metric, values in stats.items():
            ci = interval(values)
            support = independent_support(rows, arm, metric)
            if support < 2:
                ci["bounds"] = None
            out[arm][metric] = ci
    return out


def checks(results, intervals):
    c = results["candidate"]
    ci = intervals["delta"]["eligibleFPR"]["bounds"]
    # Show both denominators. Which sensitivity governs must be independently
    # resolved before external labels are disclosed.
    tests = {"upperDeltaFPRBelowZero":ci is not None and ci[1]<0}
    for key, limit in (("precision",.85), ("eligibleFPR",.20), ("coverage",.75),
                       ("eligibleRecall",.80), ("calledSensitivity",.80)):
        value = c[key]
        tests[key] = value is not None and (value <= limit if key=="eligibleFPR" else value >= limit)
    return tests


def reveal(rows, forecasts, receipts, prior):
    """Verify the entire fictional batch before computing any stratum."""
    check_protocol()
    plan, ledger, groups = screen(rows, prior.batch)
    require(witness(rows, plan, receipts) == prior, "Changed prior lock or contamination")
    require(set(forecasts) == set(ARMS), "Missing or unexpected arm")
    for arm in ARMS:
        require(freeze(plan, arm, forecasts[arm]) == receipts[arm], "Changed commitment")
    predictions = {arm:{r["id"]:r for r in forecasts[arm]} for arm in ARMS}
    strata = []
    for s, truth in groups.items():
        report = _analyze(truth, predictions) if truth else None
        strata.append(dict(stratum=dict(zip(STRATUM,s)), eligible=len(truth), report=report,
                           status="invented" if truth else "no eligible parents"))
    return dict(plan=plan, receipts=receipts, disposition=ledger, strata=strata,
                promotionAllowed=False, independentValidation=False)


def assess(rows, forecasts, receipts, prior):
    exercise = reveal(rows, forecasts, receipts, prior)
    first, other = exercise.pop("strata")
    require(first["eligible"] and not other["eligible"], "Use separate stratum reports")
    return dict(exercise, stratum=first["stratum"], **first["report"])


def _analyze(truth, predictions):
    calls = {arm:[] for arm in ARMS}
    joined = []
    for key, y, group in truth:
        scores = []
        for arm in ARMS:
            r = predictions[arm][key]
            calls[arm].append((key,y,group,*decision(r["score"],r["similarity"],RULES[arm])))
            scores.append(r["score"])
        joined.append((group,y,calls["primary"][-1][3],calls["candidate"][-1][3],*scores))
    transitions = paired(truth, calls["primary"], calls["candidate"])
    results = metrics(joined)
    for arm, name in zip(ARMS, ("baseline","candidate")):
        for metric, value in results[arm].items():
            if metric not in ("auc","brier"):
                require(value == transitions[name][metric]["rate"], "Unreconciled margin")
    common = [r for r in joined if None not in r[4:]]
    calibration = {arm:calibration_bins(common,i) for i,arm in enumerate(ARMS)}
    controls = {k:scored([(r[1],s) for r in common],True)
                for k,s in (("alwaysNegative",0.),("inventedDevelopmentPrevalence",MOCK_PREVALENCE))}
    controls["alwaysNegative"]["allEligible"] = rates([(r[0],r[1],0) for r in joined],2)
    intervals = bootstrap(joined)
    flags = checks(results, intervals)
    negatives = transitions["trueNegativeClass"]
    change = negatives[0][1]+negatives[2][1]-negatives[1][0]-negatives[1][2]
    require(change == transitions["candidate"]["fp"] - transitions["baseline"]["fp"],
            "Unreconciled error changes")
    cell_reasons = defaultdict(lambda:{arm:Counter() for arm in ARMS})
    for p, c in zip(calls["primary"],calls["candidate"], strict=True):
        key = f"{p[1]}-{p[3]}-{c[3]}"
        for arm, entry in zip(ARMS, (p,c)):
            if entry[4]:
                cell_reasons[key][arm][entry[4]] += 1
    support = []
    for label in (0,1):
        sizes = Counter(group for group,y,*_ in joined if y==label)
        n = sum(sizes.values())
        support.append(dict(label=label, parents=n, components=len(sizes),
                            parentsPerComponent=dict(sorted(sizes.items())),
                            largestFraction=ratio(max(sizes.values(), default=0),n),
                            necessarilyBelowMinimum=n<MINIMUM, minimumParentShortfall=max(0,MINIMUM-n),
                            effectiveSizeVerified=False))
    return dict(schema="oxiranyl-fictional-comparison/1", scope="Invented arithmetic controls only",
                developmentPrimary="0.24", independentValidation=False, promotionAllowed=False,
                custodyVerified=False, effectiveN=None, pairedPower=None, confirmatoryEligible=False,
                classSupport=support, minimumEffectivePerClass=MINIMUM,
                holds=["Invented labels and scores", "No independent custody or external study",
                       "Effective size, component adequacy and paired power unverified",
                       "Sensitivity denominator needs adjudication before disclosure"],
                transitions=transitions, cellReasons=dict(cell_reasons),
                scoreAvailability=[availability(joined,y) for y in (0,1)],
                eligible=len(joined), commonFinite=len(common),
                commonByClass=[sum(r[1]==y for r in common) for y in (0,1)],
                fpToNegative=negatives[1][0], fpToDeferred=negatives[1][2],
                newFPFromNegative=negatives[0][1], newFPFromDeferred=negatives[2][1],
                values=results, deltaDirection="candidate minus primary",
                conditionalIntervals=intervals, bootstrapSeed=SEED, bootstrapDraws=DRAWS,
                intervalUnit="intact fictional component", calibration=calibration,
                intervalScope="Both arms and paired changes only. Baselines and bin summaries are descriptive.",
                rng="Python random.Random.choice over sorted groups", python=platform.python_version(),
                percentile="Linear interpolation at 0.025 and 0.975 times (defined draws minus 1)",
                controls=controls, numericalChecks=flags, missed=[k for k,v in flags.items() if not v])


def fiction(defer_all=False):
    # Four mock studies, one negative and one positive each. Include an agreeing
    # duplicate and a record with unknown history in a separate component.
    # This arbitrary permutation is fixed independently of the fictional labels.
    blind_ids = ("mock-805","mock-104","mock-357","mock-231",
                 "mock-602","mock-015","mock-493","mock-720")
    hidden_labels = (0,0,0,0,1,1,1,1)
    rows = [dict(id=blind_ids[i], object=blind_ids[7-i], label=hidden_labels[i], study=f"paper-{i%4}",
                 parent=f"p-{i}", stereoFamily=f"s-{i}", tautomerFamily=f"t-{i}", scaffold=f"g-{i}",
                 rights=True, identity=True, eligibleForm=True, history="unseen", species="fictional",
                 assay="mock", definition="mock", rule="mock", time="mock", units="mock",
                 endpoint="binary-penetration") for i in range(8)]
    rows.extend([dict(rows[0],id="mock-998"),
                 dict(rows[1],id="mock-999", object="mock-500", parent="prior", stereoFamily="old", tautomerFamily="old",
                      scaffold="old", study="old", history="unknown")])
    plan, _, _ = screen(rows, "mock-002" if defer_all else "mock-001")
    values = dict(primary=[.9,.8,.3,.5,.9,.8,.3,.6], candidate=[.2,.6,.9,.5,.9,.8,.75,None])
    forecasts = {}
    for arm, scores in values.items():
        forecasts[arm] = sorted([dict(id=blind_ids[i], score=s,
                            similarity=.1 if arm=="candidate" and (defer_all or i in (5,7)) else .8)
                          for i,s in enumerate(scores)], key=lambda r:r["id"])
    receipts = {arm:freeze(plan,arm,data) for arm,data in forecasts.items()}
    return rows, forecasts, receipts, witness(rows, plan, receipts)


def display(reports):
    """Project only the two post-disclosure invented reports for the Mac."""
    cases = {}
    for name, report in reports.items():
        keys = ("transitions","values","classSupport","scoreAvailability","cellReasons",
                "eligible","commonFinite","missed","bootstrapDraws","bootstrapSeed",
                "intervalUnit","deltaDirection","conditionalIntervals","holds",
                "calibration","controls","effectiveN","pairedPower")
        cases[name] = {k: report[k] for k in keys}
    return dict(schema="oxiranyl-invented-decisions/1",
                scope="Invented scores and labels only. No models run or external validation.",
                primary="0.24", candidate="0.25", independentValidation=False, promotionAllowed=False,
                controlsOnly=True, rules=RULES, protocolDigest=PROTOCOL, models=MODELS,
                mockPrevalence=MOCK_PREVALENCE, cases=cases)


def examples():
    return {k:assess(*fiction(defer)) for k,defer in
            (("mixed",False),("allCandidateDeferred",True))}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--invented-only", action="store_true", required=True)
    cli.add_argument("--display", action="store_true")
    args = cli.parse_args()
    reports = examples()
    print(json.dumps(display(reports) if args.display else reports,
                     indent=2, sort_keys=True, allow_nan=False))
