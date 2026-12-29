"""Recheck the saved scalar records in a v2 project index. No simulation imports."""
import math

from .project_assays import check

CHANNELS = {"ps", "kelvin", "bar", "volume", "density", "potential", "rmsd"}
LATE = {"tailMeanK", "tailMeanBar", "densityChangePct"}
FIELDS = LATE | {"offsetK", "halfChangeK", "tailSamples", "flags"}


def number(x):
    return type(x) in (int,float) and -1e308 < x < 1e308


def near(x, y):
    return number(x) and math.isfinite(y) and abs(x-y) <= 1e-6


def readings(plan, leg, rows):
    eq = plan["equil"]
    expected = {eq + (i*eq+9)//10 for i in range(6,11)}
    previous = eq
    late = []
    check(type(rows) is list, "Expected NPT readings.")
    for row in rows:
        check(type(row) is dict and set(row) == {"leg","phase","step","kelvin","bar","density"}
              and type(row["leg"]) is int and row["leg"] == leg and row["phase"] == "NPT"
              and type(row["step"]) is int and previous < row["step"] <= 2*eq,
              "Invalid NPT reading order or identity.")
        check(number(row["kelvin"]) and 0 < row["kelvin"] < 1000 and number(row["bar"])
              and number(row["density"]) and row["density"] > 0, "Invalid NPT reading.")
        previous = row["step"]
        if previous in expected:
            late.append(row)
    return late


def production(plan, traces, mean):
    n = plan["intervals"]
    dt = (plan["steps"] // n) * plan["timestepFs"]
    check(type(traces) is dict and set(traces) == CHANNELS
          and all(type(t) is list and len(t) == n+1 and all(map(number,t)) for t in traces.values()),
          "Missing or invalid production samples.")
    check(all(abs(ps-i*dt*0.001) < 1e-8 for i,ps in enumerate(traces["ps"]))
          and min(traces["volume"]) > 8 and min(traces["density"]) > 0 and min(traces["rmsd"]) >= 0
          and all(0 < k < 1000 for k in traces["kelvin"]), "Invalid production grid or values.")
    trace = traces["kelvin"]
    half = len(trace)//2
    avg = math.fsum(trace)/len(trace)
    check(near(mean,avg), "Saved temperature mean differs from the samples.")
    return avg, (math.fsum(trace[-half:])-math.fsum(trace[:half]))/half


def verify(doc, row, leg):
    """Check the exact producer bytes first. Local consistency cannot authenticate the producer."""
    from .projects import decode, digest, encode

    text = row["screenRecord"]
    check(type(text) is str and digest(text) == row["recordSHA256"], "Changed diagnostic record.")
    rec = decode(text)
    fixed = dict(key=doc["key"],revision=doc["viewRevision"],plan=doc["plan"],leg=leg,
                 temperature=row["temperature"],seed=row["seed"],diagnostics=row["diagnostics"])
    check(type(rec) is dict and set(rec) == set(fixed) | {"npt","traces","meanK"}
          and all(encode(rec[k]) == encode(v) for k,v in fixed.items()), "Diagnostic record identity mismatch.")
    plan = doc["plan"]
    late = readings(plan,leg,rec["npt"])
    count = row["observed"]["late"]
    check(type(count) is int and count == len(late), "Incorrect late NPT count.")
    avg, drift = production(plan,rec["traces"],rec["meanK"])
    offset = avg-row["temperature"]
    change = None
    if len(late)==5:
        first = late[0]["density"]
        change = 100*(late[-1]["density"]-first)/first
        check(math.isfinite(change), "Invalid late density change.")

    diag = row["diagnostics"]
    flags = []
    missing = diag is None or len(late)<5
    if diag is not None:
        check(type(diag) is dict and set(diag)==FIELDS and type(diag["flags"]) is list
              and all(type(v) is str and v.strip() for v in diag["flags"])
              and type(diag["tailSamples"]) is int and 0 <= diag["tailSamples"] <= 5
              and near(diag["offsetK"],offset) and near(diag["halfChangeK"],drift),
              "Invalid production diagnostics.")
        flags = diag["flags"]
        if diag["tailSamples"] == 5:
            check(all(diag[k] is None or number(diag[k]) for k in LATE), "Invalid late NPT fields.")
            missing = missing or any(diag[k] is None for k in LATE)
            # An inherited summary may survive missing phase readings. Never use
            # those late values or treat the reported count as observed evidence.
            if not missing:
                check(all(near(late[-1][k], rec["traces"][k][0]) for k in ("kelvin","bar","density")),
                      "NPT end and production sample zero differ.")
                check(near(diag["densityChangePct"],change)
                      and near(diag["tailMeanK"],sum(r["kelvin"] for r in late)/5)
                      and near(diag["tailMeanBar"],sum(r["bar"] for r in late)/5),
                      "Late NPT record differs from the readings.")
        else:
            check(diag["tailSamples"] == len(late) and all(diag[k] is None for k in LATE),
                  "NPT count or missing values disagree.")
        # Ignore only roundoff at equality. A summary rounded to the limit
        # cannot erase a warning required by the underlying observations.
        required = []
        if plan["equil"] * plan["timestepFs"] < 50000:
            required.append("Preparation below 50 ps per stage")
        if abs(offset)>5+1e-10 or abs(diag["offsetK"])>5:
            required.append("Mean temperature outside ±5 K")
        if diag["tailSamples"] < 5:
            required.append(f"Late NPT unavailable · {len(late)} of 5 required readings saved")
        elif not missing and (abs(change)>2+1e-10 or abs(diag["densityChangePct"])>2):
            required.append("Late density change above 2%")
        check(set(required).issubset(flags), "Missing required equilibration flags.")

    status = ("Incomplete diagnostics" if missing else
              "Review flags" if flags else "Recorded")
    check(row["status"] == status, "Status differs from saved readings.")
    return dict(temperature=row["temperature"],seed=row["seed"],samples=len(rec["traces"]["ps"]),
                late=len(late),flags=flags,flagsAvailable=diag is not None,status=status,
                recordSHA256=row["recordSHA256"])
