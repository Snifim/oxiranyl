"""Dependency-free validation and canonical archive primitives."""
import hashlib
import json
import math


def check(ok, message):
    if not ok:
        raise ValueError(message)


def finite_float(token):
    value = float(token)
    mantissa = token.lower().partition("e")[0]
    check(math.isfinite(value) and (value != 0 or not any(c in "123456789" for c in mantissa)),
          "Number outside supported precision.")
    return value


def view_digest(result):
    # Hash the rendering inputs too, including the complete residue / atom labels.
    data={key:result[key] for key in ("model","poses","bonds","center","size","outputSHA256")}
    if result.get("viewVersion")==2:
        data["viewVersion"] = 2
    return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


BBB_PARTS = ("neighbors", "transport", "candidate", "research")
TRANSPORT = ("pampa", "pgp", "bcrp", "logBB", "kpuu")


def bbb_extras(result, requested, providers):
    """Lazy providers. The primary decision is already fixed before entry."""
    check(type(requested) is list and all(k in BBB_PARTS for k in requested)
          and len(set(requested)) == len(requested), "Unknown or repeated BBB component.")
    states = result["components"] = {k: "Not requested" for k in BBB_PARTS}
    for key in requested:
        if result["status"] == "Withheld":
            states[key] = "Withheld"
            continue
        try:
            fields = providers[key]()
        except (ImportError, OSError, RuntimeError, ValueError):
            states[key] = "Unavailable"
            continue
        check(not fields.keys() & result.keys(), "BBB component overwrote a result.")
        result.update(fields)
        states[key] = "Available"
    return result


def validate_bbb_components(data):
    legacy = data.get("schema") == "oxiranyl-bbb/4"
    error = "Inconsistent BBB section or missing evidence."
    check(legacy or data.get("schema") == "oxiranyl-bbb/5", error)
    states = data.get("components")
    if legacy:
        check(states is None and all(k not in data for k in ("neighbors", "transport", "candidate")), error)
    else:
        check(type(states) is dict and set(states) == set(BBB_PARTS) and "panel" not in data, error)
        for k, status in states.items():
            keys = ("logD74", "research091") if k == "research" else (k,)
            check(status in ("Not requested", "Available", "Withheld", "Unavailable")
                  and all((name in data) == (status == "Available") for name in keys), error)
            if data["status"] == "Withheld":
                check(status in ("Not requested", "Withheld"), error)
            else:
                check(status != "Withheld", error)
    if not legacy and states["research"] == "Available":
        check(all(isinstance(data[k], dict) for k in ("research091", "logD74")), error)
    if data["status"] == "Withheld":
        check(all(data.get(k) is None for k in ("panel","score","label","research091","logD74")), error)
        return
    for k in (("panel",) if legacy else ("neighbors","transport","candidate")):
        if not legacy and states[k] != "Available":
            continue
        p = data.get(k)
        check(type(p) is dict and p.get("schema") == "oxiranyl-bbb-panel/1", error)
        if legacy and p.get("status") == "Withheld":
            check(bool(p.get("reason")) and p.get("outputs") is None and p.get("label") is None
                  and "neighbors" not in p, error)
            continue
        outputs = p.get("outputs")
        expected = set(TRANSPORT if legacy or k == "transport" else ())
        if legacy or k == "candidate":
            expected.add("bbb")
        check(p.get("status") == "Exploratory" and type(outputs) is dict and set(outputs) == expected, error)
        if not legacy and k != "candidate":
            check(p.get("label") is None, error)
        refs = p.get("neighbors", [])
        check(type(refs) is list and len(refs) == (3 if legacy or k == "neighbors" else 0), error)
        for item in refs:
            check(type(item) is dict and type(item.get("logBB")) in (int,float)
                  and math.isfinite(item["logBB"]) and type(item.get("similarity")) in (int,float)
                  and 0 <= item["similarity"] <= 1 and bool(item.get("smiles"))
                  and item.get("sameGraph") is (item["smiles"] == data["smiles"]), error)
        for name, item in outputs.items():
            check(type(item) is dict and all(type(item.get(f)) in (int,float) and 0 <= item[f] <= 1
                  for f in ("similarity","floor"))
                  and item.get("supported") is (item["similarity"] >= item["floor"]), error)
            value = item.get("value")
            if item["supported"] or name == "bbb":
                check(type(value) in (int,float) and math.isfinite(value) and
                      (name == "logBB" or (value > 0 if name == "kpuu" else 0 <= value <= 1)), error)
            else:
                check(value is None, error)


def require_diagnostics(log, leg, equil, step):
    """Check only progress on a live checkpoint. Archived analysis remains read-only."""
    error = "Missing or invalid equilibration diagnostics. Production or resume blocked."
    check(type(equil) is int and 25 <= equil <= 1_000_000 and type(leg) is int
          and leg >= 0 and type(step) is int and step >= 0 and type(log) is list, error)
    planned = [(index, phase, t)
               for index in range(leg + 1)
               for phase, start in (("NVT", 0), ("NPT", equil))
               for slot in range(1, 11)
               if (t := start + (slot * equil + 9) // 10) <= (step if index == leg else 2 * equil)]
    check(len(log) == len(planned), error)
    for row, target in zip(log, planned, strict=True):
        check(isinstance(row, dict) and type(row.get("leg")) is int and type(row.get("step")) is int
              and (row["leg"], row.get("phase"), row["step"]) == target, error)
        for key in ("potential", "kelvin", "volume", "density", "bar"):
            value = row.get(key)
            check(type(value) in (int, float) and math.isfinite(value)
                  and (key in ("potential", "bar") or value > 0), error)
