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
