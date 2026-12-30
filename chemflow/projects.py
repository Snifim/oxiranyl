"""Offline projects. Only the packaged worker chooses the database location."""
from contextlib import closing
from functools import partial
from datetime import datetime, timezone
import hashlib
import json
import re
from pathlib import Path
import sqlite3
import uuid
from typing import NamedTuple

from .contracts import finite_float

from . import project_assays as assay, project_links as links
from .project_assays import check

FORMAT = "oxiranyl-project/2"
MAX_PORTABLE = 76_000_000
MAX_MANIFEST = 6_000_000
SCHEMA = (
    "CREATE TABLE history(pid TEXT, rev INTEGER, data TEXT, sha TEXT, updated TEXT, change TEXT, PRIMARY KEY(pid,rev))",
    "CREATE TABLE heads(pid TEXT PRIMARY KEY, rev INTEGER, name TEXT, tags TEXT, archived INTEGER, count INTEGER)",
    "CREATE TABLE blobs(sha TEXT PRIMARY KEY, data TEXT)",
)


def encode(data):
    return json.dumps(data, allow_nan=False, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def decode(text):
    def unique(pairs):
        obj = dict(pairs)
        check(len(obj) == len(pairs), "Repeated field in project.")
        return obj

    obj = json.loads(text, object_pairs_hook=unique, parse_float=finite_float, parse_constant=finite_float)
    encode(obj)  # rejects non-finite values, including overflowing exponents
    return obj


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def uid():
    return uuid.uuid4().hex


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def by_id(items, key):
    found = [r for r in items if r["id"] == key]
    check(len(found) == 1, "Select an existing record.")
    return found[0]


def metadata(data, fields):
    out = {}
    for key in fields.split():
        value = data.get(key, "")
        check(type(value) is str and "\0" not in value and len(value) <= (4000 if key == "notes" else 160),
              "Use short names and tags, and notes up to 4,000 characters.")
        out[key] = value.strip()
    check(out.get("name", "ok"), "Enter a name.")
    return out


def source(text, suffix):
    from .molecules import identity, read
    from .properties import _describe
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdMolDescriptors as desc

    data = text.encode()
    records, graphs = read(data, suffix)
    check(1 <= len(records) <= 250, "Import 1–250 records at a time.")
    for i, graph in enumerate(graphs):
        binding = identity(data, suffix, i, graph)
        mol = Chem.Mol(graph)
        check(not Chem.SanitizeMol(mol, catchErrors=True), f"Review valence in record {i+1}.")
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        warnings = []
        if len(Chem.GetMolFrags(mol)) > 1:
            warnings.append("Multiple components")
        if mol.GetStereoGroups():
            warnings.append("Enhanced stereo")
        if any(t.specified != Chem.StereoSpecified.Specified for t in Chem.FindPotentialStereo(mol)):
            warnings.append("Unassigned stereo")
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            warnings.append("Radical")
        try:
            values, _, mass = _describe(None, None, graph)
            values.update(exactMass=mass, rings=desc.CalcNumRings(mol), fractionCSP3=desc.CalcFractionCSP3(mol))
        except ValueError:
            values = dict(formula=desc.CalcMolFormula(mol))
            warnings.append("Descriptors unavailable")
        yield dict(binding=binding, canonical=Chem.MolToSmiles(mol, isomericSmiles=True),
                   rdkit=rdBase.rdkitVersion, warnings=warnings, properties=values,
                   title=records[i]["title"][:160], spatial=mol.GetConformer().Is3D())


def smiles_mol(text):
    from rdkit import Chem
    check(0 < len(text.encode()) < 16000 and len(text.split()) == 1,
          "Enter one SMILES without a title.")
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(text.strip(), params)
    check(mol and 0 < mol.GetNumAtoms() <= 500, "Review SMILES. Use up to 500 atoms.")
    block = Chem.MolToMolBlock(mol, forceV3000=True)
    check(next(source(block, ".mol"))["canonical"] == Chem.MolToSmiles(mol),
          "SMILES did not survive conversion. Import a reviewed MOL.")
    return block


def register(p, job, put):
    name, text = job["filename"], job["text"]
    check(name == Path(name).name and len(name) <= 255 and "\\" not in name, "Invalid file name.")
    suffix = Path(name).suffix.lower()
    original = put(text)
    if suffix == ".smi":
        text, suffix, name = smiles_mol(text), ".mol", name[:-4]+".mol"
        put(text)
    parent = by_id(p["states"], job["parent"]) if job.get("parent") else None
    which = job.get("record")
    check(which is None or type(which) is int, "Check the selected record.")
    added = 0
    selected = None
    for info in source(text, suffix):
        binding = info["binding"]
        if which is not None and binding["record"] != which:
            continue
        same = next((s for s in p["states"] if s["binding"] == binding and s["original"] == original
                     and s["parent"] == (parent["id"] if parent else "")), None)
        if same:
            selected = same["id"]
            continue
        selected = uid()
        p["states"].append(dict(info, id=selected, original=original, filename=name,
            compound=parent["compound"] if parent else uid(), parent=parent["id"] if parent else "",
            name=info["title"].strip() or f"{Path(name).stem[:140]} · {binding['record']+1}",
            lab="", series="", notes="", tags="", created=timestamp()))
        added += 1
    check(selected, "No matching record.")
    return selected, f"{added} new states · exact repeats reused"


def study(text):
    return read_archive(text)[:2]


def read_archive(text):
    from .mac_study import restore
    a = restore(text)
    check(a["schema"] == "oxiranyl-mac-study/3" and a.get("inputs"),
          "Choose a portable v3 study with verified inputs.")
    r = a["review"]
    ligand = a["inputs"]["ligand"]
    check(digest(ligand) == r["ligandSHA256"], "Docking ligand checksum mismatch.")
    info = dict(archive=a["archiveSHA256"], receptor=r["receptorSHA256"], model=r["modelSHA256"],
                poses=[{k: pose[k] for k in ("id", "run", "rank", "score")} for pose in a["poses"]])
    return info, dict(text=ligand, filename="Docked ligand"+r["suffix"], record=r["record"]), a


def result_summary(kind, data, state):
    b = state["binding"]
    if kind == "bbb":
        from rdkit import Chem
        from .custom import checked_ligand
        from .local_bbb import SHA256, POLICY_SHA, CHECK_SHA, BACKBONE, FP, decision, matching_parents
        mol = Chem.RemoveHs(checked_ligand(Chem.MolFromSmiles(state["canonical"])))
        matches = len(mol.GetSubstructMatches(BACKBONE))
        check(type(data["record"]) is int and data["smiles"] == Chem.MolToSmiles(mol)
              and data["calibrated"] is False and type(data["backboneMatches"]) is int
              and data["backboneMatches"] == matches and (matches >= 2) == (data["status"] == "Withheld"),
              "BBB chemical form or eligibility mismatch.")
        from .contracts import validate_bbb_components
        validate_bbb_components(data)
        check(data["sha256"] == b["sourceSHA256"]
              and data["record"] == b["record"]+1 and data["modelSHA256"] == SHA256
              and data["status"] in ("Withheld", "Exploratory"), "BBB provenance mismatch.")
        if "research091" in data or "logD74" in data:
            from .bbb_research import validate_report
            validate_report(data)
        score = data.get("score")
        check((data["status"] == "Withheld" and score is None and not data.get("label")) or
              (data["status"] == "Exploratory" and type(score) in (float, int) and 0 <= score <= 1
               and data.get("label")), "Invalid BBB decision.")
        if data["status"] == "Exploratory":
            policy = data["policy"]
            from .local_bbb import load_model, load_policy
            model = load_model()
            index, reference = load_policy(model)
            support = matching_parents(mol, FP.GetFingerprint(mol), model, index)
            check(encode(data["overlap"]) == encode(support)
                  and data["trainingParent"] is support["sourceParent"]
                  and policy["reportSHA256"] == CHECK_SHA, "BBB parent or similarity mismatch.")
            rule = reference["rule"]
            check(policy["domain"] == "Exploratory Tanimoto screen" and
                  data["policyComparison"] == reference and policy["domainThreshold"] == rule["similarity"],
                  "BBB policy or category mismatch.")
            expected = decision(score, data["overlap"]["nearestSimilarity"], rule)
            check(policy["uncertaintyBand"] == [0.45, 0.70] and policy["sha256"] == POLICY_SHA and
                  policy["domainThreshold"] == data["policyComparison"]["rule"]["similarity"] and
                  expected == (data["label"], data["reason"]), "BBB policy or category mismatch.")
        else:
            check(data["overlap"] == dict(sourceParent=None, usedForFit=None, nearestSimilarity=None)
                  and data.get("trainingParent") is None and data["policy"]["domain"] == "Unassessed"
                  and data["policy"]["domainThreshold"] is None and data["policy"]["uncertaintyBand"] is None,
                  "Withheld predictions cannot claim training support.")
        return dict(status=data["status"], score=score, label=data.get("label"), reason=data["reason"],
                    similarity=data["overlap"]["nearestSimilarity"], domain=data["policy"]["domain"],
                    usedForFit=data["overlap"]["usedForFit"], model=data["modelSHA256"])
    check(kind == "conformer" and data["identity"] == b and data["method"] == "ETKDGv3",
          "Conformer source mismatch.")
    xyz, labels = data["xyz"], data["labels"]
    check(isinstance(xyz, list) and 1 <= len(xyz) <= 4096
          and all(isinstance(row, list) and len(row) == 3
                  and all(type(c) in (float, int) and abs(c) <= 1e6 for c in row) for row in xyz),
          "Invalid conformer coordinates.")
    check(isinstance(labels, list) and type(data["checked"]) is int and data["checked"] == len(labels)
          and all(isinstance(label, list) and len(label) == 3
                  and all(type(i) is int and 0 <= i < len(xyz) for i in label[:2])
                  and label[2] in (("R","S","r","s") if label[0] == label[1] else ("E","Z"))
                  for label in labels)
          and len({tuple(sorted(label[:2])) for label in labels}) == len(labels),
          "Invalid conformer stereo labels.")
    # Earlier records have no attempt details. Preserve their original summaries.
    if "embedding" in data:
        from .mac_study import _PREVIEW_ATTEMPTS
        attempts = data["embedding"]
        check(isinstance(attempts, list) and 1 <= len(attempts) <= len(_PREVIEW_ATTEMPTS),
              "Invalid conformer attempt count.")
        for i, item in enumerate(attempts):
            seed, random_start, iterations = _PREVIEW_ATTEMPTS[i]
            expected = dict(seed=seed, randomStart=random_start, iterations=iterations)
            if i + 1 < len(attempts):
                counts = item.get("failures") if isinstance(item, dict) else None
                check(isinstance(counts, list) and all(type(n) is int and n >= 0 for n in counts),
                      "Invalid conformer failure counts.")
                expected["failures"] = counts
            check(encode(item) == encode(expected), "Invalid conformer attempt details.")
    return dict(method=data["method"], atoms=len(xyz), checked=data["checked"])


def research_report(p, job, get):
    from . import research

    def verified(item, state):
        # Check old imports when used. A rejected latest result cannot silently
        # fall back to a different, earlier chemical decision.
        raw = get(item["blob"])
        try:
            payload = decode(raw)
            summary = result_summary("bbb", payload, state)
            check(encode(summary) == encode(item["summary"]), "Result mismatch.")
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, OSError, RuntimeError):
            return None
        return payload

    return research.analyze(p, job, verified)


def references(p):
    for s in p["states"]:
        yield s["original"]
        yield s["binding"]["sourceSHA256"]
    for item in p["results"]:
        yield item["blob"]


def portable(p, get):
    blobs = {}
    size = len(encode(p).encode())
    for key in set(references(p)):
        value = get(key)
        size += len(encode(value).encode()) + 68
        check(size <= MAX_PORTABLE, "Snapshot exceeds 76 MB. Export individual records.")
        blobs[key] = value
    data = dict(schema=FORMAT, manifest=p, blobs=blobs)
    text = encode(dict(data, checksum=digest(encode(data))))
    check(len(text.encode()) <= MAX_PORTABLE, "Snapshot exceeds 76 MB. Export individual records.")
    return text


def unpack(text):
    check(len(text.encode()) <= MAX_PORTABLE, "Project exceeds 76 MB.")
    data = decode(text)
    checksum = data.pop("checksum")
    check(data["schema"] in (FORMAT, "oxiranyl-project/1") and checksum == digest(encode(data)), "Project checksum or format mismatch.")
    p, blobs = data["manifest"], data["blobs"]
    check(set(data) == {"manifest","schema","blobs"} and isinstance(blobs,dict) and
          all(type(p[k]) is list for k in ("states","results","assays")) and
          type(p["archived"]) is bool, "Invalid snapshot collections.")
    for k in ("change","updated"):
        check(isinstance(p[k],str), "Invalid revision metadata.")
    check(len(encode(p).encode()) <= MAX_MANIFEST and set(blobs) == set(references(p)) and
          all(digest(v) == k for k, v in blobs.items()), "Invalid project references.")
    check(set(p) == {"id","name","notes","tags","archived","states","results","assays","rev","updated","change"}
          and type(p["rev"]) is int and p["rev"] > 0, "Invalid project manifest.")
    metadata(p, "name notes tags")
    seen, sources = set(), {}
    def identify(key):
        check(type(key) is str and len(key) == 32 and uuid.UUID(hex=key).hex == key and key not in seen,
              "Repeated or invalid identifier.")
        seen.add(key)
    identify(p["id"])
    states = {}
    for s in p["states"]:
        identify(s["id"])
        check(set(s) == {"id","original","filename","compound","parent","name","lab","series",
                         "notes","tags","created","binding","canonical","rdkit","warnings","properties",
                         "title","spatial"} and type(s["created"]) is str and type(s["parent"]) is str,
              "Invalid state fields.")
        metadata(s, "name lab series tags notes")
        if s["parent"]:
            check(s["parent"] in states and states[s["parent"]]["compound"] == s["compound"],
                  "Unknown or inconsistent state parent.")
        else:
            identify(s["compound"])
        b = s["binding"]
        key = (b["sourceSHA256"], b["suffix"])
        name = s["filename"]
        check(name == Path(name).name and "\\" not in name and Path(name).suffix.lower() == key[1]
              and type(b["record"]) is int and b["record"] >= 0, "Source mismatch.")
        if key not in sources:
            sources[key] = list(source(blobs[key[0]], key[1]))
        check(b["record"] < len(sources[key]), "Missing source record.")
        expected = sources[key][b["record"]]
        check(all(encode(s[k]) == encode(v) for k,v in expected.items()), "State or descriptor mismatch.")
        if s["original"] != key[0]:
            check(smiles_mol(blobs[s["original"]]) == blobs[key[0]], "SMILES source mismatch.")
        states[s["id"]] = s
    archives = set()
    for item in p["results"]:
        identify(item["id"])
        fields = {"id","kind","state","blob","summary","created"}
        check(set(item) in (fields,fields | {"imported"}) and type(item["created"]) is str,
              "Invalid result fields.")
        s = states[item["state"]]
        raw = blobs[item["blob"]]
        if item["kind"] == "study":
            expected, spec = study(raw)
            archive = expected["archive"]
            check(archive not in archives and links.matches(s, spec), "Archive binding mismatch.")
            archives.add(archive)
        elif item["kind"] == "evidence":
            check(data["schema"] == FORMAT, "Unsupported legacy evidence.")
            expected = checked_evidence(p, item["state"], decode(raw), blobs.__getitem__, item["id"])
        else:
            expected = result_summary(item["kind"], decode(raw), s)
        check(encode(item["summary"]) == encode(expected), "Result summary mismatch.")
        item["imported"] = True
    unique = set()
    for item in p["assays"]:
        identify(item["id"])
        check(set(item) == {"id","created","row"} and type(item["created"]) is str, "Invalid observation.")
        if data["schema"] != FORMAT:
            migrate_row(item["row"])
        assay.validate(item["row"], states, historical=True)
        key = assay.observation_key(item["row"], states)
        check(key not in unique, "Duplicate observation.")
        unique.add(key)
    return p, blobs


def migrate_row(row):
    if set(row) == set(assay.FIELDS) - {"scope","material"}:
        row.update(scope="", material="")


def checked_evidence(p, state, d, get, skip=None):
    key = d["source"]["preparationRecord"]["archive"]
    studies = [r for r in p["results"] if r["kind"] == "study" and r["state"] == state
               and r["summary"]["archive"] == key]
    check(len(studies) == 1, "Attach the corresponding archive to this state first.")
    summary = links.evidence(d, get(studies[0]["blob"]))
    for item in p["results"]:
        if item["kind"] != "evidence" or item["id"] == skip or item["summary"]["key"] != summary["key"]:
            continue
        check(item["summary"]["revision"] != summary["revision"], "This batch revision is already linked.")
        check(state == item["state"] and
              links.immutable_batch(decode(get(item["blob"]))) == links.immutable_batch(d),
              "The batch key already identifies a different preparation, plan or starting pose.")
    return summary


def header_valid(pid, rev, name, tags, archived, count):
    return (type(pid) is str and len(pid) == 32 and
            type(rev) is int and rev > 0 and type(name) is str and bool(name.strip()) and
            type(tags) is str and type(archived) is int and archived in (0, 1) and
            type(count) is int and count >= 0)


def project_header(p):
    return p["id"], p["rev"], p["name"], p["tags"], int(p["archived"]), len(p["states"])


def check_history(p):
    """Structural validation for recovery and backup, without executing chemistry."""
    check(set(p) == {"id","name","notes","tags","archived","states","results","assays","rev","updated","change"}
          and type(p["states"]) is list and re.fullmatch("[a-f0-9]{32}", p["id"]),
          "Invalid revision manifest.")
    check(type(p["assays"]) is list and type(p["results"]) is list,
          "Invalid revision collections.")
    metadata(p, "name notes tags")
    seen = {p["id"]}

    def require_id(key):
        check(isinstance(key, str) and re.fullmatch("[a-f0-9]{32}", key) and key not in seen,
              "Repeated or invalid record ID in history.")
        seen.add(key)

    states, observations = {}, set()
    for category in ("states", "assays", "results"):
        for item in p[category]:
            key = item["id"]
            require_id(key)
            if category == "states":
                parent = item["parent"]
                check(isinstance(parent, str), "Invalid state parent.")
                if parent:
                    check(parent in states and states[parent]["compound"] == item["compound"],
                          "Missing state parent in history.")
                else:
                    require_id(item["compound"])
                metadata(item, "name lab series tags notes")
                binding = item["binding"]
                record, name = binding["record"], item.get("filename")
                check(type(record) is int and record >= 0 and type(name) is str and
                      name == Path(name).name and "\\" not in name and "\0" not in name and
                      Path(name).suffix.lower() == binding.get("suffix") and
                      binding["suffix"] in (".mol",".sdf",".cdxml"), "Invalid source record.")
                check(type(item.get("canonical")) is str and bool(item["canonical"].strip()) and
                      type(item.get("properties")) is dict and
                      all(type(item.get(k)) is str for k in ("lab","series")),
                      "Missing historical registry fields.")
                states[key] = item
            elif category == "assays":
                check(set(item) == {"id","created","row"} and type(item["created"]) is str,
                      "Invalid historical observation.")
                row = item["row"].copy()
                migrate_row(row)
                assay.validate(row, states, historical=True)
                identity = assay.observation_key(row, states)
                check(identity not in observations, "Repeated or conflicting historical observation.")
                observations.add(identity)
            else:
                check(item["state"] in states, "Missing result state in history.")
                fields = {"id","kind","state","blob","summary","created"}
                check(set(item) in (fields, fields | {"imported"}) and type(item["created"]) is str
                      and type(item["summary"]) is dict and type(item.get("imported",False)) is bool
                      and item["kind"] in ("study","evidence","bbb","conformer"),
                      "Invalid historical result.")


def checked_revision(pid, row, rev):
    check(row and isinstance(row[1],str) and digest(row[1]) == row[2],
          "Missing or damaged project revision.")
    number, data, _, updated, change_label = row
    result = decode(data)
    check(result["id"] == pid and type(number) is int and number > 0 and
          type(result["rev"]) is int and result["rev"] == number and
          (rev is None or number == rev) and
          type(updated) is str and result["updated"] == updated and
          type(change_label) is str and result["change"] == change_label and
          type(result["archived"]) is bool and type(result["states"]) is list,
          "Project history does not match this revision. Preserve the original and check a backup.")
    check(header_valid(*project_header(result)), "Invalid historical project header.")
    return result


def _load(db, pid, rev=None):
    query = "SELECT rev,data,sha,updated,change FROM history WHERE pid=?"
    sql = query + (" ORDER BY rev DESC LIMIT 1" if rev is None else " AND rev=?")
    row = db.execute(sql, (pid,) if rev is None else (pid,rev)).fetchone()
    result = checked_revision(pid, row, rev)
    if rev is not None:
        check_history(result)
    else:
        header = db.execute("SELECT pid,rev,name,tags,archived,count FROM heads WHERE pid=?", (pid,)).fetchone()
        check(header and header_valid(*header) and
              header == project_header(result),
              "Project index differs from saved history. Preserve the original and check a backup.")
    for item in result["assays"]:
        migrate_row(item["row"])
    return result

def _catalog(db):
    # Header checks avoid deserializing every project when switching windows.
    def header_text(raw):
        try:
            return raw.decode("utf-8")
        except UnicodeDecodeError:
            return None  # Mark the whole header unavailable, never repair a label.

    rows = []
    original_factory = db.text_factory
    try:
        db.text_factory = header_text
        for header in db.execute("""SELECT pid,rev,name,tags,archived,count,
                    (SELECT max(rev) FROM history WHERE pid=heads.pid),
                    (SELECT updated FROM history WHERE pid=heads.pid AND rev=heads.rev),
                    (SELECT change FROM history WHERE pid=heads.pid AND rev=1)
                    FROM heads ORDER BY rowid DESC"""):
            i, r, n, t, a, c, latest, updated, creation = header
            if not header_valid(*header[:6]) or r != latest:
                rows.append(dict(id=None, unavailable=True))
            else:
                row = dict(id=i, rev=r, name=n, tags=t, archived=bool(a), count=c)
                if isinstance(updated,str) and len(updated)<=40:
                    row["updated"] = updated
                if isinstance(creation,str) and creation.startswith("Synthetic practice · fictional measurements"):
                    row["synthetic"] = True
                rows.append(row)
    finally:
        db.text_factory = original_factory
    # A lost index entry must not silently remove a project from a lookup.
    if db.execute("""SELECT 1 FROM (SELECT DISTINCT pid FROM history) AS projects WHERE NOT EXISTS
                  (SELECT 1 FROM heads WHERE pid=projects.pid) LIMIT 1""").fetchone():
        rows.append(dict(id=None, unavailable=True))
    return rows


def _resolve(archive, selected, load, catalog):
    """Retain at most one candidate, but still detect a damaged later entry."""
    match = None
    ambiguous = False

    def consider(project):
        nonlocal match, ambiguous
        for item in project["results"]:
            if item["kind"] == "study" and item["summary"]["archive"] == archive:
                if match is None:
                    match = project, item
                else:
                    ambiguous = True

    if selected is not None:
        consider(load(selected))
    if match is None:
        for header in catalog():
            check(not header.get("unavailable"),
                  "Incomplete project index. Open the matching project in My Projects first.")
            if header["id"] != selected:
                candidate = load(header["id"])
                if not candidate["archived"]:
                    consider(candidate)
    check(match, "No matching archive. Add the original v3 study in My Projects → Studies first.")
    check(not ambiguous, "More than one project has this archive. Select one in My Projects.")
    return match


def _creation_receipt(job):
    # The creation-specific nonce is also the new project ID. Revision one
    # binds the payload without introducing schema changes for old backups.
    token = job.get("operationId")
    if token is None:
        return None, ""
    check(job["op"] in ("unpack", "create", "duplicate", "practice")
          and type(token) is str and re.fullmatch("[a-f0-9]{32}", token),
          "Invalid project creation receipt.")
    return token, " · request " + digest(encode(job))



_REPORTS = frozenset(("study_report", "campaign_plan", "series_report"))
_READS = _REPORTS.union(("catalog", "resolve", "open", "pose", "download", "original",
                        "csv", "registry", "preview", "export", "analysis", "report"))
_WRITES = frozenset(("create", "practice", "unpack", "edit", "archive", "recover", "duplicate",
                     "import", "attach", "evidence", "annotate", "bbb", "conformer", "measure"))


class _Operation(NamedTuple):
    name: str
    project: str | None
    read_only: bool

    @classmethod
    def decode(cls, job):
        op = job.get("op")
        check(isinstance(op, str) and (op in _READS or op in _WRITES), "Unknown project action.")
        key = job.get("project")
        check(key is None or isinstance(key, str), "Invalid project identifier.")
        return cls(op, key, op in _READS)


def _attach(p, job, put):
    text = job["text"]
    info, spec = study(text)
    check(not any(r["summary"].get("archive") == info["archive"] for r in p["results"]),
          "This study is already registered.")
    request = job.get("origin")
    if job.get("target"):
        check(request is None, "Select only one destination.")
        request = links.origin(p, by_id(p["states"], job["target"]))
    selected = links.destination(p, spec, request)
    if not selected:
        selected, _ = register(p, spec, put)
    p["results"].append(dict(id=uid(), state=selected, kind="study", blob=put(text),
                             created=timestamp(), summary=info))
    return selected, "Added verified archive and source ligand"


def _state_action(p, job, put, get):
    op, change, reply = job["op"], None, {}
    s = by_id(p["states"], job["state"])
    b = s["binding"]
    raw = get(b["sourceSHA256"])
    if op == "annotate":
        s.update(metadata(job, "name lab series notes tags"))
        change = "Edited state notes"
    elif op == "open":
        from .molecules import read, preview
        records, graphs = read(raw.encode(), b["suffix"])
        info = json.loads(preview(records, graphs, b["record"], raw.encode(), b["suffix"]))
        check(info["identity"] == b, "Workspace source no longer matches registry.")
        reply.update(text=raw, origin=links.origin(p,s), filename=s["filename"], record=b["record"], document=info,
                     destination=job.get("destination","workspace"))
        if job.get("id"):
            r = by_id(p["results"], job["id"])
            check(r["state"] == s["id"] and r["kind"] in ("bbb","conformer")
                  and not r.get("imported"), "Recompute imported records locally before use.")
            payload = decode(get(r["blob"]))
            check(result_summary(r["kind"], payload, s) == r["summary"], "Result mismatch.")
            if r["kind"] == "conformer":
                check(len(payload["xyz"]) == len(info["records"][b["record"]]["atoms"])
                      and payload["labels"] == info.get("expectedStereo"),
                      "Saved conformer does not match the selected atoms or stereochemistry.")
            reply.update(destination=r["kind"], payload=payload)
    elif op == "original":
        reply.update(download=get(s["original"]), filename=s["filename"]
                     if s["original"] == b["sourceSHA256"] else "original.smi")
    else:
        from .mac_study import process
        check(not s["warnings"], "Resolve flagged chemistry before computing a project result.")
        data = process(dict(action="study_"+op, ligand=raw, record=b["record"],
                            suffix=b["suffix"], drawReferences=False))
        summary = result_summary(op, data, s)
        p["results"].append(dict(id=uid(), state=s["id"], kind=op,
                                 created=timestamp(), blob=put(encode(data)), summary=summary))
        change = "Saved BBB report" if op == "bbb" else "Saved conformer"
    return change, reply


def _measurement(p, job):
    op, key, change, reply = job["op"], p["id"], None, {}
    text = job["text"] if "text" in job else assay.write([job["row"]], spreadsheet=False)
    previous = by_id(p["assays"],job["replace"]) if job.get("replace") else None
    active = [a for a in p["assays"] if a is not previous]
    rows = assay.parse(text, {s["id"]:s for s in p["states"]}, active)
    if previous:
        check("text" not in job and len(rows)==1 and rows[0]["state"]==previous["row"]["state"]
              and rows[0]!=previous["row"], "Correct a single observation on its original state.")
    token = digest(encode([key,p["rev"],text,job.get("replace")]))
    if op == "preview":
        reply.update(preview=rows, token=token, previous=previous)
    else:
        check(job["token"] == token, "Preview the current values again.")
        p["assays"]=active
        for row in rows:
            p["assays"].append(dict(id=uid(), created=timestamp(), row=row))
        change = ("Corrected measurement "+previous["id"] if previous else f"Added {len(rows)} measured rows")
    return change, reply


def _commit_revision(db, p, label):
    db.execute("PRAGMA user_version=2")
    p.update(rev=p["rev"]+1, change=label, updated=timestamp())
    data = encode(p)
    check(len(data.encode()) <= MAX_MANIFEST, "Project metadata exceeds 6 MB. Split the project.")
    db.execute("INSERT INTO history VALUES(?,?,?,?,?,?)",
               (p["id"], p["rev"], data, digest(data), p["updated"], label))
    db.execute("INSERT OR REPLACE INTO heads VALUES(?,?,?,?,?,?)",
               (p["id"],p["rev"],p["name"],p["tags"],p["archived"],len(p["states"])))


def store(db, job, before_upgrade=None, tasks=None):
    def put(text):
        key = digest(text)
        db.execute("INSERT OR IGNORE INTO blobs VALUES (?,?)", (key, text))
        check(get(key) == text, "Existing source differs.")
        return key

    def get(key):
        row = db.execute("SELECT data FROM blobs WHERE sha=?", (key,)).fetchone()
        check(row and digest(row[0]) == key, "Missing or corrupt source. Recover from a portable copy.")
        return row[0]

    def checked_archive(item, pose=None):
        raw = get(item["blob"])
        if pose is None:
            summary, spec = study(raw)
        else:
            summary, spec, study_data = read_archive(raw)
            details=by_id(summary["poses"],pose)
            reply["poseSource"]=dict(study=item["id"],state=item["state"],archive=summary["archive"],
                                    start=study_data["review"].get("embeddingSeed",1700),
                                    run=details["run"],rank=details["rank"])
        check(encode(summary) == encode(item["summary"]) and
              links.matches(by_id(p["states"], item["state"]), spec), "Study identity changed.")
        return raw

    load = partial(_load, db)
    catalog = partial(_catalog, db)
    op, key, _ = _Operation.decode(job)
    reply = dict(op=op)
    change = None
    if op == "catalog" and not key:
        return dict(reply, catalog=catalog())
    token, receipt = _creation_receipt(job)
    if token and db.execute("SELECT 1 FROM history WHERE pid=?", (token,)).fetchone():
        first = load(token, 1)
        check(first["change"].endswith(receipt), "Creation request differs from the saved receipt.")
        p = load(token)
        reply["message"] = f"Already saved · reopened revision {p['rev']} without a second copy."
        reply["replayed"] = True
    elif op in ("create","practice"):
        p = dict(id=token or uid(), rev=0, archived=False, states=[], results=[], assays=[],
                 **metadata(job,"name tags notes"))
        change = "Created project"
        if op == "practice":
            from .research import practice
            practice(p, put)
            change = "Synthetic practice · fictional measurements"
    elif op == "unpack":
        p, blobs = unpack(job["text"])
        for text in blobs.values():
            put(text)
        change = f"Imported snapshot of {p['id']} · v{p['rev']}"
        p.update(id=token or uid(), rev=0, archived=False)
    elif op == "resolve":
        p, item = _resolve(job["archive"], key, load, catalog)
        reply.update(archive=checked_archive(item), selected=item["state"])
    else:
        p = load(key)
        if op != "catalog":
            check(type(job.get("rev")) is int and p["rev"] == job["rev"],
                  "Project changed in another window. Refresh before continuing.")
        if p["archived"]:
            check(op in ("catalog","archive","duplicate","export","csv","registry","download","open","pose","original","analysis","report","study_report","campaign_plan","series_report"),
                  "Restore this project before making changes.")
        if op in ("campaign_plan","series_report"):
            from . import campaign
            if op == "campaign_plan":
                return dict(op=op, campaign=campaign.prepare(p, job, get, tasks))
            return dict(op=op, series=campaign.comparison(p,job,get))
        if op == "study_report":
            from . import project_report
            report = project_report.build(p, by_id(p["states"], job["state"]), get)
            return dict(op=op, studyReport=report, document=project_report.html(report))
        if op == "edit":
            p.update(metadata(job, "name tags notes"))
            change = "Edited project"
        elif op == "duplicate":
            change = f"Duplicated {key} · v{p['rev']}"
            p.update(id=token or uid(), rev=0, archived=False, name=p["name"][:150]+" · Copy")
        elif op == "archive":
            p["archived"] = not p["archived"]
            change = "Archived" if p["archived"] else "Restored project"
        elif op == "recover":
            rev = job["version"]
            check(type(rev) is int and 0 < rev < p["rev"], "Select an earlier revision.")
            previous = load(key, rev)
            for sha in set(references(previous)):
                get(sha)
            previous.update(rev=p["rev"], archived=False)
            p, change = previous, f"Recovered v{rev}"
        elif op == "import":
            reply["selected"], change = register(p, job, put)
            if change.startswith("0 "):
                reply["message"], change = "Already registered · selected existing state", None
        elif op == "attach":
            reply["selected"], change = _attach(p, job, put)
        elif op == "evidence":
            sid = by_id(p["states"], job["state"])["id"]
            summary = checked_evidence(p, sid, job["data"], get)
            p["results"].append(dict(id=uid(), state=sid, kind=op, blob=put(encode(job["data"])),
                                     created=timestamp(), summary=summary))
            change = "Saved historical evidence index · retain the local batch"
        elif op in ("analysis","report"):
            from . import research
            report = research_report(p, job, get)
            if op == "analysis":
                reply.update(analysis=report)
            else:
                reply.update(download=research.html(report), analysis=research.export_context(report),
                             filename="research-v"+str(p["rev"])+".html")
        elif op in ("open","annotate","bbb","conformer","original"):
            change, fields = _state_action(p, job, put, get)
            reply.update(fields)
        elif op in ("download","pose"):
            r = by_id(p["results"], job["id"])
            text = get(r["blob"])
            if op == "pose":
                check(r["kind"] == "study" and job.get("state", r["state"]) == r["state"],
                      "Select a docking archive for this state.")
                by_id(r["summary"]["poses"],job["pose"])
                reply.update(archive=checked_archive(r,job["pose"]), pose=job["pose"], selected=r["state"])
            else:
                reply.update(download=text, filename=r["kind"]+"-"+r["id"][:8]+".json")
        elif op in ("preview","measure"):
            change, fields = _measurement(p, job)
            reply.update(fields)
        elif op == "csv":
            reply.update(download=assay.write([a["row"] for a in p["assays"]]), filename="measurements.csv")
        elif op == "registry":
            rows = [dict(state=s["id"], compound=s["compound"], parent=s["parent"], name=s["name"],
                         lab=s["lab"], series=s["series"], canonical=s["canonical"],
                         recordNumber=s["binding"]["record"]+1, **s["properties"], **s["binding"]) for s in p["states"]]
            fields = ("state","compound","parent","name","lab","series","canonical","formula",
                      "molar_mass_g_mol","exactMass","clogp","tpsa_A2","hbd","hba","rotatable_bonds",
                      "formal_charge","rings","fractionCSP3","sourceSHA256","suffix","record","graphSHA256","recordNumber")
            reply.update(download=assay.write(rows,fields), filename="registry.csv")
        elif op == "export":
            reply.update(download=portable(p, get), filename="project-"+p["id"][:8]+".json")
        else:
            check(op == "catalog", "Unknown project action.")

    if op in ("pose","resolve"):
        reply["origin"] = links.origin(p, by_id(p["states"], reply["selected"]))
    if change:
        if before_upgrade:
            before_upgrade()
        _commit_revision(db, p, change + receipt)
        reply["message"] = change
    history = [dict(rev=r, updated=t, change=re.sub(r" · request [0-9a-f]{64}$", "", c)) for r,t,c in db.execute(
        "SELECT rev,updated,change FROM history WHERE pid=? ORDER BY rev DESC LIMIT 100", (p["id"],))]
    return dict(reply, current=p, history=history, catalog=catalog())


def backup_v1(path):
    # Called under BEGIN IMMEDIATE. A second reader sees the last committed v1.
    stage = path.with_name("registry-v1-backup.partial")
    # Only the migration writer can hold the lock. Reuse a regular staging file
    # left by an interrupted migration, never an external link.
    check(not stage.is_symlink(), "Invalid registry staging path.")
    if stage.exists():
        check(stage.is_file() and stage.stat().st_nlink == 1, "Invalid registry backup.")
        stage.unlink()
    stage.touch(mode=0o600, exist_ok=False)
    try:
        with closing(sqlite3.connect(path)) as source, closing(sqlite3.connect(stage)) as out:
            source.backup(out)
            check(out.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                  and out.execute("PRAGMA user_version").fetchone()[0] == 1,
                  "Could not verify the original registry backup.")
        stage.rename(path.with_name("registry-before-v2-"+uid()+".sqlite3"))
    finally:
        stage.unlink(missing_ok=True)


def dispatch(job, root, *, _tasks=None):
    if job["op"] == "campaign_run":
        from . import campaign
        return campaign.run(job, root)
    path = root / "registry.sqlite3"
    check(not root.is_symlink(), "Use a local project store.")
    if job["op"] in ("backup_registry", "list_backups", "check_backup"):
        from . import project_backup
        return project_backup.handle(job, path)
    check(not path.is_symlink(), "Use a local project store.")
    if job["op"] == "catalog" and not job.get("project") and not path.exists():
        return dict(op="catalog", catalog=[])
    operation = _Operation.decode(job)
    report = operation.name in _REPORTS
    if report:
        check(path.is_file() and path.stat().st_size > 0, "Registry missing. Recover a verified copy first.")
    else:
        root.mkdir(mode=0o700, parents=True, exist_ok=True)
        if not path.exists():
            path.touch(mode=0o600, exist_ok=True)
    try:
        target = path.resolve().as_uri()+"?mode=ro" if report else path
        with closing(sqlite3.connect(target, timeout=3, uri=report)) as db, db:
            db.execute("PRAGMA trusted_schema=OFF")
            if operation.read_only and db.execute("PRAGMA user_version").fetchone()[0] in (1,2):
                db.execute("BEGIN")
            else:
                db.execute("BEGIN IMMEDIATE")
            version = db.execute("PRAGMA user_version").fetchone()[0]
            check(version in (0, 1, 2), "Use a compatible project reader.")
            if report:
                check(version in (1, 2), "Incompatible registry.")
            if not version:
                for statement in SCHEMA:
                    db.execute(statement)
                db.execute("PRAGMA user_version=1")
            if version == 1 and not operation.read_only:
                # Keep uncommitted blob pages out of the v1 source file while the
                # backup reader copies its last committed revision.
                db.execute("PRAGMA cache_spill=OFF")
            result = store(db, job, (lambda: backup_v1(path)) if version==1 else None, _tasks)
            check(len(encode(result).encode()) < 95_000_000, "Result too large. Export individual records.")
            return result
    except sqlite3.Error:
        raise ValueError("Local registry unavailable. Check free space, access or another window, then refresh.") from None
    except (KeyError, IndexError, TypeError, AttributeError, RecursionError):
        raise ValueError("Incomplete or incompatible project input. No changes saved.") from None
