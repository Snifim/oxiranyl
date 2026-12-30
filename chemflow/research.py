"""Read-only project analysis. Assay rows are never expanded to every chemical form."""
from collections import Counter, defaultdict
from html import escape
from math import log10, sqrt
from statistics import mean
import base64
import json

from .project_assays import ambiguous, check

EXPONENT = {"M":0, "mM":3, "µM":6, "μM":6, "uM":6, "nM":9, "pM":12, "fM":15}
CONTEXT = ("endpoint","target","assay","species","construct","conditions","time","source","material")
DESCRIPTORS = ("clogp","tpsa_A2","molar_mass_g_mol","hbd","hba","rotatable_bonds","fractionCSP3")
METHOD = ("Exact positive molar IC50, EC50, Ki or Kd only. pActivity = −log10(value in M). "
          "One observation per entity in a complete matching context. Rank correlation uses average ties. "
          "Counter/primary compares IC50 within the same context except target and construct. "
          "Similarity uses Morgan radius 2, 2048 bits, chirality on. A candidate cliff requires "
          "Tanimoto ≥ 0.80 and |Δp| ≥ 1. These are descriptive screens. "
          "Single cuts require one unique side-chain change and ≥ 2/3 shared heavy atoms. "
          "Compound measurements use the recorded state as a descriptor proxy only.")


def practice(p, put):
    from .projects import register, timestamp, uid
    from .project_assays import validate, FIELDS
    for group, smi, value, counter in [
            ("Parent", "O=C(O)c1ccccc1", 120, 240),
            ("4-Methyl", "Cc1ccc(C(=O)O)cc1", 40, 600),
            ("4-Ethyl", "CCc1ccc(C(=O)O)cc1", 12, 120),
            ("4-Propyl", "CCCc1ccc(C(=O)O)cc1", 240, 320)]:
        sid, _ = register(p, dict(text=smi, filename=group+".smi"), put)
        if group == "Parent":
            acid = sid
        for target, reading in [("Mock A",value),("Mock B",counter)]:
            row = dict.fromkeys(FIELDS,"")
            row.update(state=sid, scope="compound", material="Free acid", endpoint="IC50",
                       unit="nM", value=str(reading), qualifier="=", target=target, assay="Demo v1",
                       species="Synthetic", construct=target, conditions="pH 7.4", time="30 min",
                       source="Fictional practice", notes="Invented value for software practice")
            validate(row, {sid})
            p["assays"].append(dict(id=uid(), row=row, created=timestamp()))
    register(p, dict(text="O=C([O-])c1ccccc1", filename="Anion.smi", parent=acid), put)


def scenario(q):
    mode = q["mode"]
    check(mode in ("acid","base") and 0 < len(q["source"].strip()) <= 160,
          "Enter one ionization type and a source or scenario label.")
    try:
        ph, ka, lp, span = (float(q[k]) for k in ("ph","pka","logp","span"))
    except (ValueError, TypeError, KeyError):
        raise ValueError("Enter numeric pH, pKa, neutral logP and a pKa range.") from None
    check(0 <= ph <= 14 and -10 <= ka <= 24 and -20 <= lp <= 20 and 0 <= span <= 10,
          "Use pH 0–14, pKa −10 to 24, neutral logP −20 to 20 and pKa ±0–10.")
    def at(x):
        def f(k):
            return 1 / (1 + 10**((x-k) if mode == "acid" else (k-x)))
        neutral = f(ka)
        lo, hi = sorted(lp+log10(f(k)) for k in (ka-span, ka+span))
        return dict(ph=x, neutral=neutral, logd=lp+log10(neutral), low=lo, high=hi)
    return dict(mode=mode, source=q["source"], logp=lp, pka=ka, span=span,
                point=at(ph), curve=[at(i/4) for i in range(57)],
                assumptions="One acid or base site, ideal aqueous equilibrium, only neutral species partition. "
                "User assumptions, no pKa inference. Envelope varies only pKa and is not a confidence interval.")


def ranks(values):
    places = defaultdict(list)
    for i, x in enumerate(sorted(values)):
        places[x].append(i+1)
    return [mean(places[x]) for x in values]


def spearman(points):
    if len(points) < 3:
        return None
    x, y = map(ranks, zip(*points))
    mx, my = mean(x), mean(y)
    den = sqrt(sum((v-mx)**2 for v in x)*sum((v-my)**2 for v in y))
    return sum((a-mx)*(b-my) for a,b in zip(x,y))/den if den else None


def exact_concentration(row):
    from decimal import Decimal
    if (row["endpoint"] in ("IC50","EC50","Ki","Kd") and row["qualifier"] == "="
            and row["unit"] in EXPONENT and 0 < float(row["value"]) < float("inf")):
        # Unit changes must not round significant digits or break rank ties.
        _, digits, exponent = Decimal(str(row["value"])).as_tuple()
        return Decimal((0, digits, exponent - EXPONENT[row["unit"]]))


def potency(row):
    from decimal import localcontext
    x = exact_concentration(row)
    if x is not None:
        with localcontext() as ctx:
            ctx.prec = 32
            return float(x.log10().copy_negate())


def tenfold(a, b):
    from decimal import Decimal
    low, high = sorted((exact_concentration(a), exact_concentration(b)))
    _, digits, exponent = low.as_tuple()
    return high >= Decimal((0, digits, exponent + 1))


def reading_kind(row):
    return "Summary" if row["uncertainty_type"] or (row["n"] and int(row["n"]) > 1) else "Single reading"


def ratio_bound(primary, counter):
    """Return display text and a point value only for exact concentrations."""
    from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
    relation = {"=": 0, "<": -1, ">": 1, "<=": -1, ">=": 1, "≤": -1, "≥": 1}
    signs = []
    for row in (primary, counter):
        if (row["endpoint"] != "IC50" or row["unit"] not in EXPONENT or
                row["qualifier"] not in relation or float(row["value"]) <= 0):
            return "Withheld · requires positive molar IC₅₀ values or bounds", None
        signs.append(relation[row["qualifier"]])
    a, b = signs
    if a and a == b:
        return "Indeterminate · both bounds point the same way", None
    direction = b or -a
    strict = any(row["qualifier"] in ("<", ">") for row in (primary,counter))
    symbol = ("<" if strict else "≤") if direction < 0 else (">" if strict else "≥")
    with localcontext() as ctx:
        # Preserve the implication even when a repeating decimal needs rounding.
        ctx.prec = 8 if direction else 16
        if direction:
            ctx.rounding = ROUND_FLOOR if direction > 0 else ROUND_CEILING
        value = (Decimal(counter["value"])/Decimal(primary["value"])).scaleb(
            EXPONENT[primary["unit"]]-EXPONENT[counter["unit"]])
        if not -300 <= value.adjusted() < 300:
            return "Withheld · ratio outside reporting range", None
        if direction:
            return symbol + (format(value.normalize(), "f") if -5 <= value.adjusted() <= 7 else str(value.normalize())), None
        return f"{float(value):.8g}", float(value)


def measurement(row):
    label = f'{row["qualifier"]}{row["value"]} {row["unit"]}'
    if row.get("uncertainty_type"):
        label += f' · {row["uncertainty_type"]} {row["uncertainty"]} {row["unit"]}'
    if row.get("n"):
        label += f' · reported n={row["n"]}'
    return label


UNRESOLVED = {"", "-", "—", "na", "n/a", "none", "unknown", "unspecified",
              "not known", "not recorded", "not available", "not reported", "?"}


def assay_readiness(assays, primary_ids, parents, states=None):
    """Review every observed record. Diagnostic counts never establish study independence."""
    groups = defaultdict(set)
    records = []
    mapped = Counter()
    point_states = set()
    sources = set()
    primary_exact = 0
    for obs in sorted(assays,key=lambda a:a["id"]):
        r = obs["row"]
        sid = r["state"]
        primary = obs["id"] in primary_ids
        flagged = []
        unresolved = [f for f in CONTEXT if r[f].strip().casefold() in UNRESOLVED]
        if unresolved:
            flagged.append("Unresolved " + ", ".join(unresolved))
        if ambiguous(r):
            flagged.append("Whitespace in measurement identity")
        category = reading_kind(r)
        summary = category == "Summary"
        if r["uncertainty_type"] and (not r["n"] or int(r["n"])<2):
            flagged.append("Uncertainty lacks a reported n of at least two")
        if summary and not r["uncertainty_type"]:
            flagged.append("Summary lacks uncertainty")
        if not summary and r["replicate"].strip().casefold() in UNRESOLVED:
            flagged.append("No replicate identifier")
        if not parents.get(sid):
            flagged.append("Unresolved nonstereo graph")
        if primary and potency(r) is not None:
            primary_exact += 1
            point_states.add(sid)
            if parents.get(sid):
                mapped[parents[sid]] += 1
            if "source" not in unresolved:
                sources.add(r["source"])
        scope=r["scope"] or "state"
        entity=states[sid]["compound"] if scope=="compound" and states else sid
        key=(entity,scope,*(r[k] for k in CONTEXT))
        groups[key].add(category)
        records.append((key,dict(id=obs["id"],state=sid,primaryContext=primary,
                                 category=category,issues=flagged)))
    for key, item in records:
        if len(groups[key])>1:
            item["issues"].append("Summary and individual readings may overlap")
    return dict(records=[item for _,item in records], observations=len(records),
                flagged=sum(bool(item["issues"]) for _,item in records),
                primaryRecords=len(primary_ids), exactPrimaryRecords=primary_exact,
                states=len(point_states), identifiedParents=len(mapped), repeatedParents=sum(n>1 for n in mapped.values()),
                unresolvedStates=sum(not parents.get(s) for s in point_states),
                sourceLabels=len(sources), independentStructures=None, independentSeries=None,
                observedExternal=0, developmentFloor=60, seriesFloor=6, externalFloor=20, externalSeriesFloor=3,
                qualified=False, limits="Counts cover the full matched primary context before point exclusions. "
                "Nonstereo graphs retain charge, isotopes and tautomers. Parent identity, series, protocol identity, experimental units, "
                "variability, near-copy leakage and independent studies still require adjudication.")


def series(p, ref, descriptor, counter, graphs=None, counter_construct="", parents=None):
    from .projects import by_id
    states = {s["id"]: s for s in p["states"]}
    check(descriptor in DESCRIPTORS, "Choose a supported descriptor.")
    anchor = by_id(p["assays"],ref)["row"]
    scope = anchor["scope"] or "state"
    groups = defaultdict(list)
    omitted, rows = [], []
    withheld = ("Review leading or trailing spaces in the reference measurement."
                if ambiguous(anchor) else None)
    check(withheld or not counter or (anchor["endpoint"] == "IC50" and counter == counter.strip()
                          and counter.casefold() != anchor["target"].casefold()),
          "Choose a different countertarget for IC50.")
    def exclude(a, reason):
        omitted.append(dict(id=a["id"], name=states[a["row"]["state"]]["name"], reason=reason))
    for a in p["assays"]:
        r = a["row"]
        # Trim for conflict detection only. Never admit a noncanonical observation.
        other = bool(counter and r["target"].strip() == counter)
        fields = [k for k in CONTEXT if not (other and k in ("target","construct"))]
        mismatches = [k for k in fields if r[k].strip() != anchor[k]]
        if (r["scope"] or "state") != scope:
            mismatches.append("scope")
        if other and counter_construct and r["construct"].strip() != counter_construct:
            mismatches.append("construct")
        if withheld:
            exclude(a, withheld)
        elif mismatches:
            exclude(a, "Different " + ", ".join(mismatches))
        elif any(r[k].strip().casefold() in UNRESOLVED for k in CONTEXT):
            exclude(a, "Incomplete context or material")
        else:
            sid = r["state"]
            entity = states[sid]["compound"] if scope == "compound" else sid
            groups[entity, other].append(a)
    # Resolve graph multiplicity separately on each side before dropping
    # censored or replicated measurements. Keep unambiguous single-target data.
    graphs = graphs or {}
    owners = defaultdict(set)
    for (entity, other), items in groups.items():
        for a in items:
            sid = a["row"]["state"]
            owners[other, graphs.get(sid, sid)].add(entity)
    duplicate = {(e, side) for (side,_), entities in owners.items() if len(entities)>1 for e in entities}
    replicates = []
    valid, singles = {}, {}
    for key, items in groups.items():
        if key in duplicate or any(ambiguous(a["row"]) for a in items):
            reason = ("Duplicate chemistry · review discordance or replicates" if key in duplicate
                      else "Review leading or trailing spaces in measurement identifiers")
            for a in items:
                exclude(a, reason)
            continue
        if len(items) == 1:
            singles[key] = items[0]
        if len(items) > 1:
            source = [a["row"] for a in items]
            ids = [r["replicate"].strip() for r in source]
            values = [potency(r) for r in source]
            if (all(label.casefold() not in UNRESOLVED for label in ids) and len(set(ids)) == len(items) and None not in values
                    and len({(r["state"],r["construct"]) for r in source}) == 1):
                row = source[0]
                kinds = {reading_kind(r) for r in source}
                kind = ("Mixed summary and single readings" if len(kinds)>1 else
                        "Summary records" if "Summary" in kinds else "Single readings")
                replicates.append(dict(kind=kind, state=row["state"], name=states[row["state"]]["name"],
                    target=row["target"], construct=row["construct"], n=len(values),
                    low=min(values), high=max(values), spread=max(values)-min(values),
                    observations=[dict(id=a["id"],kind=reading_kind(a["row"]),replicate=label,pActivity=v,reading=measurement(a["row"]))
                                  for a,label,v in zip(items,ids,values,strict=True)]))
        for a in items:
            if len(items) != 1:
                exclude(a, "Multiple observations · resolve replicates separately")
            elif potency(a["row"]) is None:
                exclude(a, "Bound, unavailable or unsupported endpoint")
            else:
                valid[key] = a
    constructs = {a["row"]["construct"] for (_,other),items in groups.items() if other for a in items}
    ratios = []
    ratio_by_id, ratio_notes, unresolved_ids = {}, {}, set()
    if counter and len(constructs) == 1:
        for (entity, other), a in singles.items():
            if other or (entity, True) not in singles:
                continue
            b = singles[entity,True]
            state = states[a["row"]["state"]]
            mismatch = b["row"]["state"] != state["id"]
            if mismatch or state["warnings"]:
                reason = "Different chemical states" if mismatch else "Chemistry needs review"
                unresolved_ids.update((a["id"],b["id"]))
                ratio_notes[a["id"]] = ratio_notes[b["id"]] = "Ratio withheld · " + reason
                continue
            label, point = ratio_bound(a["row"], b["row"])
            ratio_notes[a["id"]] = ratio_notes[b["id"]] = "Counter / primary · " + label
            ratios.append(dict(name=state["name"], state=state["id"], primaryID=a["id"],
                counterID=b["id"], primary=measurement(a["row"]), counter=measurement(b["row"]),
                constructs=[a["row"]["construct"], b["row"]["construct"]], display=label, point=point))
            ratio_by_id[a["id"]] = point
    for (entity, other), a in valid.items():
        if other:
            if len(constructs) != 1 or (entity, False) not in valid:
                exclude(a, "Select a single counter construct" if len(constructs) != 1
                        else "Missing exact primary for point comparison")
            continue
        r = a["row"]
        s = states[r["state"]]
        x = s["properties"].get(descriptor)
        if x is None or s["warnings"]:
            exclude(a, "Descriptor or chemistry needs review")
            if (entity, True) in valid and len(constructs) == 1:
                exclude(valid[entity,True], "Primary needs review")
            continue
        y = potency(r)
        paired = valid.get((entity,True)) if len(constructs) == 1 else None
        ratio = None
        if paired:
            if paired["row"]["state"] != s["id"]:
                exclude(paired, "Different representative state")
                paired = None
            else:
                ratio = ratio_by_id.get(a["id"])
        rows.append(dict(id=a["id"], state=s["id"], name=s["name"], x=x, y=y, row=r,
                         counterID=paired["id"] if paired else None, ratio=ratio))
    ledger = [item[k] for item in rows for k in ("id","counterID") if item[k]]
    ledger.extend(x["id"] for x in omitted)
    check(sorted(ledger)==sorted(a["id"] for a in p["assays"]), "Unaccounted assay observation.")
    status = {x["id"]:x["reason"] for x in omitted}
    status.update({x["id"]:"Primary point" for x in rows})
    status.update({x["counterID"]:"Paired counter record" for x in rows if x["counterID"]})
    decisions = [dict(id=a["id"], name=states[a["row"]["state"]]["name"],
                      target=a["row"]["target"], construct=a["row"]["construct"],
                      state=a["row"]["state"], scope=a["row"]["scope"] or "state",
                      ratioNote=ratio_notes.get(a["id"],""),
                      reading=measurement(a["row"]), disposition=status[a["id"]]) for a in p["assays"]]
    primary_ids={a["id"] for (_,other),items in groups.items() if not other for a in items}
    readiness=assay_readiness(p["assays"],primary_ids,parents or {},states)
    flags = {row["id"]: row for row in readiness["records"]}
    uses = dict.fromkeys(unresolved_ids,"unresolved")
    counts = Counter(unresolved=len(unresolved_ids)//2)
    for ratio in ratios:
        use = ("point" if ratio["point"] is not None else
               "bound" if ratio["display"].startswith(("<",">","≤","≥")) else "unresolved")
        uses[ratio["primaryID"]] = uses[ratio["counterID"]] = use
        counts[use] += 1
    roles = Counter()
    numbers = {entry["id"]: i for i,entry in enumerate(decisions,1)}
    for row in rows:
        row["number"] = numbers[row["id"]]
    for decision in decisions:
        decision["number"] = numbers[decision["id"]]
        role = {"Primary point":"primary", "Paired counter record":"paired"}.get(decision["disposition"], "excluded")
        decision.update(flags[decision["id"]], role=role, ratioUse=uses.get(decision["id"], "none"))
        roles[role] += 1
    graphs = [(parents or {}).get(r["state"]) for r in rows]
    accounting = dict(observations=len(decisions), primary=roles["primary"], paired=roles["paired"],
                      excluded=roles["excluded"], flagged=readiness["flagged"], ratioPoints=counts["point"],
                      ratioBounds=counts["bound"], ratioUnresolved=counts["unresolved"],
                      plottedGraphs=len(set(filter(bool,graphs))), plottedUnknown=sum(not g for g in graphs))
    rows.sort(key=lambda r: (exact_concentration(r["row"]), r["id"]))
    return dict(reference=ref, withheld=withheld, context={k:anchor[k] for k in CONTEXT}, scope=scope, descriptor=descriptor,
                counter=counter, counterConstruct=counter_construct, ambiguousConstruct=len(constructs)>1,
                accounting=accounting, readiness=readiness, ratios=ratios, ledger=decisions, rows=rows, exclusions=omitted, replicates=replicates, methods=METHOD,
                rho=spearman([(r["x"],exact_concentration(r["row"]).copy_negate()) for r in rows]))


def depict(mol, highlight=()):
    from rdkit.Chem.Draw import rdMolDraw2D
    drawing = rdMolDraw2D.MolDraw2DCairo(420,240)
    drawing.drawOptions().padding = 0.10
    drawing.drawOptions().setHighlightColour((0.62,0.80,0.96))
    drawing.DrawMolecule(mol, highlightAtoms=list(highlight))
    drawing.FinishDrawing()
    return base64.b64encode(drawing.GetDrawingText()).decode("ascii")


def cuts(m):
    from rdkit import Chem
    pieces = defaultdict(set)
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        frag = Chem.FragmentOnBonds(m,[b.GetIdx()],dummyLabels=[(1,1)])
        parts = Chem.GetMolFrags(frag,asMols=True)
        if len(parts) != 2:
            continue
        for core, side in (parts, parts[::-1]):
            if 3*core.GetNumHeavyAtoms() >= 2*m.GetNumHeavyAtoms():
                pieces[Chem.MolToSmiles(core)].add(Chem.MolToSmiles(side))
    return pieces


def structures(sar, molecules):
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFMCS, rdFingerprintGenerator
    rows = sar["rows"]
    sar.update(pairs=[], core=None, structureStatus="Choose 2–32 comparable states, each up to 80 heavy atoms.")
    mols = [molecules.get(r["state"]) for r in rows]
    if not 2 <= len(rows) <= 32 or not all(mols):
        return
    common = rdFMCS.FindMCS(mols, timeout=2, ringMatchesRingOnly=True, completeRingsOnly=True,
                            matchChiralTag=True, bondCompare=rdFMCS.BondCompare.CompareOrderExact)
    query = None
    if common.canceled or common.numAtoms < 3:
        sar["structureStatus"] = "Shared core unavailable or timed out. Pair screens remain separate."
    else:
        sar["core"] = common.smartsString
        query = Chem.MolFromSmarts(common.smartsString)
        sar["structureStatus"] = "One shared substructure in blue. Symmetry may give alternative mappings."
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    fps, fragments = [], []
    for i,(m,row) in enumerate(zip(mols, rows)):
        fps.append(fp.GetFingerprint(m))
        fragments.append(cuts(m))
        match = m.GetSubstructMatch(query) if query else ()
        row["png"] = depict(m,match)
        for j in range(i):
            sim = DataStructs.TanimotoSimilarity(fps[j],fps[i])
            delta = row["y"]-rows[j]["y"]
            possibilities = [(core,a,b) for core in fragments[j].keys() & fragments[i].keys()
                             for a in fragments[j][core] for b in fragments[i][core] if a != b]
            change = possibilities[0] if len(possibilities)==1 else None
            large = tenfold(rows[j]["row"], row["row"])
            sar["pairs"].append(dict(a=j,b=i,tanimoto=sim,delta=delta,change=change,tenfold=large,similar=sim>=.8,
                                      ids=[rows[j]["id"],row["id"]],ambiguous=len(possibilities)>1,
                                      cliff=sim >= .8 and large))
    sar["pairs"].sort(key=lambda r: (not r["cliff"],not r["change"],-r["tanimoto"]))


def relationships(molecules, focus):
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize as standard
    if focus not in molecules:
        return {}
    uncharger = standard.Uncharger()
    enumerator = standard.TautomerEnumerator()
    enumerator.SetMaxTautomers(64)
    def keys(m):
        neutral = uncharger.uncharge(Chem.Mol(m))
        direct = Chem.MolToSmiles(m)
        parent = Chem.MolToSmiles(neutral)
        if any(a.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()) or any(
                b.GetStereo()!=Chem.BondStereo.STEREONONE for b in m.GetBonds()):
            return direct, parent, None
        variants = enumerator.Enumerate(neutral)
        if variants.status != standard.TautomerEnumeratorStatus.Completed:
            return direct, parent, None
        return direct, parent, Chem.MolToSmiles(enumerator.PickCanonical(variants))
    target = keys(molecules[focus])
    hints = {}
    for sid, mol in molecules.items():
        if sid == focus:
            continue
        other = keys(mol)
        for a,b,label in zip(target, other, ("Same isomeric graph","Possible charge form","Possible tautomer family")):
            if a and a == b:
                hints[sid] = label
                break
    return hints


def result_inventory(results):
    """Unverified cached measurements must never appear in the provenance appendix."""
    keys = ("id", "kind", "state", "created", "blob", "imported")
    return [{k: row[k] for k in keys if k in row and
             type(row[k]) is (bool if k == "imported" else str)} for row in results]


def assay_reference(assays, job):
    """An explicit empty choice omits SAR. Older requests can infer one unique observation."""
    ref = job.get("reference")
    if "reference" not in job:
        matches = [a["id"] for a in assays if a["row"]["state"] == job["state"]]
        ref = matches[0] if len(matches) == 1 else ""
    if ref:
        check(sum(a["id"] == ref for a in assays) == 1, "Choose one valid reference observation.")
    return ref


def export_context(report):
    """Derive the export identity from the report that was actually rendered."""
    context = {key: report[key] for key in ("id", "revision", "selected")}
    if "scenario" in report:
        context["scenario"] = report["scenario"]
    if "sar" in report:
        context["sar"] = {key: report["sar"][key] for key in
                          ("reference", "descriptor", "counter", "counterConstruct")}
    return context


def analyze(p, job, verify_bbb=None):
    from .projects import by_id
    from rdkit import Chem, rdBase
    check(len(p["states"]) <= 250, "Analyze a project of up to 250 states.")
    selected = by_id(p["states"],job["state"])
    mols, graphs, parents = {}, {}, {}
    for s in p["states"]:
        if not s["warnings"]:
            m = Chem.MolFromSmiles(s["canonical"])
            if m:
                for atom in m.GetAtoms():
                    atom.SetAtomMapNum(0)
                graphs[s["id"]] = Chem.MolToSmiles(m)
                parent=Chem.Mol(m)
                Chem.RemoveStereochemistry(parent)
                parents[s["id"]]=Chem.MolToSmiles(parent)
            if m and m.GetNumHeavyAtoms() <= 80:
                mols[s["id"]] = m
    report = dict(schema="oxiranyl-research/1", project=p["name"], id=p["id"], revision=p["rev"],
                  selected=selected["id"], name=selected["name"], rdkit=rdBase.rdkitVersion,
                  warning="Public or synthetic only. Descriptive, unvalidated. Imported results are historical.",
                  observations=p["assays"], states=[{k:s[k] for k in ("id","name","compound","parent","original",
                  "canonical","properties","binding","warnings")} for s in p["states"]], results=result_inventory(p["results"]))
    if job.get("scenario"):
        report["scenario"] = scenario(job["scenario"])
    ref = assay_reference(p["assays"], job)
    if ref:
        sar = series(p, ref, job.get("descriptor","clogp"), job.get("counter",""), graphs, job.get("counterConstruct",""),parents)
        structures(sar, mols)
        report["sar"] = sar
    hints = relationships(mols, selected["id"])
    forms, local = [], []
    for s in p["states"]:
        sid = s["id"]
        related = s["compound"] == selected["compound"]
        if not related and sid not in hints:
            continue
        candidates = [r for r in reversed(p["results"]) if r["state"] == sid and r["kind"] == "bbb"]
        result = next((r for r in candidates if not r.get("imported")),
                      candidates[0] if candidates else None)
        payload = verify_bbb(result, s) if result and verify_bbb else None
        summary = result["summary"] if payload else {}
        if result and not payload:
            summary = dict(status="Evidence withheld", reason="Saved BBB evidence failed verification. Review the original report.")
        imported = bool(result and result.get("imported"))
        eligible = related and (sid == selected["id"] or hints.get(sid) in ("Same isomeric graph","Possible charge form"))
        reason = ("Different compound or graph" if not eligible else
                  "No result" if not result else "Imported only" if imported else
                  "Unverified" if not payload else "No score" if summary.get("score") is None else "")
        if not reason:
            local.append(summary)
        forms.append(dict(state=sid,name=s["name"],canonical=s["canonical"],related=related,
                          suggestion=hints.get(sid,""),properties=s["properties"],warnings=s["warnings"],
                          eligible=eligible, included=not reason, inclusion=reason or "Included", sourceOverlap=payload["overlap"]["sourceParent"] if payload else None,
                          imported=imported, result=result["id"] if result else None, bbb=summary,
                          png=depict(mols[sid]) if sid in mols and (len(forms)<12 or sid==selected["id"]) else None))
        if payload and not imported and "logD74" in payload:
            forms[-1]["logD74"] = payload["logD74"]
    calls = [x["label"] for x in local if x["label"] in ("Likely BBB+","Likely BBB−")]
    forms.sort(key=lambda f:f["state"] != selected["id"])
    report.update(forms=forms, comparison=dict(count=len(local),
                  spread=max(x["score"] for x in local)-min(x["score"] for x in local) if len(local)>1 else None,
                  deferred=len(local)-len(calls), disagreement=len(set(calls))>1 if len(calls)>1 else None,
                  limit="Latest local scores for matching graphs or possible charge forms in this compound. States are correlated. "
                  "Scores are uncalibrated and cannot determine brain concentration or transport. "
                  "Check source overlap, fitting overlap and similarity separately. No pH weighting."))
    return report


def html(report):
    title = escape(report["project"])
    parts = ['<!doctype html><meta charset="utf-8"><meta http-equiv="Content-Security-Policy" '
             'content="default-src \'none\'; img-src data:; style-src \'unsafe-inline\'">',
             '<style>body{max-width:960px;margin:auto;padding:3em;font:16px system-ui;color:#252629}'
             'pre{white-space:pre-wrap;overflow-wrap:anywhere}figure{display:inline-block;margin:8px}'
             'img{width:240px}figure{max-width:250px;overflow-wrap:anywhere}</style>',
             '<title>'+title+'</title><h1>'+title+'</h1>', '<p>'+escape(report["warning"])+'</p>']
    def compact(obj):
        if isinstance(obj,dict):
            return {k:compact(v) for k,v in obj.items() if k != "png"}
        if isinstance(obj,list):
            return [compact(v) for v in obj]
        return obj
    def display(v):
        if v is None:
            return "—"
        return escape(f"{v:.4g}" if type(v) is float else str(v))

    def table(title, headers, rows):
        parts.append("<h2>"+escape(title)+'</h2><div class="report-table" tabindex="0"><table><thead><tr>')
        parts.extend("<th>"+escape(h)+"</th>" for h in headers)
        parts.append("</tr></thead><tbody>")
        for row in rows:
            parts.append("<tr>"+"".join("<td>"+display(v)+"</td>" for v in row)+"</tr>")
        parts.append("</tbody></table></div>")

    parts.append("<style>.report-table{overflow:auto}table{width:100%;border-collapse:collapse}td,th{min-width:6em}td,th{text-align:left;padding:.6em;"
                 "border-bottom:1px solid #ddd;overflow-wrap:anywhere}th{background:#eff3f2}"
                 "figure,tr{break-inside:avoid}p{line-height:1.5}h2{margin-top:1.6em}</style>")
    parts.append("<p>Registry revision "+display(report["revision"])+" · Focus "+display(report["name"])+
                 " · RDKit "+display(report["rdkit"])+"</p>")
    if report.get("observations") and "sar" not in report:
        parts.append("<p>SAR omitted. Choose a reference observation to compare activity.</p>")
    if "sar" in report:
        sar=report["sar"]
        rows=sar["rows"]
        if ready:=sar.get("readiness"):
            parts.append("<h2>Assay readiness</h2><p>"+display(ready["limits"])+"</p>")
            table("Panel inventory",["Records","Flagged","Matched","Exact","States","Nonstereo graphs","Repeated graphs","Unresolved states"],
                  [[ready[k] for k in ("observations","flagged","primaryRecords","exactPrimaryRecords","states","identifiedParents","repeatedParents","unresolvedStates")]])
            parts.append("<p>Independent structure and series counts unknown. No external panel assessed. "
                         "Planning floors are 60 structures across 6 development series and 20 across 3 additional external series.</p>")
            table("Observation review",["ID","State","Primary context","Kind","Review"],
                  ((a["id"],a["state"],a["primaryContext"],a["category"]," · ".join(a["issues"]) or "Review provenance")
                   for a in ready["records"]))
        if sar.get("withheld"):
            parts.append("<p>SAR withheld · "+display(sar["withheld"])+"</p>")
        parts.append("<p>"+display(sar["methods"])+"</p>")
        primary=sar["context"]["target"]
        parts.append("<p>Primary "+display(primary)+" · Countertarget "+display(sar["counter"] or None)+
                     " · Spearman ρ "+display(sar["rho"])+"</p>")
        def identity(r):
            return f'#{r["number"]} · {r["name"]} · {r["state"]} · {r["id"]}'
        if "accounting" in sar:
            c = sar["accounting"]
            parts.append(f'<p>{c["observations"]} observations · {c["primary"]} primary points · '
                         f'{c["paired"]} paired counters · {c["excluded"]} excluded · {c["flagged"]} flagged for review</p>'
                         f'<p>Ratios · {c["ratioPoints"]} exact · {c["ratioBounds"]} bounds · '
                         f'{c["ratioUnresolved"]} unresolved. Counts are per pair.</p>')
        table("Compared measurements",["State · State ID · Observation ID",sar["descriptor"],"Original","pActivity","Counter / primary"],
              ((identity(r),r["x"],r["row"]["value"]+" "+r["row"]["unit"],r["y"],r["ratio"]) for r in rows))
        if sar.get("ambiguousConstruct"):
            parts.append("<p>Select one counter construct before comparing IC₅₀ ratios.</p>")
        if sar.get("ratios"):
            table("IC₅₀ counter / primary · bounds kept out of point comparisons",
                  ["State","Primary ID","Counter ID","Primary construct","Counter construct","Primary","Counter","Ratio or limit"],
                  ((a["name"]+" · "+a["state"],a["primaryID"],a["counterID"],*a["constructs"],a["primary"],a["counter"],a["display"])
                   for a in sar["ratios"]))
        if sar.get("ledger"):
            table("Point analysis decisions",["ID","State","State ID","Scope","Target","Construct","Observation","Disposition","Ratio review","Record type","Review flags"],
                  ((a["id"],a["name"],a["state"],a["scope"],a["target"],a["construct"],a["reading"],a["disposition"],a["ratioNote"],a.get("category")," · ".join(a.get("issues",[]))) for a in sar["ledger"]))
        if sar.get("replicates"):
            table("Replicates excluded from pooled comparisons",
                  ["State","Type · independence unverified","Target","Construct","Records","Low pActivity","High pActivity","Observation IDs"],
                  ((a["name"]+" · "+a["state"],a.get("kind"),a["target"],a["construct"],a["n"],a["low"],a["high"],
                    ", ".join(r["id"] for r in a["observations"])) for a in sar["replicates"]))
        if sar.get("pairs"):
            table("Structural comparisons",["A","B","Δp (B − A)","Tanimoto","At least tenfold","Similarity ≥ 0.80","Change","Candidate cliff"],
                  ((identity(rows[r["a"]]),identity(rows[r["b"]]),r["delta"],r["tanimoto"],r.get("tenfold"),r.get("similar"),
                    " → ".join(r["change"][1:]) if r["change"] else "Ambiguous mapping" if r.get("ambiguous") else "No mapping",r["cliff"]) for r in sar["pairs"]))
        if sar["exclusions"]:
            table("Excluded observations",["State","Observation ID","Reason"],((r["name"],r["id"],r["reason"]) for r in sar["exclusions"]))
    if "scenario" in report:
        d=report["scenario"]
        parts.append("<h2>Ionization scenario</h2><p>"+display(d["mode"])+" · pKa "+display(d["pka"])+
                     " ± "+display(d["span"])+" · Neutral logP "+display(d["logp"])+" · "+display(d["source"])+
                     "</p><p>"+display(d["assumptions"])+"</p>")
        table("At the specified pH",["pH","Neutral fraction","logD","Low","High"],
              [[d["point"][k] for k in ("ph","neutral","logd","low","high")]])
    table("BBB input sensitivity · 0.24 raw scores",["State","Status","Score","Similarity","Source overlap","Fit overlap","Imported","Relationship","Local range"],
          ((f["name"]+" · "+f["state"],f["bbb"].get("label") or f["bbb"].get("status","No result"),f["bbb"].get("score"),
            f["bbb"].get("similarity"),f["sourceOverlap"],f["bbb"].get("usedForFit"),f["imported"],f.get("suggestion", "Not recorded"),f.get("inclusion", "Not recorded")) for f in report["forms"]))
    comp = report["comparison"]
    if "count" in comp:
        width = display(comp["spread"]) if comp.get("spread") is not None else "Unavailable"
        parts.append("<p>Included forms · " + display(comp["count"]) +
                     " · Raw score range width · " + width + "</p>")
    if any("logD74" in f for f in report["forms"]):
        parts.append("<p>Separate local predictions for the pH 7.4 endpoint. Ionization scenarios and BBB calls are unchanged. "
                     "Model trained on AstraZeneca measurements from ChEMBL via MoleculeNet.</p>")
        table("Predicted logD at pH 7.4",["State","Status","Estimate","Similarity","Parent in fit"],
              ((f["name"]+" · "+f["state"],f["logD74"]["status"],f["logD74"].get("estimate"),f["logD74"].get("similarity"),
                f["logD74"].get("usedForFit")) for f in report["forms"] if "logD74" in f))
    parts.append("<p>"+display(report["comparison"]["limit"])+"</p>")
    for label, section in (("SAR", report.get("sar",{}).get("rows",[])),("Chemical forms",report["forms"])):
        parts.append("<h2>"+label+"</h2>")
        for row in section:
            text = row["name"]+" · "+row["state"]
            if "y" in row:
                text = identity(row) + f' · pActivity {row["y"]:.3f}'
            if row.get("png"):
                parts.append('<figure><img alt="Structure" src="data:image/png;base64,'+row["png"]+
                             '"><figcaption>'+escape(text)+'</figcaption></figure>')
    parts.append("<details><summary>Reported data and saved result identifiers</summary><pre>"+
                 escape(json.dumps(compact(report),ensure_ascii=False,indent=2,allow_nan=False))+"</pre></details>")
    return "".join(parts)
