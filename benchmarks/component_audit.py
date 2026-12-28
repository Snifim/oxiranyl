"""Development control for two independently supplied, explicitly mapped component inventories.

Only synthetic controls. No file parser, assembly generation or chemistry perception.
The expected digest has to come from outside the compared export.
"""
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import re

SCHEMA = "oxiranyl-synthetic-components/1"
ATOM = "id part authSeq labelSeq insertion residue name alt occupancy element charge isotope aromatic tetra xyz"
BOND = "a b order geometry references"
PROFILE = "sourceSHA256 reader model assembly frame units hydrogens"
LIMIT = Decimal("0.02")


class Incomplete(ValueError):
    """No interpretable correspondence could be established."""


def require(value, reason):
    if not value:
        raise Incomplete(reason)


def digest(raw):
    return sha256(raw).hexdigest()


def parse(raw):
    def pairs(values):
        obj = dict(values)
        require(len(obj)==len(values), "Duplicate JSON field")
        return obj

    require(type(raw) is bytes and 0 < len(raw) <= 8_000_000, "Invalid document size")
    try:
        return json.loads(raw.decode("utf-8"), object_pairs_hook=pairs,
                          parse_float=Decimal, parse_constant=lambda _: None)
    except (UnicodeError, ValueError, RecursionError, ArithmeticError) as exc:
        raise Incomplete("Unreadable or ambiguous component document") from exc


def fields(obj, keys):
    require(type(obj) is dict and set(obj)==set(keys.split()), "Unexpected or missing inventory fields")


def token(text, blank=False):
    return type(text) is str and ((blank and text=="") or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._'+-]{0,79}",text))


def index(rows, keys):
    require(type(rows) is list and 0<len(rows)<=100000, "Missing or oversized inventory")
    result = {}
    for row in rows:
        fields(row,keys)
        key=row["id"]
        require(token(key) and key not in result,"Duplicate or invalid map ID")
        result[key]=row
    return result


def finite(v):
    if type(v) is int:
        return abs(v)<100000
    return (type(v) is Decimal and v.is_finite() and -18<=v.as_tuple().exponent<=4
            and v.copy_abs()<100000)


def molecule(doc):
    fields(doc,"profile components atoms bonds")
    profile=doc["profile"]
    fields(profile,PROFILE)
    require(profile["units"]=="angstrom" and profile["hydrogens"]=="mapped-explicit"
            and all(token(profile[k]) for k in ("reader","assembly","frame"))
            and re.fullmatch("[0-9a-f]{64}",str(profile["sourceSHA256"]))
            and type(profile["sourceSHA256"]) is str
            and type(profile["model"]) is int and profile["model"]>=1, "Unresolved inventory provenance")
    parts=index(doc["components"],"id operator authChain labelChain record graph")
    for p in parts.values():
        require(p["graph"] in ("declared-complete","monatomic-ion") and all(token(p[k]) for k in ("operator","labelChain"))
                and token(p["authChain"],blank=True) and p["record"] in ("ATOM","HETATM"),
                "Unresolved assembly instance or chain")
    atoms=index(doc["atoms"],ATOM)
    seen=set()
    owners={}
    neighbors={i:set() for i in atoms}
    members={part:set() for part in parts}
    incident={i:[] for i in atoms}
    for i,a in atoms.items():
        require(token(a["part"]) and a["part"] in parts,"Unassigned atom")
        p=parts[a["part"]]
        members[a["part"]].add(i)
        require(type(a["authSeq"]) is int and type(a["labelSeq"]) is int and a["labelSeq"]>0
                and token(a["residue"]) and token(a["name"]) and token(a["insertion"],blank=True)
                and len(a["insertion"])<=1 and a["alt"]=="" and finite(a["occupancy"])
                and a["occupancy"]==1,"Unresolved residue or atom site")
        for namespace in ("auth","label"):
            location=(p["operator"],namespace,p[namespace+"Chain"],a[namespace+"Seq"],
                      a["insertion"] if namespace=="auth" else "")
            owner=(a["part"],a["residue"],a["authSeq"],a["labelSeq"],a["insertion"])
            require(owners.setdefault(location,owner)==owner,"Ambiguous residue assignment")
            identity=(*location,a["name"])
            require(identity not in seen,"Ambiguous atom correspondence")
            seen.add(identity)
        require(a["element"] in ("C","N","O","S","P","H","Se","Mg","Zn","Cl","Na")
                and type(a["charge"]) is int and abs(a["charge"])<=8
                and type(a["isotope"]) is int and 0<=a["isotope"]<=300
                and type(a["aromatic"]) is bool and a["tetra"] in ("na","even","odd"),
                "Unknown or unsupported atom chemistry")
        require(type(a["xyz"]) is list and len(a["xyz"])==3 and all(map(finite,a["xyz"])),
                "Invalid or unsupported coordinate precision")
    require(set(parts)=={a["part"] for a in atoms.values()},"Empty component")
    bonds={}
    require(type(doc["bonds"]) is list and len(doc["bonds"])<=300000,"Missing or oversized graph")
    for edge in doc["bonds"]:
        fields(edge,BOND)
        i,j=edge["a"],edge["b"]
        require(token(i) and token(j) and i!=j and i in atoms and j in atoms,"Dangling bond")
        order=edge["order"]
        refs=edge["references"]
        stereo=edge["geometry"]
        require(order in ("single","double","triple","aromatic","coordination") and
                (stereo=="na" and refs==[] or order=="double" and stereo in ("same","opposite")
                 and type(refs) is list and len(refs)==2 and all(token(s) for s in refs)),
                "Unresolved bond order or geometry")
        if j<i:
            i,j,refs=j,i,refs[::-1]
        require((i,j) not in bonds,"Duplicate bond")
        bonds[i,j]=(order,stereo,refs)
        incident[i].append(order)
        incident[j].append(order)
        if order!="coordination":
            neighbors[i].add(j)
            neighbors[j].add(i)
    for (i,j),(order,_,refs) in bonds.items():
        if refs:
            require(len({i,j,*refs})==4 and refs[0] in neighbors[i] and refs[1] in neighbors[j],
                    "Unmapped geometric reference atoms")
        if order=="aromatic":
            require(atoms[i]["aromatic"] and atoms[j]["aromatic"],"Unresolved aromatic edge")
    for part,ids in members.items():
        if parts[part]["graph"]=="monatomic-ion":
            require(len(ids)==1,"Monatomic ion contains several atoms")
            i=next(iter(ids))
            el=atoms[i]["element"]
            require(el in ("Mg","Zn","Na","Cl") and
                    atoms[i]["charge"]=={"Mg":2,"Zn":2,"Na":1,"Cl":-1}[el] and not neighbors[i],
                    "Unsupported monatomic ion")
        else:
            require(all(neighbors[i] for i in ids),"Missing covalent connectivity")
            pending=[next(iter(ids))]
            connected=set()
            while pending:
                i=pending.pop()
                if i not in connected:
                    connected.add(i)
                    pending.extend(j for j in neighbors[i] if j in ids and j not in connected)
            require(connected==ids,"Disconnected component graph")
    for i,a in atoms.items():
        if a["aromatic"]:
            require(incident[i].count("aromatic")>=2,"Missing aromatic connectivity")
        if a["tetra"]!="na":
            require(incident[i]==["single"]*4,"Tetrahedral parity needs four mapped single bonds")
        if a["element"]=="H":
            require(incident[i]==["single"] and all(atoms[j]["element"]!="H" and
                    bonds[tuple(sorted((i,j)))][0]=="single" for j in neighbors[i]),
                    "Unresolved hydrogen parent")
    return parts,atoms,bonds


def expected(raw):
    plan=parse(raw)
    fields(plan,"schema inventory roles")
    require(plan["schema"]==SCHEMA,"Unknown plan schema")
    parts,atoms,bonds=molecule(plan["inventory"])
    roles=index(plan["roles"],"id action reason")
    require(set(roles)==set(parts) and all(r["action"] in ("retain","exclude") and
            type(r["reason"]) is str and r["reason"].strip() for r in roles.values()),
            "Every component requires one reasoned disposition")
    keep={i for i,r in roles.items() if r["action"]=="retain"}
    require(keep,"Nothing retained")
    retained={i for i,a in atoms.items() if a["part"] in keep}
    for i,j in bonds:
        require((i in retained)==(j in retained),"Unreviewed bond or coordination across exclusion")
    return plan["inventory"]["profile"],parts,atoms,bonds,keep,retained


def freeze(plan_bytes):
    expected(plan_bytes)
    return digest(plan_bytes)


def compare(plan_bytes, committed, observed_bytes):
    result=dict(schema=SCHEMA, status="Unassessed", graphVerified=False, assemblyVerified=False,
                releaseAuthorized=False, scientificPromotion=False, scope="Synthetic correspondence only",
                fileBytesVerified=False, independentCustodyVerified=False)
    try:
        require(type(plan_bytes) is bytes and len(plan_bytes)<=8_000_000 and digest(plan_bytes)==committed,
                "Expected plan changed after commitment")
        profile,parts,atoms,bonds,keep,retained=expected(plan_bytes)
        observed=parse(observed_bytes)
        fields(observed,"schema planSHA256 exportSHA256 inventory")
        require(observed["schema"]==SCHEMA and observed["planSHA256"]==committed and
                type(observed["exportSHA256"]) is str and
                re.fullmatch("[0-9a-f]{64}",observed["exportSHA256"]),"Missing comparison binding")
        seen,sites,edges=molecule(observed["inventory"])
        common=retained & sites.keys()
        wanted={k:v for k,v in bonds.items() if k[0] in retained}
        with localcontext() as ctx:
            ctx.prec=60
            shifts={i:sum((Decimal(x)-Decimal(y))**2 for x,y in zip(atoms[i]["xyz"],sites[i]["xyz"]))
                    for i in common}
            displaced=sorted(i for i,s in shifts.items() if s>LIMIT**2)
            maximum=str(max(shifts.values()).sqrt()) if shifts else None
        issues=dict(
            provenance=sorted(k for k in profile if observed["inventory"]["profile"][k]!=profile[k]),
            missingComponents=sorted(keep-seen.keys()),
            unexpectedComponents=sorted(seen.keys()-parts.keys()),
            excludedPresent=sorted((parts.keys()-keep)&seen.keys()),
            changedInstances=sorted(i for i in keep&seen.keys() if
                                    any(parts[i][k]!=seen[i][k] for k in ("operator","authChain","labelChain","graph"))),
            missingAtoms=sorted(retained-sites.keys()),
            unexpectedAtoms=sorted(sites.keys()-atoms.keys()),
            excludedAtoms=sorted(sites.keys()&(atoms.keys()-retained)),
            changedAtoms=sorted(i for i in common if any(atoms[i][k]!=sites[i][k] for k in atoms[i] if k!="xyz")),
            changedBonds=[list(k) for k in sorted(wanted.keys()|edges.keys()) if wanted.get(k)!=edges.get(k)],
            displacedAtoms=displaced)
        result.update(status="Mismatch" if any(issues.values()) else "Records match",
                      expectedSHA256=committed,observedSHA256=digest(observed_bytes),
                      declaredSourceSHA256=profile["sourceSHA256"],declaredExportSHA256=observed["exportSHA256"],
                      retainedAtoms=len(retained),mappedAtoms=len(common),maxShiftAngstrom=maximum,
                      toleranceAngstrom=float(LIMIT),issues=issues)
    except ArithmeticError:
        result["reason"]="Unrepresentable values"
    except Incomplete as exc:
        result["reason"]=str(exc)
    return result
