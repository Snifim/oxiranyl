"""Opt-in RCSB public metadata discovery. No structure files or uploads."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import time

CACHE = Path("build/apopairs/meta")
DEVELOPMENT = "1IEP 3ERT 3PTB 3TCT 1FKJ 1RBP 2PRG 1YET 2W26 1DRF 3MXF 1X70 8P0T".split()


def get(key, url, query=None):
    p = CACHE / key
    if not p.exists():
        time.sleep(.25)
        args = ["curl", "-fsSL", "--max-time", "120", "--retry", "2"]
        if query:
            args += ["--get", "--data-urlencode", query[0] + "@-"]
        data = subprocess.check_output(args + [url], input=query[1].encode() if query else None)
        if query:
            obj = json.loads(data)
            if "errors" in obj or "status" in obj:
                raise ValueError(str(obj)[:600])
        p.write_bytes(data)
    return p.read_text()


def search(kind):
    conditions = [
        ("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
        ("rcsb_entry_info.resolution_combined", "less_or_equal", 2.5),
        ("rcsb_entry_info.deposited_polymer_entity_instance_count", "equals", 1),
        ("rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", "9606"),
        ("rcsb_entry_info.nonpolymer_entity_count", "equals" if kind == "apo" else "greater", 0),
    ]
    query = dict(query=dict(type="group", logical_operator="and", nodes=[
        dict(type="terminal", service="text", parameters=dict(attribute=k, operator=op, value=v))
        for k, op, v in conditions]), return_type="entry",
        request_options=dict(return_all_hits=True, results_content_type=["experimental"]))
    data = json.loads(get(kind+".json", "https://search.rcsb.org/rcsbsearch/v2/query",
                          ("json", json.dumps(query, separators=(",", ":")))))
    ids = {r["identifier"] for r in data["result_set"]}
    assert len(ids) == data["total_count"]
    return ids


def digest(text):
    return sha256(text.encode()).hexdigest()


def entries(ids):
    fields = """rcsb_id struct{title} exptl{method} rcsb_entry_info{resolution_combined deposited_polymer_entity_instance_count}
    assemblies{rcsb_id rcsb_assembly_info{polymer_entity_instance_count}}
    polymer_entities{entity_poly{pdbx_seq_one_letter_code_can type}
    rcsb_polymer_entity_container_identifiers{uniprot_ids auth_asym_ids asym_ids}
    pfams{rcsb_pfam_accession}} nonpolymer_entities{nonpolymer_comp{chem_comp{id name formula type}
    rcsb_chem_comp_info{atom_count_heavy}}}"""
    result = {}
    for k in range(0, len(ids), 70):
        batch = ids[k:k+70]
        q = "{entries(entry_ids:"+json.dumps(batch, separators=(",", ":"))+"){"+fields+"}}"
        rows = json.loads(get(digest(q)+".json", "https://data.rcsb.org/graphql", ("query", q)))
        rows = {r["rcsb_id"]: r for r in rows["data"]["entries"]}
        if set(batch) != rows.keys():
            raise ValueError("missing metadata "+str(set(batch)-rows.keys()))
        result.update(rows)
    return result


def groups():
    a, b = search("apo"), search("holo")
    if a & b:
        raise ValueError("overlapping pools")
    clusters = get("clusters.txt", "https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-100.txt")
    found = set()
    for line in clusters.splitlines():
        ids = {s[:4] for s in line.split() if re.fullmatch("[0-9][A-Z0-9]{3}_1", s)}
        if ids & a and ids & b and not ids.intersection(DEVELOPMENT):
            found.add((tuple(sorted(ids & a)), tuple(sorted(ids & b))))
    return sorted(found, key=lambda pair: digest("oxiranyl-0150|" + "|".join(pair[0])))



def frame():
    pool = groups()
    def sample(ids, n):
        return sorted(ids, key=lambda k: digest("oxiranyl-0150|" + k))[:n]
    return [(sample(a, 1)[0], sample(b, 5)) for a, b in pool]


def collect():
    ids = sorted({i for a, bs in frame() for i in [a]+bs})
    return entries(ids)



def domains(r):
    return sorted({dom["rcsb_pfam_accession"] for p in r["polymer_entities"] for dom in p["pfams"] or []})


def identity(r):
    if (len(r["polymer_entities"]) != 1 or not r["assemblies"]
            or any(a["rcsb_assembly_info"]["polymer_entity_instance_count"] != 1 for a in r["assemblies"])):
        return
    p = r["polymer_entities"][0]
    info = p["rcsb_polymer_entity_container_identifiers"]
    seq = "".join(p["entity_poly"]["pdbx_seq_one_letter_code_can"].split())
    if (not domains(r) or len(info["uniprot_ids"] or []) != 1
            or len(info["auth_asym_ids"]) != 1 or p["entity_poly"]["type"] != "polypeptide(L)"
            or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{50,}", seq)):
        return
    return dict(sequence=digest(seq), uniprot=info["uniprot_ids"][0], family=domains(r),
                chain=info["auth_asym_ids"][0], label=info["asym_ids"][0])


def check(a,b,exclude):
    who = identity(a)
    if not who or who != identity(b):
        return "assembly or identity"
    if set(who["family"]) & exclude:
        return "development family"
    if a["nonpolymer_entities"] or not b["nonpolymer_entities"]:
        return "ligand status"
    ligand = []
    for e in b["nonpolymer_entities"]:
        c = e["nonpolymer_comp"]["chem_comp"]
        n = e["nonpolymer_comp"]["rcsb_chem_comp_info"]["atom_count_heavy"]
        elements = set(re.findall("[A-Z][a-z]?", c["formula"]))
        if elements - set("C H O N F Cl Br I S P".split()):
            return "elements"
        if n >= 10:
            if n > 50 or c["type"].lower() != "non-polymer" or "C" not in elements:
                return "component type"
            ligand.append((c["id"], n))
    if len(ligand) != 1:
        return "component count"
    return dict(who, apo=a["rcsb_id"], holo=b["rcsb_id"], ccd=ligand[0][0], heavy=ligand[0][1],
                resolution=[x["rcsb_entry_info"]["resolution_combined"][0] for x in (a,b)])


def screen():
    dev = entries(DEVELOPMENT)
    exclude = set().union(*(domains(r) for r in dev.values())) | {"PF00069"}
    d = collect()
    for a, bs in frame():
        for b in bs:
            yield a, b, check(d[a], d[b], exclude)



def copies():
    ids = sorted(b for a,b,r in screen() if isinstance(r,dict))
    q = "{entries(entry_ids:"+json.dumps(ids, separators=(",", ":"))+"){rcsb_id nonpolymer_entities{rcsb_nonpolymer_entity_container_identifiers{nonpolymer_comp_id asym_ids}}}}"
    data = json.loads(get(digest(q)+".json", "https://data.rcsb.org/graphql", ("query",q)))
    return {e["rcsb_id"]: {x["nonpolymer_comp_id"]: x["asym_ids"] for t in e["nonpolymer_entities"]
            for x in [t["rcsb_nonpolymer_entity_container_identifiers"]]} for e in data["data"]["entries"]}



# Manual exclusions from titles, experiment and component metadata only.
DROP = {
    "2I3U": "inhibitor complex title", "2E3S": "co-crystallized lipid",
    "5NFA": "complex with another compound", "4WKF": "complex with chitobiose",
    "3U0V": "covalent", "4CXI": "possible adduct", "6IBD": "fragment screen",
    "9ILB": "fragment screen", "6GLF": "metal context", "1E8Y": "kinase context",
    "2FY2": "coenzyme", "9Z70": "buffer"
}


def manifest():
    counts = Counter()
    chosen, decisions, used = [], [], set()
    instances = copies()
    for a,b,r in screen():
        if isinstance(r, str):
            reason = r
        elif a in DROP:
            reason = DROP[a]
        elif len(instances[b][r["ccd"]]) != 1:
            reason = "multiple copies"
        elif used.intersection(r["family"]):
            reason = "repeated domain"
        elif len(chosen) == 12:
            reason = "cap"
        else:
            reason = "locked"
            used.update(r["family"])
            chosen.append(dict(r, ligandLabel=instances[b][r["ccd"]][0]))
        decisions.append([a,b,reason])
        counts[reason] += 1
    return dict(schema="oxiranyl-unbound/1", source="61887e84228f4d5036e2685d7d599d67b51ec353",
                metadataUTC="2026-12-29", development=DEVELOPMENT, clusters=len(groups()),
                pool={k:len(search(k)) for k in ["apo","holo"]},
                clusterSHA256=sha256((CACHE/"clusters.txt").read_bytes()).hexdigest(),
                idsSHA256={k:digest(" ".join(sorted(search(k)))) for k in ["apo","holo"]},
                counts=dict(counts), pairs=chosen), decisions


if __name__ == "__main__":
    plan, decisions = manifest()
    for name, obj in [("plan", plan), ("screen", decisions)]:
        (CACHE.parent / (name+".json")).write_text(json.dumps(obj, indent=2, sort_keys=True)+"\n")
    print(plan["counts"])
    print([(r["apo"], r["holo"], r["ccd"]) for r in plan["pairs"]])
