"""Reference-only analysis after the prediction lock. No coordinate modification."""
from collections import defaultdict
import math

import gemmi
import numpy as np
from scipy.spatial.distance import cdist, pdist
from scipy.stats import binomtest

from unbound_0150 import check, err, path, sha


def records(block, category):
    data = block.get_mmcif_category("_"+category+".")
    for row in zip(*data.values(), strict=True):
        yield dict(zip(map(str.lower,data), (x or "" for x in row), strict=True))


def block(text):
    return gemmi.cif.read_string(text).sole_block()


def atoms(b):
    rows = list(records(b,"atom_site"))
    model = rows[0]["pdbx_pdb_model_num"]
    return [a for a in rows if a["pdbx_pdb_model_num"] == model and
            a["type_symbol"].upper() not in ("H","D","T")]


def xyz(a):
    p = [float(a["cartn_"+k]) for k in "xyz"]
    check(all(map(math.isfinite,p)) and 0 <= float(a["occupancy"]) <= 1, "invalid coordinates")
    return p


def baseline(text, chain):
    # One site per residue and atom name. Highest occupancy then lexical alt ID.
    points = {}
    for a in atoms(block(text)):
        if a["label_seq_id"] and a["auth_asym_id"] == chain and float(a["occupancy"]) > 0:
            key = a["label_seq_id"], a["label_atom_id"]
            value = -float(a["occupancy"]),a["label_alt_id"],xyz(a)
            points[key] = min(value,points.get(key,value))
    check(points,"missing protein centroid")
    return np.mean([p[2] for p in points.values()],axis=0).tolist()


def mapping(b, row, index):
    seqs = list(records(b,"entity_poly"))
    check(len(seqs)==1 and seqs[0]["type"]=="polypeptide(L)", "polymer count or type")
    seq = "".join(seqs[0]["pdbx_seq_one_letter_code_can"].split())
    check(sha(seq.encode())==row["sequence"], "construct drift")
    check(b.find_value("_exptl.method").strip("'\"") == "X-RAY DIFFRACTION"
          and math.isclose(float(b.find_value("_refine.ls_d_res_high")),row["resolution"][index],
                           abs_tol=.01), "method or resolution drift")
    aa = defaultdict(list)
    observed = set()
    protein, extra = [], []
    for a in atoms(b):
        xyz(a)
        if not a["label_seq_id"]:
            extra.append(a)
            continue
        check(a["label_asym_id"]==row["label"] and a["auth_asym_id"]==row["chain"]
              and a["label_entity_id"]==seqs[0]["entity_id"], "unexpected chain")
        n = int(a["label_seq_id"])
        res = gemmi.find_tabulated_residue(a["label_comp_id"])
        check(1<=n<=len(seq) and res.one_letter_code==seq[n-1], "residue mismatch")
        if float(a["occupancy"])>0:
            observed.add(n)
            protein.append(xyz(a))
            if a["label_atom_id"]=="CA":
                check(a["type_symbol"]=="C","invalid alpha carbon")
                aa[n].append(xyz(a))
    check(all(len(v)==1 for v in aa.values()), "ambiguous CA mapping")
    return {k:v[0] for k,v in aa.items()}, extra, protein, len(observed)


def fit(source,target,stats,observed=None):
    keys = sorted(source.keys() & target.keys())
    n = len(keys)
    observed = observed or [len(source),len(target)]
    stats.update(correspondences=n, observed=observed,
                 mappingSHA256=sha(str(keys).encode()))
    check(n >= 50 and 10*n >= 9*max(observed), "CA coverage")
    x,y = [np.array([m[k] for k in keys],dtype=float) for m in (source,target)]
    a,b = x-x.mean(axis=0),y-y.mean(axis=0)
    u,s,v = np.linalg.svd(a.T@b)
    check(s[1] > s[0]*1e-9 and s[1]>0, "degenerate CA fit")
    r = u @ np.diag([1,1,np.sign(np.linalg.det(u@v))]) @ v
    t = y.mean(axis=0)-x.mean(axis=0)@r
    check(np.isclose(np.linalg.det(r),1) and np.allclose(pdist(x@r+t),pdist(x),atol=1e-7,rtol=0),
          "invalid transform")
    rms = float(np.sqrt(np.square(x@r+t-y).sum()/n))
    stats.update(fitRMSD=rms, largeFit=rms>2)
    return r,t


def target(bound, ccd, extra, row):
    code = row["ccd"]
    comp = list(records(ccd,"chem_comp"))
    check(len(comp)==1 and comp[0]["id"]==code and comp[0]["type"].lower()=="non-polymer",
          "component identity")
    expected = [(a["atom_id"],a["type_symbol"].upper()) for a in records(ccd,"chem_comp_atom")
                if a["type_symbol"].upper() not in ("H","D","T")]
    ligand = [a for a in extra if a["label_comp_id"]==code]
    check(len({(a["label_asym_id"],a["auth_seq_id"],a["pdbx_pdb_ins_code"]) for a in ligand})==1
          and all(a["label_asym_id"]==row["ligandLabel"] and a["auth_comp_id"]==code
                  and a["group_pdb"]=="HETATM" for a in ligand), "copy or label mismatch")
    check(all(not a["label_alt_id"] and float(a["occupancy"])==1 for a in ligand), "ligand occupancy or alternate")
    check(10<=len(expected)==len({x[0] for x in expected})==row["heavy"]<=50
          and sorted(expected)==sorted((a["label_atom_id"],a["type_symbol"].upper()) for a in ligand),
          "incomplete CCD correspondence")
    for link in records(bound,"struct_conn"):
        if link["conn_type_id"].lower().startswith(("covale","metalc","modres","disulf")):
            check(all(link.get(f"ptnr{k}_label_comp_id")!=code and
                      link.get(f"ptnr{k}_label_asym_id")!=row["ligandLabel"] for k in (1,2)),
                  "ligand connection")
    return np.array([xyz(a) for a in ligand])


def neighbors(extra, points):
    if not extra:
        return [0,0]
    ds = cdist([xyz(a) for a in extra],points).min(axis=1)
    near = [a for a,d in zip(extra,ds,strict=True) if d<=4]
    water = sum(a["label_comp_id"] in ("WAT","HOH","DOD") for a in near)
    return [len(near)-water,water]


def metrics(points, prediction):
    center = points.mean(axis=0)
    def dist(c):
        return math.dist(c,center)
    candidates = prediction["candidates"]
    def detail(c):
        return dict(rank=c["rank"]+1, distance=dist(c["center"]), blocked=c["sourceBlocked"],
                    oversized=not c["boxEligible"],
                    contains=bool(np.max(np.abs(points-c["center"])) <= c["side"]/2-2))
    first = detail(candidates[0]) if candidates else None
    best = min((detail(c) for c in candidates), key=lambda d:d["distance"], default=None)
    usable = next((detail(c) for c in candidates if not c["issues"]), None)
    base = dist(prediction["baseline"]) if "baseline" in prediction else None
    def hit(x):
        return x is not None and x["distance"]<=6
    usable_box = hit(usable) and usable["contains"]
    return dict(first=first, nearest=best, applicable=usable, baseline=base,
                firstHit=hit(first), anyHit=hit(best), centroidHit=base is not None and base<=6,
                applicableHit=hit(usable), boxHit=usable_box, complete=usable_box and prediction["automatic"])


def score(pair, pred):
    result = dict(apo=pair["apo"],holo=pair["holo"],ccd=pair["ccd"],assessable=False)
    try:
        data = {}
        for key in ("apo","holo","ccd"):
            raw = path(key,pair[key]).read_bytes()
            result[key+"SHA256"] = sha(raw)
            data[key] = block(raw.decode())
            check(data[key].name.upper()==pair[key], "entry mismatch")
        apo, extra, _, n_apo = mapping(data["apo"],pair,0)
        holo, ligands, protein, n_holo = mapping(data["holo"],pair,1)
        r,t = fit(holo,apo,result,[n_holo,n_apo])
        ligand = target(data["holo"],data["ccd"],ligands,pair)
        check(cdist(ligand,protein).min()<=4, "no protein contact")
        others = [a for a in ligands if a["label_comp_id"]!=pair["ccd"]]
        result["holoNeighbors"] = neighbors(others,ligand)
        transformed = ligand@r+t
        result["apoNeighbors"] = neighbors(extra,transformed)
        check(result["apoNeighbors"][0]==0, "occupied site")
        check(result["holoNeighbors"][0]==0,"bound component ambiguity")
        result.update(metrics(transformed,pred))
        result["assessable"] = True
    except Exception as e:
        result["hold"] = err(e)
    return result


def report(plan, predictions, lock):
    rows = [score(pair,pred) for pair,pred in zip(plan["pairs"],predictions["rows"],strict=True)]
    ok = [r for r in rows if r["assessable"]]
    paired = [r for r in ok if r["first"] and r["baseline"] is not None]
    counts = {}
    for key in ("firstHit","anyHit","centroidHit","applicableHit","boxHit","complete"):
        n = sum(r[key] for r in ok)
        counts[key] = dict(success=n, attempted=len(rows), assessable=len(ok),
                           conditional95=list(binomtest(n,len(ok)).proportion_ci()) if ok else None)
    compare = {name:sum((r["firstHit"],r["centroidHit"])==pair for r in paired)
               for name,pair in [("firstOnly",(True,False)),("centroidOnly",(False,True)),
                                 ("both",(True,True)),("neither",(False,False))]}
    compare.update(missing=len(ok)-len(paired), unassessable=len(rows)-len(ok))
    return dict(predictionsSHA256=lock, rows=rows, counts=counts, paired=compare,
                automatic=sum(r["automatic"] for r in predictions["rows"]))
