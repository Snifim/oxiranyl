"""Apply one fixed reference transform per pair after all alternate searches."""
from collections import Counter
import math
import numpy as np
from scipy.spatial.distance import cdist

from unbound_0150 import check, path
import unbound_score_0150 as ref


def unique_ca(block, pair, index):
    # Mask the atom-name field in a disposable CIF table only. This retains every
    # observed residue in the coverage denominator, even if its only atom is CA.
    ca = [a for a in ref.atoms(block) if a["label_seq_id"] and a["label_atom_id"]=="CA"]
    counts = Counter(a["label_seq_id"] for a in ca)
    omit = {a["id"] for a in ca if counts[a["label_seq_id"]]!=1 or a["label_alt_id"]
            or float(a["occupancy"])!=1}
    view = ref.block(block.as_string())
    for cell in view.find("_atom_site.", ["id","label_atom_id"]):
        if cell[0] in omit:
            cell[1] = "MASKED"
    return ref.mapping(view,pair,index)


def local_support(a,b,contacts,r,t,stats):
    keys = sorted(contacts.intersection(a,b))
    stats.update(contactResidues=len(contacts), matchedContacts=len(keys))
    check(len(keys)>=3,"fewer than three matched contacts")
    source,target = [np.asarray([d[k] for k in keys]) for d in (a,b)]
    for points in (source,target):
        check(np.linalg.matrix_rank(points-points.mean(axis=0),tol=1e-6)>=2,"collinear contacts")
    residual = np.linalg.norm(source@r+t-target,axis=1)
    stats.update(localMax=float(max(residual)),localRMS=float(np.sqrt(np.mean(residual**2))))
    check(stats["localRMS"]<=2,"local fit exceeds limit")


def fixed_contacts(protein,ligand,stats):
    d = cdist([ref.xyz(x) for x in protein],ligand).min(axis=1)
    names = Counter((x["label_seq_id"],x["label_atom_id"]) for x in protein)
    all_contacts, fixed = set(), set()
    for x,dist in zip(protein,d,strict=True):
        if dist<=4 and float(x["occupancy"])>0:
            key = int(x["label_seq_id"])
            all_contacts.add(key)
            if (not x["label_alt_id"] and float(x["occupancy"])==1
                    and names[x["label_seq_id"],x["label_atom_id"]]==1):
                fixed.add(key)
    stats["uncertainContactOnly"] = len(all_contacts-fixed)
    return fixed


def reference(pair,stats):
    apo,bound,ccd = [ref.block(path(key,pair[key]).read_text()) for key in ("apo","holo","ccd")]
    mapping = ref.mapping if stats["originallyAssessable"] else unique_ca
    a,extra,_,n_a = mapping(apo,pair,0)
    b,ligands,_,n_b = mapping(bound,pair,1)
    r,t = ref.fit(b,a,stats,[n_b,n_a])
    check(not stats["largeFit"],"global fit exceeds limit")
    ligand = ref.target(bound,ccd,ligands,pair)
    contacts = fixed_contacts([x for x in ref.atoms(bound) if x["label_seq_id"]],ligand,stats)
    local_support(b,a,contacts,r,t,stats)
    points = ligand@r+t
    stats["apoNeighbors"] = ref.neighbors(extra,points)
    stats["boundNeighbors"] = ref.neighbors([a for a in ligands if a["label_comp_id"]!=pair["ccd"]],ligand)
    check(stats["apoNeighbors"][0]==0 and stats["boundNeighbors"][0]==0,"other site component")
    return points


def evaluate(proposals,points):
    center = points.mean(axis=0)
    results = []
    for site in proposals:
        distance = math.dist(site["center"],center)
        contains = bool(np.max(abs(points-site["center"]))<=site["side"]/2-2)
        results.append(dict(rank=site["rank"],distance=distance,hit=distance<=6,contains=contains))
    def first(key):
        return next((r for site,r in zip(proposals,results,strict=True) if site[key]),None)
    return dict(first=results[0] if results else None,
                nearest=min(results,key=lambda x:x["distance"],default=None),
                withinSix=[r["rank"] for r in results if r["hit"]],
                firstApplicable=first("applicable"),firstWaterReview=first("waterReview"))
