"""Storage and wire-format fixtures only. No molecular data or calculation engines."""
from copy import deepcopy
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from chemflow import projects as p, project_links as links
from chemflow.project_diagnostics import verify


def seal(doc, payload):
    row = doc["rows"][0]
    row["screenRecord"] = p.encode(payload)
    row["recordSHA256"] = p.digest(row["screenRecord"])
    return row


def fixture():
    plan = dict(temperatures=[298], seed=42, intervals=2, steps=20, timestepFs=2,
                equil=25001, replicates=2, run=1, rank=1, formula="mock", model="docking",
                preparation="a"*64)
    diag = dict(flags=[],tailSamples=5,tailMeanK=298,tailMeanBar=1,densityChangePct=2,
                halfChangeK=2,offsetK=5)
    record = dict(temperature=298,seed=42,leg=0,key="20260101-123456-abcdef1234",
                  revision="b"*64,plan=plan,meanK=303,diagnostics=diag,
                  traces=dict(kelvin=[302,303,304],ps=[0,0.02,0.04],rmsd=[0,1,1],
                              potential=[1,2,3],bar=[1,0,-1],density=[1.02,1,1],volume=[9,9,9]),
                  npt=[dict(phase="NPT",step=25001+(j*25001+9)//10,leg=0,
                            kelvin=302 if j==10 else 297,bar=1,density=1.02 if j==10 else 1) for j in range(6,11)])
    row = dict(temperature=298,seed=42,status="Recorded",diagnostics=diag,
               observed=dict(temperature=298,seed=42,samples=3,late=5))
    doc = dict(key=record["key"],viewRevision=record["revision"],plan=plan,
               rows=[row,dict(temperature=298,seed=43,status="Pending")])
    seal(doc,record)
    return doc,record


class DiagnosticRecords(unittest.TestCase):
    def test_boundary_is_shared_even_after_resealing(self):
        for field in ("bar", "density", "kelvin"):
            with self.subTest(field=field):
                doc, record = fixture()
                record["npt"][-1][field] += 0.125
                with self.assertRaisesRegex(ValueError, "sample zero"):
                    verify(doc, seal(doc, record), 0)

    def test_corrupt_or_swapped_record(self):
        doc,record = fixture()
        row = doc["rows"][0]
        self.assertEqual(verify(doc,row,0)["late"],5)
        record["traces"]["bar"].reverse()  # Even the same mean needs the right bytes.
        row["screenRecord"] = p.encode(record)
        with self.assertRaisesRegex(ValueError,"Changed"):
            verify(doc,row,0)
        for field,value in (("leg",False),("key","other"),("revision","c"*64),("seed",43),
                            ("plan",dict(record["plan"],steps=40)),("temperature",350)):
            with self.subTest(field=field), self.assertRaisesRegex(ValueError,"identity"):
                verify(doc,seal(doc,dict(record,**{field:value})),0)

    def test_channel_grid_and_leg_integrity(self):
        doc,r = fixture()
        for field,value in (("ps",[0,0.01,0.04]),("volume",[9,8,9]),("bar",[1,True,1]),
                            ("density",[1,0,1]),("rmsd",[0,-1,1]),("potential",[1,1]),
                            ("kelvin",[303,303,303])):
            v = dict(r,traces=dict(r["traces"],**{field:value}))
            with self.subTest(field=field), self.assertRaises(ValueError):
                verify(doc,seal(doc,v),0)
        for field,value in (("phase","NVT"),("step",r["npt"][1]["step"]),("leg",1),
                            ("density",0),("kelvin",1000),("bar",False)):
            v = deepcopy(r)
            v["npt"][0][field]=value
            with self.subTest(field=field), self.assertRaises(ValueError):
                verify(doc,seal(doc,v),0)
        with self.assertRaises(ValueError):
            verify(doc,seal(doc,dict(r,meanK=298)),0)

    def test_missing_status_and_flags(self):
        doc,r = fixture()
        row = doc["rows"][0]
        r["npt"].pop()
        row["observed"]["late"]=4
        with self.assertRaisesRegex(ValueError,"Status"):
            verify(doc,seal(doc,r),0)
        row["status"]="Incomplete diagnostics"
        self.assertEqual(verify(doc,seal(doc,r),0)["late"],4)
        r["diagnostics"].update(tailSamples=4,tailMeanK=None,tailMeanBar=None,densityChangePct=None)
        with self.assertRaisesRegex(ValueError,"flags"):
            verify(doc,seal(doc,r),0)
        r["diagnostics"]["flags"]=["Late NPT unavailable · 4 of 5 required readings saved"]
        self.assertEqual(verify(doc,seal(doc,r),0)["status"],"Incomplete diagnostics")
        r["npt"][1]["step"]=r["npt"][0]["step"]
        with self.assertRaisesRegex(ValueError,"NPT"):
            verify(doc,seal(doc,r),0)

    def test_incomplete_never_looks_clear(self):
        doc,r = fixture()
        row = doc["rows"][0]
        row["status"]="Incomplete diagnostics"
        r["diagnostics"]["tailMeanK"]=None
        self.assertEqual(verify(doc,seal(doc,r),0)["status"],"Incomplete diagnostics")
        del r["diagnostics"]["tailMeanK"]
        with self.assertRaisesRegex(ValueError,"diagnostics"):
            verify(doc,seal(doc,r),0)
        row["diagnostics"]=r["diagnostics"]=None
        self.assertFalse(verify(doc,seal(doc,r),0)["flagsAvailable"])
        row["observed"]["late"]=True
        with self.assertRaisesRegex(ValueError,"count"):
            verify(doc,seal(doc,r),0)

    def test_summary_rounding_cannot_hide_required_flags(self):
        doc,r = fixture()
        self.assertEqual(verify(doc,seal(doc,r),0)["flags"],[])
        r["traces"]["kelvin"]=[302.0000001,303.0000001,304.0000001]
        r["npt"][-1]["density"]=1.020000001
        for label in ["Mean temperature outside ±5 K","Late density change above 2%"]:
            with self.assertRaisesRegex(ValueError,"flags"):
                verify(doc,seal(doc,r),0)
            r["diagnostics"]["flags"].append(label)
        doc["rows"][0]["status"]="Review flags"
        self.assertEqual(len(verify(doc,seal(doc,r),0)["flags"]),2)

    def test_legacy_and_new_summary_shapes(self):
        d,rec=fixture()
        prep=dict(archive="a",output="o",ligand="l",receptor="r",model="m",graphToPose=[0],
                  charge=0,formula="mock",excluded=[],smiles="mock",run=1,rank=1,pose="p",score=0,
                  preparation="a"*64,histidines={},field="ff14SB + GAFF2 / AM1-BCC",
                  terms="Mock",runtime="0"*64,ambertools="24.8",rdkit="2026.01.1",warnings=0,notes=[])
        archive=dict(poses=[dict(id="p",run=1,rank=1,score=0)],archiveSHA256="a",outputSHA256="o",
                     attempts=[dict(run=1,status="complete",seed=11)],model=dict(rows=[],labels=[]),
                     review=dict(ligandSHA256="l",receptorSHA256="r",modelSHA256="m",
                                 topology=dict(graphToPose=[0]),formula="mock",charge=0,excluded=[],smiles="mock"))
        d.update(schema="oxiranyl-study-evidence/2",scientificValidation="Unassessed",
                 source=dict(matched=True,preparationRecord=prep,model="docking",dockingSeed=11,link="Matched"),
                 protocol=dict(revision=2,sha256=links.PROTOCOL_SHA256),step=0,reportedComplete=1,observedRuns=1,
                 scheduled=2,issues=[],originalBuild="0.97.0",analysisVersion="0.98.0",createdUTC="mock",scope="mock")
        with patch.dict(sys.modules,{"chemflow.mac_study":SimpleNamespace(restore=lambda raw:archive),
                "chemflow.dynamics.solvent_runs":SimpleNamespace(plan_for=lambda plan:plan),
                "chemflow.dynamics.solvent_metrics":SimpleNamespace(diagnostic_flags=lambda *a:[])}):
            summary=links.evidence(d,"mock")
            self.assertEqual(summary["statuses"],["Recorded","Pending"])
            self.assertEqual(summary["runs"][1],d["rows"][1])
            legacy=deepcopy(d)
            legacy["schema"]="oxiranyl-study-evidence/1"
            del legacy["rows"][0]["observed"]["late"]
            for k in ("screenRecord","recordSHA256"):
                del legacy["rows"][0][k]
            old=links.evidence(legacy,"mock")
            self.assertEqual(old,{k:v for k,v in summary.items() if k!="runs"})
            with self.assertRaises(ValueError):
                links.evidence(dict(legacy,schema=d["schema"]),"mock")
            d["rows"][1]["screenRecord"]="unexpected"
            with self.assertRaisesRegex(ValueError,"pending"):
                links.evidence(d,"mock")
