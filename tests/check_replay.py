"""Offline playback regression. No OpenMM execution, downloads or new searches."""
import hashlib
import json
import math
from pathlib import Path
import sys
import unittest

from chemflow.dynamics import process
from chemflow.dynamics.records import digest


EXAMPLE = Path("examples/tutorial/Water-350K.json")
HASH = "803cb8193f9b41e2900cb9bdd22bc9bfbb4af0d3060693fb0251d78ea5f6fb2f"


def reopen(doc):
    return process(dict(mode="reopen", text=json.dumps(doc)))


class Playback(unittest.TestCase):
    def test_original_archive_and_frame_sets(self):
        raw = EXAMPLE.read_bytes()
        self.assertEqual(hashlib.sha256(raw).hexdigest(),
                         "e88cdc384091b6da5c52171628f82e272913e34f263b59574fb2eeec55e94eaf")
        original = json.loads(raw)
        actual = reopen(original)
        r = actual["record"]
        self.assertEqual(actual["recordSHA256"], HASH)
        self.assertEqual(r, original["record"])
        self.assertEqual(r["timePs"], [i/200 for i in range(101)])
        rows = actual["analysis"]["hydrogen"]
        expected = {(0,1,3):range(32), (0,2,3):range(47,101),
                    (3,4,6):range(101), (6,7,0):range(101)}
        self.assertEqual({tuple(row["atoms"]):row["activeFrames"] for row in rows},
                         {k:list(v) for k,v in expected.items()})
        self.assertEqual([dict(atoms=row["atoms"], count=len(row["activeFrames"])) for row in rows],
                         original["analysis"]["hydrogen"])
        self.assertEqual(reopen(actual)["analysisSHA256"],actual["analysisSHA256"])
        self.assertNotIn("openmm",sys.modules)
        print("Verified 101 saved frames", actual["recordSHA256"], actual["analysisSHA256"])

    def test_geometry_matches_rows_even_at_switch(self):
        doc = reopen(json.loads(EXAMPLE.read_bytes()))
        actual = {tuple(h["atoms"]):set(h["activeFrames"]) for h in doc["analysis"]["hydrogen"]}
        for k,frame in enumerate(doc["record"]["frames"]):
            for d in [0,3,6]:
                for a in [0,3,6]:
                    if d == a:
                        continue
                    for h in [d+1,d+2]:
                        # Law of cosines provides a separate check on the dot-product screen.
                        u,v,w = [math.dist(frame[i],frame[j]) for i,j in [(d,h),(h,a),(d,a)]]
                        angle = math.degrees(math.acos((u*u+v*v-w*w)/(2*u*v)))
                        self.assertEqual(k in actual.get((d,h,a),set()),
                                         .7<=u<=1.25 and .001<v<=2.5 and 2<=w<=3.5 and angle>=120)

    def test_replay_ignores_forged_analysis_and_refuses_changed_frames(self):
        source = json.loads(EXAMPLE.read_bytes())
        source["analysis"]["hydrogen"] = [{"atoms":[99,99,99],"activeFrames":[3000]}]
        fresh = reopen(source)
        self.assertEqual(len(fresh["analysis"]["hydrogen"]),4)
        source["record"]["frames"][0][0][0] += 1
        with self.assertRaisesRegex(ValueError, "digest"):
            reopen(source)

    def test_general_trajectory_and_missing_connectivity(self):
        r = dict(kind="trajectory",title="Synthetic geometry",basis="fixture",units="angstrom",
                 atoms=[["O","O","A"],["C","C","A"],["H","H","B"],["N","N","B"]],
                 bonds=[[0,1],[2,3]],groups={"All atoms":[0,1,2,3]},
                 frames=[[[x,0.,0.],[x+1,0.,0.],h,[0.,0.,0.]] for x,h in
                         [(3.5,[1.,0.,0.]),(3.501,[1.,0.,0.]),(3.,[0.,1.,0.]),(3.,[1.,0.,0.])]])
        def read():
            return reopen(dict(schema="oxiranyl-motion/1",record=r,recordSHA256=digest(r)))
        self.assertEqual(read()["analysis"]["hydrogen"],
                         [dict(atoms=[3,2,0],count=2,activeFrames=[0,3])])
        r["bonds"] = []
        self.assertFalse(read()["analysis"]["hydrogenSupported"])
        self.assertEqual(read()["analysis"]["hydrogen"],[])


if __name__ == "__main__":
    unittest.main(verbosity=2)
