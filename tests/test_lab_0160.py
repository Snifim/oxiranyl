"""Continuity checks with invented local records. No scientific executables."""
import json
from pathlib import Path
import tempfile
import unittest

from chemflow import contracts, mac_study, projects, sar
from chemflow.library.store import Library


class Continuity(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))

    def test_retry_reopens_current_head_and_rejects_repurposed_receipt(self):
        request = dict(op="create", name="Example", operationId="a"*32)
        call = lambda job: projects.dispatch(job, self.root)
        first = call(request)
        self.assertNotIn("request", first["history"][0]["change"])
        source = dict(project=first["current"]["id"], rev=1)
        export = call(dict(op="export", **source))["download"]
        call(dict(op="edit", name="Updated", **source))
        retry = call(request)
        self.assertTrue(retry["replayed"])
        self.assertEqual(retry["current"]["name"], "Updated")
        self.assertEqual(len(retry["catalog"]), 1)
        with self.assertRaisesRegex(ValueError, "differs"):
            call(dict(request, name="Other"))
        restore = dict(op="unpack", text=export, operationId="b"*32)
        copy = call(restore)
        repeated = call(restore)
        self.assertEqual(copy["current"], repeated["current"])
        self.assertEqual(len(repeated["catalog"]), 2)
        self.assertTrue(repeated["replayed"])

    def test_zero_and_underflow_are_distinct(self):
        for number in ("1e-500", "-1e800", "NaN", "Infinity", "-1.0e-999"):
            with self.subTest(number=number), self.assertRaises(ValueError):
                contracts.finite_float(number)
        self.assertEqual(contracts.finite_float("-0.0e-999"), 0.0)
        self.assertGreater(contracts.finite_float("5e-324"), 0)

    def test_legacy_view_cannot_claim_inputs(self):
        text = Path("examples/tutorial/07-repeated-study.json").read_text()
        original = json.loads(text)
        self.assertEqual(mac_study.restore(text)["schema"], original["schema"])
        with self.assertRaisesRegex(ValueError, "view-only"):
            mac_study.restore(json.dumps(dict(original, inputs={"ligand":"other"})))

    def test_no_call_series_cannot_hide_in_a_pooled_average(self):
        rows = {k: dict(n=50, called=50, mae=0.1) for k in "AB"}
        rows["C"] = dict(n=5, called=0, mae=None)
        metrics = dict(n=105, called=100, mae=.1, medianMAE=.3, spearman=.9)
        self.assertFalse(sar.passes(metrics))
        self.assertFalse(sar.passes(dict(metrics, bySeries=rows)))
        self.assertEqual(sar.series_coverage(rows)["calledSeries"], 2)
        rows["C"].update(called=4, mae=.4)
        self.assertTrue(sar.passes(dict(metrics, called=104, bySeries=rows)))
        self.assertAlmostEqual(sar.series_coverage(rows)["macroMAE"], .2)

    def test_offline_interrupts_only_waiting_transfers(self):
        lib = Library(self.root)
        with lib.db() as db:
            for state in ("Running", "Queued", "Complete"):
                db.execute("insert into jobs(id,state) values(?,?)", (state,state))
        lib.set_offline(True)
        from unittest.mock import patch
        with patch("chemflow.library.store.sources.search") as fetch:
            with self.assertRaisesRegex(ValueError,"No cached"):
                lib.discover("RCSB","invented",1)
            fetch.assert_not_called()
        with self.assertRaisesRegex(ValueError, "Offline"):
            lib.control("Queued", retry=True)
        lib.set_offline(False)
        with lib.db() as db:
            self.assertEqual(dict(db.execute("select id,state from jobs")),
                             {"Running":"Running","Queued":"Interrupted","Complete":"Complete"})
