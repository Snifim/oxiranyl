"""Desktop control wiring with a fake clock, fake worker and temporary SQLite only."""
from pathlib import Path
import io
import json
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch


class SolventControls(unittest.TestCase):
    def setUp(self):
        # No scientific dependencies, calculations, saved studies or app launches.
        self.mm = Mock()
        self.mm.unit = SimpleNamespace(kelvin=1, picosecond=1, dalton=1)
        self.enterContext(patch.dict(sys.modules, {
            "numpy": SimpleNamespace(), "scipy.spatial": SimpleNamespace(cKDTree=None),
            "openmm": self.mm,
        }))
        from chemflow.dynamics import solvent_runs
        self.runs = solvent_runs
        self.clock = Mock()
        self.clock.monotonic.return_value = 10
        self.enterContext(patch.object(self.runs, "time", self.clock))
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.plan = dict(model="helix", run=1, rank=1, temperatures=[298], seed=42,
                         replicates=1, salt=150, equil=1000, steps=1000, intervals=2)

    def test_modes_validate_and_preserve_old_plans(self):
        runs = self.runs
        for value in (True, 2., 3, -1, 16, "4", None):
            self.assertRaises(ValueError, runs.plan_for, dict(self.plan, threads=value))
        for plan in (self.plan, dict(self.plan, threads=2), dict(self.plan, threads=4)):
            key = runs.start(self.root, plan)
            saved = runs.load(self.root, key)["plan"]
            self.assertEqual(saved, runs.plan_for(plan))
            self.assertEqual("threads" in saved, "threads" in plan)
            self.assertEqual(runs.solvent.cpu_threads(saved), plan.get("threads", 4))
            self.assertNotIn("pauseMinutes", saved)

    def test_runtime_properties(self):
        class Barostat:
            setFrequency = setDefaultTemperature = setRandomNumberSeed = Mock()

        self.mm.MonteCarloBarostat = Barostat
        system = Mock()
        system.getForces.return_value = [Barostat()]
        for threads in (2, 4):
            self.runs.context(system, 298, 42, False, threads)
            self.assertEqual(self.mm.Context.call_args.args[-1],
                             {"Threads": str(threads), "DeterministicForces": "true"})

    def test_resume_protocol_has_a_fresh_timer_but_no_mode_override(self):
        runs = self.runs
        def request(**options):
            command = dict(v=1, seq=1, sid="test", op="resume", confirmed=True, key="dummy",
                           pauseMinutes=15, **options)
            output = io.BytesIO()
            runs.serve(io.BytesIO(json.dumps(command).encode()+b"\n"), output, testing=True)
            return json.loads(output.getvalue())

        with (patch.object(runs.os, "umask"),
              patch.object(runs, "execute", return_value={"ok":True}) as execute):
            self.assertIn("error", request(threads=2))
            self.assertIn("error", request(plan=self.plan))
            execute.assert_not_called()
            self.assertTrue(request()["data"]["ok"])
            self.assertEqual(execute.call_args.args[-1].minutes, 15)

    def test_timer_and_estimate_exclude_preparation_and_previously_saved_steps(self):
        runs = self.runs
        for value in (-1, 1, 31, 60., "5", False):
            self.assertRaises(ValueError, runs.RunTimer, value)
        off = runs.RunTimer(0)
        timer = runs.RunTimer(5)
        self.clock.monotonic.return_value = 110
        self.assertIsNone(timer.reading(800, 2000)["etaSeconds"])
        timer.begin_steps(800)
        self.clock.monotonic.return_value = 111
        self.assertIsNone(timer.reading(810, 2000)["etaSeconds"])
        self.clock.monotonic.return_value = 130
        self.assertEqual(timer.reading(1000, 2000),
                         dict(etaSeconds=100, elapsedSeconds=120, pauseMinutes=5))
        self.assertFalse(timer.due())
        self.clock.monotonic.return_value = 310
        self.assertTrue(timer.due())
        self.assertFalse(off.due())
        self.assertFalse(runs.RunTimer(5).due())

    def test_checkpoint_precedes_pause_and_resume_keeps_mode(self):
        runs = self.runs
        key = runs.start(self.root, dict(self.plan, threads=2))
        system = Mock()
        system.getNumConstraints.return_value = 0
        ctx = Mock()
        ctx.createCheckpoint.return_value = b"dummy"
        ctx.getStepCount.return_value = 100
        def advance(_):
            self.clock.monotonic.return_value += 300
        ctx.getIntegrator.return_value.step.side_effect = advance
        with (patch.object(runs.solvent, "prepare", return_value=({}, system, None, {"particles":0})),
              patch.object(runs.analysis, "Analyzer"),
              patch.object(runs, "minimize"),
              patch.object(runs, "measure", return_value=(None, {})),
              patch.object(runs, "context", return_value=(ctx, None)) as context,
              patch.object(runs.os, "environ", {"OPENMM_CPU_THREADS": "6"})):
            for step in (100, 200):
                out = runs.execute(self.root, key, lambda _: None, runs.RunTimer(5))
                self.assertEqual(out["pausedAfterMinutes"], 5)
                self.assertEqual(context.call_args.args[-1], 2)
                self.assertEqual(runs.os.environ["OPENMM_CPU_THREADS"], "6")
                with runs.study(self.root, key) as db:
                    saved, checkpoint = runs.restore(db, key)
                self.assertEqual(saved["step"], step)
                self.assertEqual(checkpoint, b"dummy")
                self.assertNotIn("pausedAfterMinutes", saved)
            ctx.loadCheckpoint.assert_called_once_with(b"dummy")

    def test_timeout_at_run_boundary_never_starts_another_run_or_masks_completion(self):
        runs = self.runs
        system = Mock()
        system.getNumConstraints.return_value = 0
        ctx = Mock()
        ctx.getStepCount.return_value = 2500
        analyzer = Mock()
        analyzer.measure.return_value = ({}, b"sample")
        for repeats in (1, 2):
            key = runs.start(self.root, dict(self.plan, replicates=repeats))
            with runs.study(self.root, key, True) as db:
                state, _ = runs.restore(db, key)
                state["step"] = 2500
                runs.commit(db, state, b"dummy")
            timer = runs.RunTimer(5)
            with (patch.object(runs.solvent, "prepare", return_value=({}, system, None, {"particles":0})),
                  patch.object(runs.analysis, "Analyzer", return_value=analyzer),
                  patch.object(runs, "minimize"),
                  patch.object(runs, "measure", return_value=(None, {"volume":1})),
                  patch.object(runs, "context", return_value=(ctx, None)) as context,
                  patch.object(runs, "load", return_value={"complete":True})):
                def tick(update):
                    if update["phase"] == "Run complete":
                        self.clock.monotonic.return_value += 300
                out = runs.execute(self.root, key, tick, timer)
                self.assertEqual(context.call_count, 1)
                self.assertEqual(context.call_args.args[-1], 4)
                if repeats == 1:
                    self.assertEqual(out, {"complete":True})
                else:
                    self.assertEqual((out["leg"],out["step"],out["pausedAfterMinutes"]), (1,0,5))
