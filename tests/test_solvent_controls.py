"""Desktop control wiring with a fake clock, fake worker and temporary SQLite only."""
from pathlib import Path
import io
import json
from statistics import mean
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch


METRICS = dict(volume=1.0, kelvin=298.0, bar=1.0, density=1.0, potential=-3.0)


class SolventControls(unittest.TestCase):
    def setUp(self):
        # No scientific dependencies, calculations, saved studies or app launches.
        self.mm = Mock()
        self.mm.unit = SimpleNamespace(kelvin=1, picosecond=1, dalton=1, kilojoule_per_mole=1)
        self.enterContext(patch.dict(sys.modules, {
            "numpy": SimpleNamespace(), "scipy.spatial": SimpleNamespace(cKDTree=None),
            "openmm": self.mm,
        }))
        from chemflow.dynamics import solvent_runs
        self.runs = solvent_runs
        self.thermal = self.enterContext(patch.object(self.runs.device, "thermal", return_value="Nominal"))
        self.enterContext(patch.object(self.runs.device, "gpu_load", return_value=None))
        self.clock = Mock()
        self.clock.monotonic.return_value = 10
        self.enterContext(patch.object(self.runs, "time", self.clock))
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.plan = dict(model="helix", run=1, rank=1, temperatures=[298], seed=42,
                         replicates=1, salt=150, equil=1000, steps=1000, intervals=2)

    def test_shared_view_budget_and_boundary(self):
        from chemflow.dynamics.solvent_metrics import boundary_matches
        traces = {"kelvin": [300.], "bar": [1.], "density": [1.01]}
        final = {k:v[0] for k,v in traces.items()}
        self.assertTrue(boundary_matches(traces,final))
        for name in final:
            self.assertFalse(boundary_matches(traces,dict(final, **{name:0})))
        runs = self.runs
        limits = []
        def pair(db, state, left, right, focus, limit):
            limits.append(limit)
            return [dict(frames=[str(focus)*12]*limit) for _ in range(2)]
        with patch.object(runs, "view_pair", side_effect=pair):
            full = dict(details="x"*160, samples=201)
            shown = runs.with_views(full, None, None, 0, 1, 47, budget=1100)
            self.assertLessEqual(len(runs.encode(shown).encode()), 1100)
            self.assertEqual(shown["samples"],201)
            self.assertLess(limits[-1],limits[0])
            self.assertNotIn("views",full)
            with self.assertRaisesRegex(ValueError, "Display limit"):
                runs.with_views(full, None, None, 0, 1, 47, budget=120)

    def test_catalog_links_exact_source_without_starting_or_restoring_a_system(self):
        runs = self.runs
        src = dict(run=2, rank=1, pose="2.1", archive="a"*64, formula="CH4O")
        package = dict(source=src, private_payload="mock parameter data")
        digest = runs.digest(package)
        plan = dict(self.plan, model="docking", run=2, formula="CH4O", preparation=digest)
        with patch.object(runs, "verified_package") as verify:
            key = runs.start(self.root, plan, package, digest)
            verify.reset_mock()
            before = (self.root / (key+".sqlite")).read_bytes()
            entry, = runs.catalog(self.root)
            self.assertEqual(entry["source"], {"archive":"a"*64, "pose":"2.1"})
            self.assertNotIn("mock parameter data", json.dumps(entry))
            self.assertEqual((self.root / (key+".sqlite")).read_bytes(), before)
            verify.assert_not_called()
            with runs.study(self.root, key, True) as db:
                package["source"]["rank"] = 2
                db.execute("UPDATE preparation SET data=?", (runs.encode(package),))
                db.commit()
                with self.assertRaisesRegex(ValueError, "Invalid docking link"):
                    runs.catalog_source(db, dict(plan, preparation=runs.digest(package)))
            other = runs.start(self.root, self.plan)
            rows = {r["key"]:r for r in runs.catalog(self.root)}
            self.assertEqual(rows[key], dict(key=key, damaged=True))
            self.assertNotIn("source", rows[other])
            verify.assert_not_called()

    def test_atom_inspector_upgrade_preserves_timestep_and_checkpoint(self):
        runs = self.runs
        for version in ("0.21.0", "0.22.0", "0.23.0", "0.24.0", "0.25.0", "0.26.0", "0.27.0", "0.28.0", "0.90.0", "0.91.0", "0.92.0", "0.93.0", "0.94.0", "0.95.0", "0.96.0", "0.97.0", "0.98.0", "0.99.0", "0.99.1", "0.99.2", "0.100.0", "0.101.0", "0.102.0"):
            for step in (1, 2, 4):
                plan = dict(self.plan, timestepFs=step)
                if step == 4:
                    plan["hmr"] = True
                with patch.object(runs, "BUILD", version):
                    key = runs.start(self.root, plan)
                with runs.study(self.root, key, True) as db:
                    state, _ = runs.restore(db, key)
                    self.assertEqual(state["build"], version)
                    self.assertEqual(state["plan"], runs.plan_for(plan))
                    runs.commit(db, state, b"synthetic checkpoint")
                    self.assertEqual(runs.restore(db, key), (state, b"synthetic checkpoint"))
                    runs.commit(db, dict(state, build="unknown"))
                    with self.assertRaisesRegex(ValueError, "Incompatible checkpoint"):
                        runs.restore(db, key)

    def test_timestep_contract_including_docking_metadata(self):
        plan_for = self.runs.plan_for
        for value in (False, True, 1., 0, 3, -2, 5, "4", None, 4):
            self.assertRaises(ValueError, plan_for, dict(self.plan, timestepFs=value))
        for extra in (dict(timestepFs=4, hmr=1), dict(timestepFs=2, hmr=True),
                      dict(timestepFs=4, hmr=True, hydrogenMassDa=2),
                      dict(timestepFs=2, barostatSteps=25)):
            self.assertRaises(ValueError, plan_for, dict(self.plan, **extra))
        for source in (self.plan, dict(self.plan, model="docking", preparation="a"*64, formula="C2H6O")):
            for step in (1, 2, 4):
                plan = plan_for(dict(source, timestepFs=step, **({"hmr":True} if step==4 else {})))
                self.assertEqual(plan_for(plan), plan)
                self.assertEqual(plan.get("hydrogenMassDa"), 3 if step==4 else None)
                self.assertEqual(plan.get("barostatSteps", 25)*step, 25 if step==1 else 24)
                self.assertEqual(plan.get("preparation"),source.get("preparation"))

    def test_episode_endpoints_include_isolated_samples_and_recording_edges(self):
        from chemflow.dynamics.solvent_inspector import episodes
        spans = episodes([1, 1, 0, 1, 0, 1], [0, .5, 1, 1.5, 2, 2.5])
        self.assertEqual([(e["first"], e["last"], e["spanPs"]) for e in spans],
                         [(0,1,.5), (3,3,0), (5,5,0)])
        self.assertTrue(spans[0]["leftCensored"] and spans[-1]["rightCensored"])
        self.assertEqual(episodes([0,0], [0,1]), [])

    def test_thermal_stop_precedes_work_and_retains_plan(self):
        self.thermal.return_value = "Serious"
        key = self.runs.start(self.root, self.plan)
        with patch.object(self.runs.solvent, "prepare") as prepare:
            paused = self.runs.execute(self.root, key, lambda _: None)
        prepare.assert_not_called()
        self.assertEqual(paused["pauseReason"], "thermal")
        self.assertEqual(paused["step"], 0)
        self.assertTrue(self.runs.device.hot("Critical"))
        self.assertFalse(self.runs.device.hot("Fair"))

    def test_long_stage_logs_survive_progress_polls_and_restart(self):
        runs = self.runs
        key = runs.start(self.root, dict(self.plan, equil=50000, steps=100000, intervals=200))
        system, ctx, bar, analyzer = Mock(), Mock(), Mock(), Mock()
        system.getNumConstraints.return_value = 0
        ctx.createCheckpoint.return_value = b"checkpoint"
        ctx.getStepCount.return_value = 53000
        ctx.getState.return_value.getKineticEnergy.return_value.value_in_unit.return_value = 1.
        ctx.getState.return_value.getPotentialEnergy.return_value.value_in_unit.return_value = 1.
        analyzer.measure.return_value = ({}, b"sample")
        timer = runs.RunTimer(0)
        # Resume between the NPT boundary and its first diagnostic.
        timer.reason = lambda: "timer" if ctx.getIntegrator.return_value.step.call_count == 53 else None
        with (patch.object(runs.solvent, "prepare", return_value=({}, system, None, {"particles":0,"soluteSHA":"f"*64})),
              patch.object(runs.analysis, "Analyzer", return_value=analyzer),
              patch.object(runs, "minimize"),
              patch.object(runs, "measure", return_value=(None, METRICS)) as measured,
              patch.object(runs, "context", return_value=(ctx, bar)),
              patch.object(runs, "load", return_value={})):
            paused = runs.execute(self.root, key, lambda _: None, timer)
            self.assertEqual(paused["step"], 53000)
            runs.execute(self.root, key, lambda _: None)
        ctx.loadCheckpoint.assert_called_once_with(b"checkpoint")
        bar.setFrequency.assert_called_once_with(25)
        self.assertEqual(measured.call_count, 220)
        self.assertLess(ctx.createCheckpoint.call_count, 50)
        self.assertGreaterEqual(ctx.createCheckpoint.call_count, 39)
        with runs.study(self.root, key) as db:
            state, _ = runs.restore(db, key)
            frames = db.execute("SELECT sample FROM frames ORDER BY sample").fetchall()
        self.assertEqual([(r["phase"],r["step"]) for r in state["log"]],
                         [("NVT" if i <= 10 else "NPT", 5000*i) for i in range(1,21)])
        self.assertEqual(frames, [(i,) for i in range(201)])
        source = runs.frame_source(state)
        with runs.study(self.root,key) as db:
            rows = runs.production_frames(db,state["plan"],0,source)
            self.assertEqual(len(rows),201)
            for target in (dict(state,key="foreign"),dict(state,plan=dict(state["plan"],seed=99)),
                           dict(state,info=dict(state["info"],soluteSHA="e"*64))):
                with self.assertRaisesRegex(ValueError,"different batch"):
                    runs.production_frames(db,state["plan"],0,runs.frame_source(target))
        for change in (dict(ps=0),dict(ps=True),dict(leg=False),dict(sample=True),dict(frameSource=None)):
            with self.assertRaises(ValueError):
                runs.check_frame(dict(rows[1],**change),state["plan"],0,1,source)
        legacy=dict(rows[1])
        del legacy["frameSource"]
        runs.check_frame(legacy,state["plan"],0,1,None)
        with self.assertRaises(ValueError):
            runs.check_frame(legacy,state["plan"],0,1,source)

    def test_diagnostic_targets_stay_anchored_for_custom_and_preset_lengths(self):
        for length in (25, 1000, 10001, 50000, 100000, 1000000):
            for start in (0, length):
                step = start
                for i in range(1,11):
                    target = self.runs.next_diagnostic(step, start, length)
                    self.assertTrue(step < target <= start + length)
                    self.assertAlmostEqual(target-start, length*i/10, delta=0.99)
                    self.assertEqual(self.runs.next_diagnostic(target-1, start, length), target)
                    step = target
                self.assertEqual(step, start+length)

    def test_incomplete_npt_log_preserves_production_and_flags_missing_values(self):
        from chemflow.dynamics import solvent_metrics
        run = dict(temperature=298, means={"kelvin":305}, traces={"kelvin":[302,304,306,308]})
        reading = dict(kelvin=298, bar=1, density=1)
        with patch.object(solvent_metrics, "np", SimpleNamespace(mean=mean)):
            for n in range(6):
                out = solvent_metrics.review(run, [reading]*n, dict(equil=50000))
                self.assertEqual((out["offsetK"], out["halfChangeK"]), (7,4))
                self.assertIn("Mean temperature outside ±5 K", out["flags"])
                self.assertEqual(any("NPT" in flag for flag in out["flags"]), n < 5)
                self.assertEqual(out["tailSamples"], n)
                self.assertEqual((out["tailMeanK"], out["tailMeanBar"], out["densityChangePct"]),
                                 (None,None,None) if n < 5 else (298,1,0))
            with self.assertRaisesRegex(ValueError, "Invalid NPT density"):
                solvent_metrics.review(run, [dict(reading, density=0)], dict(equil=50000))

    def test_progress_and_playback_defaults(self):
        runs=self.runs
        key=runs.start(self.root,self.plan)
        with runs.study(self.root,key,True) as db:
            state,_=runs.restore(db,key)
            for leg,step in [(True,0),(0,False),(-1,0),(2,0),(1,1),(0,3000)]:
                runs.commit(db,dict(state,leg=leg,step=step))
                with self.assertRaisesRegex(ValueError,"progress"):
                    runs.restore(db,key)
        with patch.object(runs.analysis,"views",return_value=[]):
            state.update(info=dict(solute=1),plan=dict(state["plan"],temperatures=[298,350],replicates=2))
            for leg,left,right in [(1,0,0),(2,1,0),(4,0,2),(4,2,0),(4,1,3),(4,3,1)]:
                views=runs.view_pair(None,dict(state,leg=leg),left,None,None)
                self.assertEqual([v["leg"] for v in views],[left,right])

    def test_planned_temperatures_and_reviewed_seeds(self):
        a=self.runs.analysis
        plan=dict(temperatures=[350,298],replicates=2,seed=42)
        rows=[dict(temperature=t,seed=s,means=dict(mock=t),diagnostics=dict(flags=[],tailSamples=5))
              for t in plan["temperatures"] for s in (42,43)]
        with patch.object(a,"stats",side_effect=lambda v:dict(mean=mean(v),sd=None)):
            self.assertEqual(a.scheduled_summary(rows[:1],plan)[1]["pendingSeeds"],[42,43])
            partial=a.scheduled_summary(rows[:3],plan)[1]
            self.assertEqual(partial["pairedSeeds"],[42])
            self.assertEqual(partial["delta"],{})
            self.assertEqual(a.scheduled_summary(rows,plan)[1]["delta"]["mock"]["mean"],-52)
            rows[0]["diagnostics"]["flags"]=["Mock flag"]
            left,right=a.scheduled_summary(rows,plan)
            self.assertEqual(left["reviewSeeds"],[42])
            self.assertEqual(right["delta"],{})
            with self.assertRaises(ValueError):
                a.scheduled_summary(rows[::-1],plan)

    def test_npt_readings_are_distinct_and_scoped(self):
        from chemflow.dynamics.solvent_metrics import late_npt
        rows=[dict(leg=0,step=i,phase="NPT") for i in range(55,101,5)]
        plan=dict(equil=50)
        self.assertEqual(late_npt(rows,0,plan), rows[-5:])
        self.assertEqual(late_npt(rows,1,plan), [])
        self.assertEqual(late_npt(rows[:5],0,plan), [])
        self.assertEqual(len(late_npt(rows[:7]+rows[8:],0,plan)),4)
        self.assertEqual(len(late_npt(rows[:-1]+[dict(rows[-1],step=99)],0,plan)),4)
        with self.assertRaisesRegex(ValueError,"diagnostic leg"):
            late_npt([dict(rows[0],leg=False)],0,plan)
        for eq in (25,10001,50000):
            scheduled=[dict(leg=0,step=eq+(i*eq+9)//10,phase="NPT") for i in range(1,11)]
            self.assertEqual(late_npt(scheduled,0,dict(equil=eq)),scheduled[5:])
        for step in (True,100,99,101):
            with self.assertRaisesRegex(ValueError,"diagnostic steps"):
                late_npt(rows+[dict(leg=0,step=step,phase="NPT")],0,plan)

    def test_choice_needs_matching_local_evidence_and_freezes_actual_device(self):
        d = self.runs.device
        host = dict(chip="Apple test",platforms=["CPU","OpenCL"])
        cpu = dict(platform="CPU",device="CPU",energyError=0.,forceError=0.,finite=True,
                   restart=True, rates=[9.,11.,10.], nsDay=10.,passed=True)
        gpu = dict(cpu,platform="OpenCL",device="Apple test",rates=[24.,25.,26.],nsDay=25.)
        report = dict(host=host,rows=[cpu,gpu],recommended="OpenCL")
        checksum = d.digest(report)
        plan = dict(self.plan,threads=4)
        with patch.object(d,"hardware",return_value=host):
            self.assertRaises(ValueError,d.resolve,self.root,plan,"OpenCL",checksum)
            (self.root/d.CACHE).write_text(json.dumps(dict(report,checksum=checksum)))
            self.assertRaises(ValueError,d.resolve,self.root,plan,"Auto","outdated")
            self.assertRaises(ValueError,d.resolve,self.root,plan,"Metal",checksum)
            self.assertRaises(ValueError,d.resolve,self.root,dict(plan,backend="OpenCL"),"CPU",None)
            chosen=d.resolve(self.root,plan,"Auto",checksum)
            saved=self.runs.plan_for(chosen)
            self.assertEqual((saved["choice"],saved["backend"],saved["device"]),("Auto","OpenCL","Apple test"))
            self.assertEqual(self.runs.plan_for(saved),saved)
            host["chip"]="Apple different"
            self.assertTrue(d.comparison(self.root)["stale"])
            self.assertRaises(ValueError,d.resolve,self.root,plan,"OpenCL",checksum)
        for error in (dict(restart=False),dict(energyError=.02),dict(forceError=.02),
                      dict(finite=False),dict(nsDay=999.),dict(rates=[25.,25.,float("nan")])):
            self.assertEqual(d.preferred([cpu,dict(gpu,**error)]),"CPU")

    def test_gpu_properties_and_device_mismatch(self):
        d=self.runs.device
        self.assertEqual(d.properties("OpenCL",4),{"Precision":"single","UseCpuPme":"false"})
        self.assertEqual(d.properties("Metal",4)["Precision"],"mixed")
        self.assertRaises(ValueError,d.properties,"Unknown",4)
        ctx=Mock()
        ctx.getPlatform.return_value.getName.return_value="CPU"
        self.assertRaises(ValueError,d.check_device,ctx,"OpenCL")
        ctx.getPlatform.return_value.getName.return_value="OpenCL"
        ctx.getPlatform.return_value.getPropertyValue.side_effect=["single","Apple different"]
        self.assertRaises(ValueError,d.check_device,ctx,"OpenCL","Apple test")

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
        with (patch.object(runs.solvent, "prepare", return_value=({}, system, None, {"particles":0,"soluteSHA":"f"*64})),
              patch.object(runs.analysis, "Analyzer"),
              patch.object(runs, "minimize"),
              patch.object(runs, "measure", return_value=(None, METRICS)),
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
                state["log"] = [dict(leg=0, phase="NVT" if i <= 10 else "NPT", step=i*100, **METRICS)
                                for i in range(1,21)]
                state["info"] = {"particles":0,"soluteSHA":"f"*64}
                if repeats==1:
                    state["build"]="0.96.0"
                with self.assertRaisesRegex(ValueError,"frame count"):
                    runs.check_resume(db,state)
                for i in range(2):
                    f=dict(sample=i,leg=0,ps=i*.5)
                    if source:=runs.frame_source(state):
                        f["frameSource"]=source
                    text=runs.encode(f)
                    checksum=runs.hashlib.sha256(b"sample"+text.encode()).hexdigest()
                    db.execute("INSERT INTO frames VALUES(?,?,?,?,?)",(0,i,text,b"sample",checksum))
                runs.check_resume(db,state)
                if repeats==2:
                    with self.assertRaisesRegex(ValueError,"different batch"):
                        runs.check_resume(db,dict(state,key="swapped"))
                runs.commit(db, state, b"dummy")
            timer = runs.RunTimer(5)
            with (patch.object(runs.solvent, "prepare", return_value=({}, system, None, {"particles":0,"soluteSHA":"f"*64})),
                  patch.object(runs.analysis, "Analyzer", return_value=analyzer),
                  patch.object(runs, "minimize"),
                  patch.object(runs, "measure", return_value=(None, METRICS)),
                  patch.object(runs, "context", return_value=(ctx, None)) as context,
                  patch.object(runs, "load", return_value={"complete":True})):
                def tick(update):
                    if update["phase"] == "Run complete":
                        self.clock.monotonic.return_value += 300
                out = runs.execute(self.root, key, tick, timer)
                self.assertEqual(context.call_count, 1)
                with runs.study(self.root,key) as db:
                    finished,_=runs.restore(db,key)
                    runs.check_resume(db,finished)
                    self.assertEqual(finished["build"],state["build"])
                self.assertEqual(context.call_args.args[-1], 4)
                if repeats == 1:
                    self.assertEqual(out, {"complete":True})
                else:
                    self.assertEqual((out["leg"],out["step"],out["pausedAfterMinutes"]), (1,0,5))
