# Solvent MD on Apple silicon

Oxiranyl 0.21.0 · build 47 · local development build

See [integration controls and the M5 timestep comparison](dynamics-0210.md#choose-an-integration-step) for 1, 2 and experimental 4 fs options.

## Reopen a batch with missing NPT readings

If an earlier version showed “Missing NPT diagnostic samples”, open **Dynamics → Solvent MD → Local studies** and click **Open** beside the completed batch. Review each run in **Summary**. Opening the batch checks the saved production frames and leaves the database unchanged.

Older workers could record only the last reading of each preparation stage on long runs. A single reading is shown at its recorded time. When fewer than five NPT readings exist, the late density change, mean temperature and mean pressure are unavailable. The report flags that gap and exports those fields as `null`. Sampling averages, contacts and playback remain available for intact trajectories. The missing history cannot be reconstructed from production frames, so equilibration remains unverified.

New batches record ten readings per fixed-volume (NVT) and fixed-pressure (NPT) stage. For the 100 ps preset, these occur every 5 ps during each 50 ps stage. A pause or progress update preserves the next scheduled time.

## Use the GPU

1. Open **Dynamics → Solvent MD → Mac compute**. Check the chip name and the comparison. The numbers refer to the synthetic example. Your protein, solvent box and recording schedule can change the result.
2. If the comparison is missing or outdated, select **Authorize this synthetic benchmark** and click **Compare CPU and GPU**. This starts a separate local test on a synthetic helix in water. You can cancel it. Only a completed comparison replaces the local result. **Export comparison…** saves a copy.
3. Click **Use Automatic** to go to **New batch**. The selection resolves to the fastest passing backend from this comparison. You can also choose **Apple GPU · OpenCL** directly. The default remains **Standard** (four CPU threads). **Quiet** requests two CPU threads.
4. Check the pose and parameters as usual. For a custom pose, first use [Send to Dynamics](custom-dynamics.md). Choose the device on the new batch after preparing the complex. Changing the device or timer clears batch authorization.
5. Choose **Pause after** if desired, authorize the batch and click **Start batch**. A new session timer begins on each start or resume.

Older CPU studies keep their original settings. **Local studies → Open → Resume batch** resumes on the saved backend. To use the GPU for the same system, create a separate batch. Existing results stay available. A changed Mac, OpenMM runtime or device can prevent resuming a checkpoint. No automatic migration or silent device switch takes place.

## Read the progress panel

- **ns/day** estimates simulated nanoseconds per day of elapsed integration time. It appears after at least five seconds of integration. The estimate includes ongoing sampling and saving. The batch estimate assumes uninterrupted work at the current average speed.
- **Worker CPU** counts 100% per fully occupied core. **Mac GPU** shows a system-wide reading including rendering and other apps. A dash means no reading is available. Meter updates follow progress.
- **Thermal** shows macOS thermal pressure. Serious or critical pressure requests a checkpoint pause. The worker checks between chunks, so preparation or an active chunk can finish first. Unknown means a reading was unavailable. This is an additional convenience and cannot guarantee low fan noise.
- **Stop and keep checkpoint** stops immediately. Work since the previous committed checkpoint can be lost. The timer and thermal pause return after saving. Use **View completed runs** to analyze completed legs or **Local studies** to reopen later.

Only the explicit-solvent workflow, including prepared docking cases, uses these choices. The 3D viewer continues to use Metal independently. The bundled OpenMM 8.6.1 runtime exposes OpenCL on the M5. Native Metal dynamics remains unavailable in this runtime. There is a conditional mixed-precision path for testing a compatible Metal platform in a future qualified runtime.

## What was measured

Both comparisons used the bundled synthetic helix and peptide with periodic TIP3P water, 150 mM nominal salt and 15,085 particles. Each comparison minimized on CPU, then gave the CPU and GPU the same positions and velocities at a 298 K target. Timing used CPU first, then GPU, a 1 fs step, 100 warm-up steps and three 200-step NVT windows. An energy read synchronized each window. Speeds below are medians.

| M5 test | CPU, 4 threads | OpenCL, single precision | Ratio |
|---|---:|---:|---:|
| [Initial integration](../benchmarks/mac-020/initial.json) | 13.19 ns/day | 102.42 ns/day | 7.77× |
| [Packaged integration](../benchmarks/mac-020/packaged.json) | 12.85 ns/day | 103.13 ns/day | 8.02× |
| [Packaged 1 ps workflow](../benchmarks/mac-020/workflow.json) | 18.09 s | 5.65 s | 3.20× |

The workflow times include worker startup, preparation, minimization, 250 NVT steps, 250 NPT steps, 500 sampling steps, storage and analysis. Both produced 11 samples. The additional reopen check is outside the timings. These are single short workflow runs. They do not estimate fan noise, battery use, or a speedup for a particular research system.

The comparison screens the absolute potential-energy difference per particle (≤0.01 kJ/mol) and the relative Euclidean force error (≤1%) at shared coordinates. It also requires finite output and a fresh-context checkpoint restart after switching to NPT. Coordinates must agree within 0.00001 nm on restart and the step count must match. The packaged GPU errors were 1.23 × 10⁻⁶ kJ/mol per particle and 0.00136% in forces. These are engineering thresholds. A CPU reference alone cannot validate the physics.

The two comparisons had identical input and initial position hashes but different minimized coordinates. Each pair shared a minimum internally. Seeds do not guarantee identical trajectories, and the controls were far too short for equilibration. Scientific validation, independent review and release approval remain pending.

## Reproduction

With explicit approval for a synthetic benchmark, run the following from the repository root using a new, unused output directory.

```sh
python -B -S tests/check_mac_compute.py /Applications/Oxiranyl.app build/mac-compute-check --authorize-synthetic
```

The script invokes the packaged worker with isolated storage. It compares each available backend, checks the report and then runs the CPU and OpenCL workflow checks. For the separate opt-in Mac interface check, use a fresh working directory containing only the benchmark file in `smoke-studies/mac-compute-020.json` and run the packaged executable with `--check-solvent --check-apple-gpu`. This starts two short synthetic GPU legs and captures only the test app. The app's normal comparison lives in Application Support → Oxiranyl → SolventMD. A report checksum detects accidental changes. Only use trusted local files.
