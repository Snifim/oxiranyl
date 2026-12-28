# Independent BBB assessment preparation

**Development only.** The [frozen comparison](bbb-026-protocol.md) stays unchanged. The [comparison exercise](../tests/bbb_rehearsal.py) is an optional arithmetic rehearsal with invented values. It has no cohort reader, model invocation or path to promotion. The [controls](../tests/check_bbb_rehearsal.py) are also opt-in. The required software suite runs neither file. The 0.24 predictor remains primary. No external labels belong in this checkout.

The open question is whether the candidate reduces false positives without losing useful sensitivity and coverage. Inspect four transitions on eligible negatives together.

| Primary decision | Candidate decision | Meaning |
|---|---|---|
| Positive | Negative | Corrected error |
| Positive | Deferred | Error avoided by withholding a call |
| Negative | Positive | New error on a previously correct call |
| Deferred | Positive | New error on a previously withheld case |

The change in eligible false-positive rate is the last two counts minus the first two, divided by **all eligible negatives**. Always inspect class coverage, eligible recall and called-only rates as well. A system that abstains on every input can have zero false positives. Its precision is undefined. A missing prediction row is an accounting error. A recorded feature failure is a deferral.

## Rehearsal and checks

After specific approval for this synthetic workload, the two commands from the repository root are

```sh
python -B -S -m tests.check_bbb_rehearsal -v
python -B -S -m tests.bbb_rehearsal --invented-only
```

The first checks expected arithmetic, ordering and failure cases. The second emits two fictional reports. One candidate makes both calls and deferrals. The other defers on every example. The 0.60 prevalence comparator is invented and fixed before the exercise. It has no standing as a measured development prevalence. The real baseline must be independently frozen from the authorized development set.

The mock custodian applies the eligibility crosswalk, keeps excluded and duplicate rows, and restricts each summary to one stratum. The mock analyst uses opaque IDs and separate score and similarity records for the two frozen policies. The checks bind the roster, both policies, predictions and hidden mapping. A single developer controls both sides here. Digest agreement cannot establish a real blind or prove chronology.

The statistics advisor identified leakage from ordered mock IDs, unequal support, missing draws and apparent improvement from silence as critical controls. IDs use a fixed permutation. The exercise resamples entire linked components jointly across models with replacement, including repeated members. It reports per-class component sizes and parent shortfalls. It also withholds effective sample size, paired power and confirmatory eligibility. The 385-per-class floor is a necessary planning check.

For both arms use the intersection of finite scores for AUC, Brier loss and calibration, retaining scored deferrals. Split tied AUC ranks equally. Ten bins include 1 in the last bin, with n below 30 marked sparse. The exercise uses 10,000 draws with seed 260. Interpolate percentile limits linearly, report undefined draws and suppress intervals with fewer than 9,500 defined draws. Intervals cover the arms and their paired differences. Baseline and calibration-bin summaries are descriptive. Both sensitivity denominators appear separately. No combined pass can be issued.

## Custodian worksheet before a real assessment

An authorized party must resolve the following outside this development workspace. Keep the records under institutional control.

| Record to freeze | Evidence required before disclosure |
|---|---|
| Custody | Named independent outcome custodian, written assignment, separate analyst and researcher, access log, protocol and scope |
| Rights | Primary source and extraction version, permitted use and transfer, source digests, provenance, unresolved restrictions and exclusions |
| Endpoint | One species, assay, definition, time, units and decision rule per stratum. Separate penetration from membrane permeability, efflux, total partition and unbound exposure |
| Eligibility | All screened rows, measured form and identity, stereochemical and tautomer linkage, study and scaffold crosswalk, duplicate representatives and conflicts |
| Prior use | Both models' training, tuning, calibration and inspected records. Hold all linked components on overlap. Incomplete tracking blocks independence |
| Precision | Effective-size estimator and design effect, minimum component count, component concentration limits, expected discordance, paired power and precision plan before seeing outcomes |
| Interpretation | Resolve which sensitivity denominator governs and how matched coverage and sensitivity will be evaluated. Document any amendment prospectively. Never tune thresholds on external labels |
| Commitments | Both model and rule digests, baseline constants, software and environment, opaque roster, two complete prediction ledgers and independent witnessed receipt times |
| Disclosure | One controlled join after locks, paired transitions, unsupported and deferred cases, intervals, calibration, failure log and all missed criteria |
| Decision | Independent scientific assessment, signed review of the exact revision and explicit researcher authorization. Keep all unresolved claims on hold |

Do not repurpose an inspected source as an untouched holdout. A later predictor needs its own prospective assessment. The [existing source audit](evidence-093.md) and research restrictions remain in force.

## Lab exercise in 0.99.1

For the [interactive display](evidence-0991.md) append `--display` to the approved invented-only CLI. Compare its JSON to [the packaged projection](../benchmarks/paired-0991.json). The claim inventory binds the exercise source, frozen protocol, test files and projection by digest. The standard suite checks these bindings without resampling.

The mock plan contains an opaque batch identifier, IDs, invented structure tokens and protocol identity. No digest of hidden labels goes to the analyst. A separate fictional witness retains the original crosswalk commitment and both receipts. Cross-batch replay, conflicting parent identity for the same object, altered hidden rows and inconsistent scores for one object invalidate a comparison. A developer could replace the entire witness. Only independent custody can address this limitation.

The two permitted mock assay definitions are fixed before screening. The full crosswalk enters linkage first. Ineligible bridges can hold records in either stratum. Only then are duplicate representatives and separate eligible strata reported. The lab display uses the first mock assay only. Bounds are also withheld for metrics with fewer than two contributing components. This is a reporting safeguard. It does not establish replication, power or effective sample size. The frozen protocol and sensitivity question remain unchanged.
