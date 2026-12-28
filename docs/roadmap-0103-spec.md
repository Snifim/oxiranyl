# 0.103.0 · Experimental brain exposure and learned molecular representations

Base eb09bc9e3ec3e4455dd685219bc52c5bb7992fe1. Parent integrates build 71. The researcher requested public ChEMBL expansion, ZINC-22 learning, Mac checks, a development install with backup and GitHub publication. Approved public structure and assay curation plus a bounded offline development experiment using existing tools. No submissions of structures, new environments, private inputs, docking, MD, reserved cohorts or installed models. Preserve the primary 0.24 predictor and all research holds.

- P0. Reconcile direct, versioned ChEMBL measurements with the existing source audit. Select a reproducible bounded slice with a clear sampling rule. Retain source identifiers, structure and parent, assay definitions, qualifiers, units, conditions, duplicate and conflict evidence. Separate total brain/plasma at a time point, unbound partition, logBB, proxy and unresolved records. Fail closed on missing provenance, ambiguous identity or incompatible endpoints. No automatic conversion to binary labels or expansion of an existing test set.
- P0. Select a documented public ZINC-22 SMILES sample. Record source hashes and sampling bias. Keep ML inputs separate from measured endpoints. Predeclare a bounded self-supervised representation method with matched untrained and simpler comparators, grouped assessment, calibration checks, uncertainty, seed controls, applicability and exclusions. No live endpoint evaluation or export of weights. Stop any unsupported comparison.
- P1. Let a researcher inspect the experimental evidence, exclusions and learned representation results via Validation → Data & evidence, linked from BBB. Expose denominators, uncertainties and reproducible exports for offline review. Additive aggregate records only. No changes to existing studies or models.
- P1. Test invalid schemas, joins, mixed endpoints, leakage, synthetic controls, repeatability, responsive layouts, versioned reporting and package inventory. Run the root gate twice on the frozen source, native Mac and Metal checks. Keep 0.102.0 signed backup, install atomically only after verification and preserve the open session. Do not promote a model or grant release.

A later experimental study must adjudicate external evidence independently. A new representation is useful only if it improves a declared endpoint without unacceptable losses on compatible data.

## Pre-implementation advisory decisions

Native read-only advisers reported against the base and scope hash 16c1eb236190499889dbba9132a3260dbafccc369501be21aac7ab5b24fd38f0. No adviser is a release authority.

- evidence103 recommended two primary sources. Use DOI 10.1021/jm901036q and 10.1021/acsmedchemlett.4c00481 as distinct method examples, preserve missing cells, compare total and unbound only within matched rat protocols, never use CSF as brain. Broaden the inventory to complete exact BPR and K(p,uu,brain) query pages with method joins, keeping automatic leads outside the reviewed subset. ChEMBL 37 is a new source snapshot. The older catalog was a separate wording search. Do not sum them or imply full source overlap.
- chem103 identified implicit RDKit name parsing, lost atom maps, unsafe string folding and study links. Verify single SMILES with isomeric round trip, group neutralized parent, tautomer, scaffold and skeleton keys across excluded links. Require explicit stereo for modeling. Use reported molecule and parent identifiers separately. Do not deduplicate different measurements by parent alone.
- ml103 proposed masked fingerprints and controls to separate training, compression and initialization. Adopt the fixed matched probes, fit-only calibration, overlap exclusions, seed and group uncertainty checks in the separate protocol. The sample service returned 7,626 records for 10,000 requested. Retain this entire response without topping up, and report the sampling risk.

Open questions include assay bias, ambiguous materials, overlap with unavailable cohorts and external validity. Preserve scope, existing holds and approval boundaries. Only the project lead implements changes.

## Advisory follow-up and corrections

Assignments were advisory on the base above plus the in-progress public source, 28 December 2026. The lead requested source findings and reproducible falsification checks. No access to private data, model fitting, mutation or release authority was delegated. The frozen plan SHA-256 is 4e73242fdf2d789b87ea31caa5b6f93ecc2f35930953757bb4ffe4543a6f089e.

- Chemistry and evidence follow-ups prompted record-level compound crosswalks, stricter stereo, measurement qualifiers and material checks. The infusion study supports rat design, with the values sourced from ChEMBL. Do not confuse the CSF subset with our paired measurements. An early run stopped at missing unbound comments. Only the second source permits those null comments, guarded by the matching table digest.
- ml103b and qa103 required strict improvement for every seed, class-specific deferrals, all fold roles and similarity floor checks, nonfinite parameter refusal, explicit numeric grammar including underflow, byte pins and staged output publication. Regression controls include a tied seed, altered input, failed last write, corrupted bias and split contamination. Fixed development groups remain unchanged. ml103c checked aggregate interpretation including the four deferrals and three new false positives.
- qa103c checked Mac version and inventory coupling. Older 0.102.0 restart records remain recognized. The offline suite retains the existing test identities.
- ux103 and ux103b called for direct navigation before prediction, compact layouts, separate measurement and chemistry denominators, explicit calibration failure and class coverage. An early UI assertion expected no warning when switching back from calibration. The selected 0.92 reference also made zero negative calls. Warnings now name the responsible method. Exercise both directions with all references and expanded details.
- qa103d challenged repeat handling in the additional post hoc review queue. Group all rows before judging admissibility. Keep unknown context, repeat records and missing measurements distinct. Require exact source compound and study identity. A co-report still needs human method review. This inventory does not change the frozen analyses.

## Executed development evidence

The lead ran the offline curation, encoder comparison, post hoc review and opt-in controls on Apple Silicon using the existing isolated Python 3.12 runtime, RDKit 2026.09.3, NumPy 2.5.5, SciPy 1.18.1 and scikit-learn 1.10.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, VECLIB_MAXIMUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1. Use the existing project scientific import roots and isolated scratch directories. The frozen liblinear probe raised a future deprecation warning. Keep that method for this comparison. A later solver needs fresh parity testing. No deployment or scientific promotion follows these checks.

The bundled isolated interpreter used runpy on the following scripts with the repository, existing scientific libraries and bundled properties directory on its import path. The public source files, original trial logs including failures, raw ledger, sample and review queues stay in ignored build/lab0103. The directory numbers identify the two final repeat runs. Only the aggregate versions are in Git.

~~~text
tests/check_exposure_0103.py
benchmarks/exposure_103.py build/lab0103/raw build/v092/audit3.json build/lab0103/curated5
benchmarks/exposure_103.py build/lab0103/raw build/v092/audit3.json build/lab0103/curated6
benchmarks/representation_103.py build/lab0103/curated5 build/v092/audit3.json build/lab0103/encoded2.json
benchmarks/representation_103.py build/lab0103/curated6 build/v092/audit3.json build/lab0103/encoded3.json
~~~

Separate software and inventory commands executed from the repository root

~~~text
python -B -S benchmarks/exposure_review.py build/lab0103/curated5/assays-local.json build/lab0103/review5
python -B -S benchmarks/exposure_review.py build/lab0103/curated6/assays-local.json build/lab0103/review6
diff -qr build/lab0103/curated{5,6}
diff -qr build/lab0103/review{5,6}
cmp build/lab0103/encoded{2,3}.json
python -B -S tests/exposure_packet.py
python -B -S -m unittest discover -s tests -p test_development_packet.py
python tests/verify_phase1.py
node tests/check_library_exports.cjs
MACOSX_DEPLOYMENT_TARGET=14.0 cargo test --offline --locked --release --manifest-path native/Cargo.toml --target-dir build/macos-target --target aarch64-apple-darwin --jobs 2
~~~

Repeat outputs were byte-identical. The 11 opt-in checks passed including finite differences, known correlated inputs, shuffling, paired eligibility and corrupted inputs. The working-tree suite passed 229 with 17 optional skips. Native tests passed 215 with three separate device or inspector tests ignored. Static page checks include 340, 540, 664, 665 and 920 points at 1× and 2×, both palettes. See [reported counts, limits and interpretation](evidence-0103.md). Small development counts and unknown assay independence dominate uncertainty.

## Frozen candidate verification plan

Verify twice in an isolated checkout with the exact revision and base. Confirm the unapproved review state. Inspect static pages on Metal without invoking scientific prediction. Check the signed package, local inventory, synthetic storage suite and prior byte-identical backup before exchange. Keep the open session. On failure swap the previous app back and retain evidence. The Mac installation is a development copy. Independent controller, researcher approval and external scientific validation remain outstanding.
