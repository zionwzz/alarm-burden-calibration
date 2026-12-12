# alarm-burden-calibration

Code for *Alarm burden beyond threshold replay: linked-reward calibration of recorded clinical
alarms* (Zihao Wang, Michele Ceccarelli and Min Lu; Division of Biostatistics and Bioinformatics,
University of Miami).

Retrospective alarm studies estimate the effect of changing a bedside-monitor alarm limit by
replaying the candidate threshold on stored vital-sign measurements. A threshold excursion is not
necessarily annunciated, so replay counts excursions the monitor never alarmed on. Linked-reward
calibration anchors replay to the alarms the monitor recorded: every replayed excursion is kept,
including those with no linked alarm, which contribute zero linked seconds, and the baseline linked
alarm time is standardised over the excursions the candidate limit generates under explicit
transport and overlap conditions. The estimator, its patient-cluster bootstrap, the scan of the
telemetry release that produces its inputs, the simulation study and the figure and table generators
are all here.

## What is here, and what is not

The repository holds code only: the analysis and simulation code, the synthetic tests, and the scripts
that generate the tables and figures. It does not hold the ALOTT records, any derived patient- or
admission-level dataset, the study's cohort table or split record, the fitted calibration maps, the
aggregate analysis results the tables and figures were generated from, the rendered tables and figures,
or the saved simulation replicates. The ALOTT database (version 1.0.0) is distributed by PhysioNet to
credentialed users under its Restricted Health Data Use Agreement and License; a reanalysis needs that
access together with the study-specific cohort and split records. The simulation, its tables and its
figures regenerate from the code alone.

## Layout

| Directory | Contents |
|---|---|
| `alarmreplay/` | The package: the linked-reward estimator and bootstrap (`linked_reward.py`), the conventions shared by every scanner (`scan_common.py`), the lag-truncation routines (`truncation.py`), the cohort-restriction hook (`cohort.py`), the figure style (`figstyle_lrc.py`), the simulation scenario lettering (`scenarios.py`) and the filesystem locations (`paths.py`). |
| `scan/` | The eight scans of the telemetry release behind the submitted analysis: alarm epidemiology, delay-model fitting grid, crossing-to-annunciation lead, linkage, linked features, replay at candidate limits (marginal and joint with overshoot) and the measurement-convention scan. Two scans were added in revision: the linkage-convention sensitivity scan (`scan_linkage_sensitivity.py`) and the alarm-record spacing scan (`scan_alarm_spacing.py`). Each is resumable and writes one row file per stripe. |
| `analysis/` | The downstream analyses: delay-model selection and its held-out adjudication, the tuning-set feature map, the linked-reward analysis over the limit-shift grid, transport and support diagnostics, the stochastic-order check, stability and influence checks, and the oncology strata. Added in revision: sensitivity to the linkage convention (`linkage_sensitivity.py`), sensitivity to cell boundaries and pooling rules together with deliberate departures from reward transport (`specification_sensitivity.py`), and the descriptive summaries of alarm states, recording availability and cell values (`revision_descriptives.py`). |
| `simulation/` | The simulation study: data-generating laws and estimators (`simulate_linked_reward.py`), the submitted runs with their seeds (`run_submission_simulations.py`), the generator of the simulation diagnostics tables (`make_sim_table.py`) and the eight scenarios added in revision, with their seeds (`simulate_extensions.py`). |
| `figures/` | One script per figure: Matplotlib scripts for the data and simulation figures, the TikZ source of the framework diagram (`fig1_framework.tex`), and the page geometry every figure is built to (`figpage.py`). |
| `tables/` | The generators of the data tables; `tables_revision.py` writes every table added in revision from the aggregate records. |
| `tests/`, `tools/test_*.py` | Synthetic tests: every scanner end to end on a synthetic release, the shared conventions, the cohort hook, the estimator, and numerical checks of the algebra and the linkage conventions. The revision tests check the sensitivity scan against the primary scans, each alternative linkage convention on worked examples, the alarm-record spacing scan against hand counts, and the sensitivity analyses against the module estimator. |
| `tools/` | The scan driver, the completeness and joint-cell identity checks, the remover of duplicated row blocks after an interrupted scan, the tuning-map builder, the plot-data exporter, the comparison of the prespecified and in-sample maps, the cohort-restriction tools, and the check of the revision scan against the primary scans (`check_revision_scan.py`). |

`generated/` (tables, figures and plot data written by the generators), `work/` (a working tree),
`data/` and `simulation/results/` are created on demand and are not tracked.

## Without the ALOTT release

Python 3.11 with `pip install -r requirements.txt` (NumPy, SciPy, Matplotlib). The framework diagram
alone is drawn in TikZ and needs a TeX distribution with pdfLaTeX.

```sh
make test                    # estimator, algebra and linkage checks; the scanners on a synthetic release
make simulation              # the submitted simulation runs, then the tables of simulation diagnostics
make simulation-extensions   # the eight scenarios added in revision, then the simulation performance tables
make simulation-figures      # Figures 2, S7, S8 and S9 from the simulation results; Figure S2 from the code
make framework-figure        # Figure 1, the framework diagram, from figures/fig1_framework.tex
```

`make simulation` is computationally intensive: four million pseudo-patients per scenario define the
population truths, each of the nine scenarios uses 500 replicates with 200 patient-cluster bootstrap
resamples in the first 400, and the patient-count sweeps use 400 replicates per size. Every seed is
fixed in `run_submission_simulations.py`; replicate-level estimates and intervals are saved so that
coverage can be rescored without regenerating data. `simulation/make_sim_table.py` writes the tables
of truth precision, sample diagnostics and patient counts of these nine scenarios from the saved
results.

`make simulation-extensions` runs the eight scenarios added in revision (`simulation/simulate_extensions.py`:
a nonlinear and non-monotone reward, strongly dependent duration and overshoot, alarm runs that span
several excursions with the alarm stream and the linkage rule simulated, patients as unequal as in
the application, baseline support removed by degrees, and reward transport violated by degrees and
through the persistence clock). Each uses 500 replicates, the first 400 with 200 bootstrap resamples,
and a population contrast from four million pseudo-patients (two million where the alarm stream is
simulated). Its seeds are fixed in the script and are separate from those of the nine submitted
scenarios, whose results it does not touch. `tables/tables_revision.py --simulation-only` then writes
the performance tables of all seventeen scenarios. `requirements-revision.txt` records the exact
versions the revision was run with.

The paper letters its seventeen scenarios `A` to `Q` in the order of its design table, consecutively
within each group of that table. The code keys them differently, and the seeds and saved results are
tied to those keys, so the keys do not change; `alarmreplay/scenarios.py` holds the correspondence
that the tables and figures print through:

| Paper | Key in the code | Script |
|---|---|---|
| A, B, C | `A`, `G`, `D` | `simulate_linked_reward.py` |
| D | `NL` | `simulate_extensions.py` |
| E | `DEP015`, `DEP030` | `simulate_extensions.py` |
| F, G, H, I | `B`, `C`, `I`, `J` | `simulate_linked_reward.py` |
| J | `HILL` | `simulate_extensions.py` |
| K1, K2, K3 | `LATCH_LO`, `LATCH_MID`, `LATCH_HI` | `simulate_extensions.py` |
| L | `E` | `simulate_linked_reward.py` |
| M | `SUP60` to `SUP300` | `simulate_extensions.py` |
| N | `SUPNL100` to `SUPNL300` | `simulate_extensions.py` |
| O | `F` | `simulate_linked_reward.py` |
| P | `TR090` to `TR110` | `simulate_extensions.py` |
| Q | `TH06`, `TH10` | `simulate_extensions.py` |

`make simulation-figures` also draws Figure S2, the worked linkage examples, from the linkage code
alone. The frequencies under its panel titles are results of the clinical analysis, read from
`<work>/revision/LINKAGE_SENSITIVITY.json`; where that record is absent the examples are drawn
without them.

## With authorised ALOTT access

The scripts locate their inputs through environment variables, documented in `alarmreplay/paths.py`:
`ALARM_TELEMETRY` (the release's telemetry directory), `ALARM_COHORT` (the study cohort table, one
row per admission with `aMRN`, `aCSN` and the diagnosis-derived tier), `ALARM_DIAGNOSES`,
`ALARM_COVERAGE` and `ALARM_CANCER_SITES` (used only by the cancer-group derivation and the stability
checks), and `ALARM_WORK`, the working tree the scans and analyses write to. The design directory of
the working tree holds the patient-level split assignment and the design record, which are fixed
before any model is fitted.

The scans run through the driver, which plans by default and executes in bounded, resumable rounds:

```sh
python3 tools/run_scans.py --work <work> --telemetry <telemetry> --cohort <cohort table> \
    --design-dir <design> --stripes 4 --execute
python3 tools/cohort_completeness.py --work <work> --cohort <cohort table>
python3 tools/assert_joint_consistency.py --work <work> --cohort <cohort table> --baseline-tag FIT4p0
```

The second and third commands check that every job covered its intended admissions and that the
duration-by-overshoot cell counts of the joint replay agree with the feature scan. The downstream
analyses then run in this order, with `ALARM_WORK` set:

```sh
python3 analysis/aggregate_alarm_epidemiology.py
python3 analysis/select_delay_model.py
python3 analysis/adjudicate_test.py                    # the held-out split, read once
python3 analysis/aggregate_measurement_conventions.py
make tuningmap analysis                                # the tuning-set feature map, then the linked-reward
                                                       # analysis and the transport diagnostics under it
python3 analysis/st_order_check.py
python3 analysis/cancer_groups.py && python3 analysis/oncology_strata.py
python3 analysis/stability_checks.py 1 && python3 analysis/stability_checks.py 2
make plotdata tables data-figures                      # generated/plot_data, generated/tables, generated/figures
```

The analyses added in revision need two further scans of the every-fourth fitting admission, which
the driver runs as jobs `ls` (thirteen alternative linkage conventions, the difficult linkage
configurations and the recorded alarm-state fields) and `as` (the spacing of alarm records in time;
it reads the `ls` rows and waits for them):

```sh
python3 tools/run_scans.py --work <work> --telemetry <telemetry> --cohort <cohort table> \
    --design-dir <design> --stripes 4 --only ls,as --execute
ALARM_ORIG_WORK=<work> make revision-analysis    # check against the primary scans, then the three analyses
make revision-tables revision-figures            # generated/tables and Figures 6, S10 and S11
```

`ALARM_ORIG_WORK` names the working tree of the primary analysis; it is the same tree as `ALARM_WORK`
unless the revision scans were run in a tree of their own. `tools/check_revision_scan.py` confirms
that the sensitivity scan at its default convention returns, admission by admission, what the
primary scans returned, and `analysis/linkage_sensitivity.py` and
`analysis/specification_sensitivity.py` record, as `matches_primary_record`, whether their default
rows reproduce the primary estimates and intervals. The three analyses write `LINKAGE_SENSITIVITY.json`, `SPECIFICATION_SENSITIVITY.json` and
`REVISION_DESCRIPTIVES.json` under `<work>/revision/`; these hold aggregate results only, with every
cell of fewer than 30 excursions suppressed in the cell-level summaries, and no identifier.

The linked-reward analysis takes the tuning-set feature map through `ALARM_FEATURE_MAP`; run without
it, in a working tree of its own, it selects the map in sample, which is the in-sample sensitivity
analysis (`ALARM_INSAMPLE_LINK_ANALYSIS` names that run's output for the tables).
`analysis/link_analysis.py` also accepts `ALARM_COHORT_SUBSET`, a file naming admissions by `aCSN`,
to restrict an arm to a subgroup, with `tools/make_cohort_subset.py` and
`tools/matched_size_control.py` beside it; the submitted analysis uses every admission of the analysis
subsample.

The table and figure generators read a completed working tree, or a copy of its analysis records in the
same layout, and write under `generated/`. The figures of the original submission were rendered with
Matplotlib 3.10 and those drawn in revision with Matplotlib 3.11.2 (`requirements-revision.txt`);
another version draws the same marks with small differences in glyph placement.

## Data and ethics

ALOTT: Lawrence J, Rayo M, Huerta T. ALarms, Outcomes Telemetry with Timing (ALOTT): a Bedside-EMR
Database (version 1.0.0). PhysioNet, 2025. https://doi.org/10.13026/sbq5-dy17. PhysioNet: Goldberger
et al., *Circulation* 2000; Pollard et al., *Nature Health* 2026, https://doi.org/10.1038/s44360-026-00096-z.
The study analysed the de-identified release under its data-use agreement, with no patient contact and
no attempt at re-identification, and nothing in this repository identifies a patient, an admission or
a clinician. Users of the code who hold ALOTT access remain bound by their own agreement with
PhysioNet; in particular, no derived dataset that carries the release's identifiers may be shared.

## Citation and license

Please cite the accompanying article when using this code; `CITATION.cff` carries the reference. The code is
released under the MIT License.
