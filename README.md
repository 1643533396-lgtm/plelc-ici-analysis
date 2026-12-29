# Immunotherapy after definitive local treatment for stage II–III PLELC

Analysis code for *Immune checkpoint inhibition after definitive local therapy for stage II–III pulmonary lymphoepithelioma-like carcinoma: a multicenter retrospective cohort study*.

This is a reproducibility implementation reconstructed from the analysis specifications during revision. It starts with a curated, analysis-ready cohort. It contains no study records. Clinical chart abstraction, patient linkage, eligibility adjudication and final publication artwork production are outside this repository.

## Revision workflow

Use the current DATA.md schema. Earlier treatment inputs need separate organ-specific high-grade indicators, colitis and revised status coding. Preserve the raw dose-date difference as input. The default seed defines this implementation and does not establish the random draws used in prior analyses. No clinical data are bundled.

## Quick start

Use Python 3.12 in a fresh virtual environment. From the repository directory:

~~~sh
python -m venv .venv
# Linux/macOS
source .venv/bin/activate
# Windows PowerShell alternative: .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest -v
python demo.py example
python run.py example/example.csv example/output --bootstrap 4
python treatment.py example/courses.csv example/post.csv example/tables
~~~

The example is generated from independent random draws for software testing. It cannot reproduce clinical findings. Four replicates only test execution. Choose new output folders on subsequent runs. For the study workflow use an approved private directory outside the repository and the schema in [DATA.md](DATA.md).

~~~sh
python run.py ../private/study.csv ../private/results --bootstrap 400 --seed 20260101
python treatment.py ../private/courses.csv ../private/post.csv ../private/clinical
~~~

Use the same Python package versions and input row order for comparison. The revision seed is explicitly chosen here. The original resampling seed and row order were not independently archived with the manuscript. Bootstrap percentiles and optimism estimates can differ. This is not an exact archive of the original computing environment.

## Analysis map

| Manuscript material | Implementation and output |
| --- | --- |
| Table 1, S1–S3, Fig. 1, Fig. 3 | cohort.py and summaries.py derive risk, trajectories, group summaries, paired tests, log-rank tests and Kaplan–Meier estimates. models.csv includes timing restrictions. |
| S4–S5, Fig. 4 | prediction.py produces prediction.csv for clinical + imaging (A) and A + EBV (B), paired internal validation, IPCW Brier scores, calibration and held-out centers. |
| S6, S11, Fig. 2 | models.py gives time-dependent models, landmark and calendar/center sensitivity estimates in models.csv. balance.csv contains fixed-exposure weighting diagnostics. |
| S7–S8, Fig. 5 | tests.csv contains nested likelihood-ratio tests. models.csv includes six linear contrasts. figure5_counts.csv groups by eventual receipt solely for descriptive counts. |
| S9–S10 | summary.csv includes radiotherapy fields. RT and CRT analyses appear in models.csv. |
| S12 | OS models in models.csv and reverse Kaplan–Meier estimates in followup.csv. |
| S13, S15 | treatment.py summarizes independently adjudicated drug, treatment status, recorded toxicity and subsequent therapy codes. |
| S14 | survival.csv rows labelled full D90 start on day 90. |
| S16 | CRT risk and CRT favorable estimates, pathway summaries and pathway interaction tests. |

### Interpretation

* Follow-up starts at the later t2 blood draw or imaging assessment. Patients starting ICI on that date are exposed immediately. Others switch at first dose. Each split preserves total time and event counts. Efron ties are handled by lifelines. The primary model adjusts for categorical stage and local therapy. For OS, stage is dichotomized.
* Landmark analyses retain patients observed event-free beyond the landmark. Group assignment is fixed at that date. Later starters stay in the group not yet treated. These unadjusted estimates are conditional. Fixed-receipt propensity analyses do not address delayed initiation. T and N use indicators for propensity estimation and numerical categories in extended RT models.
* A missing measurement is not a negative result. Ordinal trajectory models omit rebound. The three pairwise trajectory comparisons and the three paired DNA comparisons use separate Holm adjustments. Subgroup tests are exploratory. Inspect diagnostics.csv for sparse strata, unstable estimates and convergence warnings. An absent model is not evidence of no association.
* Read [OUTPUTS.md](OUTPUTS.md) before comparing results. The day-42 KM plot is provided for verification. This repository computes analysis estimates, not final publication figures or formatted journal tables. Some supplementary diagnostics, including weighted standardized differences and bootstrap intervals, remain implementation-dependent.

## Data governance

The original cutoff was 1 January 2026. Individual-level study records are protected by ethical and institutional restrictions. Requests for deidentified data should be directed to the corresponding author and require institutional approval. Never place source records, personal information, patient-level derived data or private analysis outputs in this repository. Small aggregate cells also require disclosure review.
