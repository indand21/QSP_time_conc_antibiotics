# QSP_time_conc_antibiotics

Quantitative systems pharmacology models for comparing **time above MIC**, **free AUC/MIC** and **free peak concentration/MIC** across 14 antibiotics. Five pharmacodynamic models share a two-compartment intravenous pharmacokinetic model. The baseline analysis uses 12 daily amounts and four dosing intervals per agent, for 672 simulated regimens.

This repository contains the model, simulated data, numerical checks, plotting code, parameter provenance and sensitivity analyses. The results describe the specified models and assumed inputs. They do not establish clinical efficacy or recommend a dosing schedule.

## Explore the results

| Question | Start here |
| --- | --- |
| Which metric fits each agent best? | [Model scores](mechanistic_qsp_scores.csv) and [regimen-level results](dose_fractionation_results.csv) |
| What happens when the first-day exposures are matched? | [Exposure analysis](analysis/exposure_check.csv) |
| How do the response filter and dose grid affect the comparison? | [Filter analysis](regimen_benefit_robustness.csv) and [grid analysis](analysis/grid_check.csv) |
| What supports each input? | [Parameter register](parameter_audit/parameter_provenance.csv), [sources](parameter_audit/Sources.csv) and [audit methods](parameter_audit/README.md) |
| How often does a category change? | [Classification summary](classification_robustness/classification_summary.csv) and [sensitivity design](classification_robustness/README.md) |

For the searchable audit, open `parameter_audit/Audit.html` locally after downloading or cloning the repository. The numeric files are included so that the checks can run before repeating the simulations.

## Quick start

Use Python 3.12 from the repository root. Run these commands after activating a virtual environment.

```sh
python -m pip install -r requirements.txt
python -X utf8 verify_results.py
python -X utf8 -m pytest -q
```

Create an environment with `python -m venv .venv`. Activate it with `.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` in bash. The numerical verifier compares 178 stored expectations. The test suite also checks the ODEs, dose grids, trajectories, audit records, classification counts and plot generation. Test plots use a temporary directory.

The analysis environment used Python 3.12.4, NumPy 2.5.2, SciPy 1.15.3, pandas 2.3.3, Matplotlib 3.10.8, seaborn 0.13.2, Pillow 11.3.0 and pytest 9.0.3. That NumPy installation is outside SciPy 1.15.3’s declared range. For new environments the requirements file uses NumPy 2.x below 2.5, which supports `numpy.trapezoid` and satisfies the SciPy constraint. Floating-point results may differ across environments.

## Reproduce the analyses

Run the commands in a working copy. They replace the corresponding result files.

```sh
python -X utf8 run_antibiotic_qsp_workflow.py
python -X utf8 qsp_robustness_analysis.py
python -X utf8 analysis/exposure_and_grid.py
python -X utf8 visualize_antibiotic_qsp_results.py
python -X utf8 verify_results.py
python -X utf8 -m pytest -q
```

1. [The registry](antibiotic_mechanistic_refine_parameters.py) supplies the inputs to [the model equations](antibiotic_mechanistic_pd.py). The main workflow writes four CSVs and `clinical_trajectories.npz`. The latter contains 156 arrays, including two time grids. Load it with `numpy.load("clinical_trajectories.npz", allow_pickle=False)`.
2. The robustness script compares five definitions of the schedule contrast and computes the aminoglycoside factorial results. It writes three CSVs. The 60-level comparisons reuse the 12-level Hill fits.
3. The exposure and grid script generates two additional CSVs in `analysis/`. Use the optional argument `auc` or `grid` to run one analysis.
4. The plotting script writes eight PNGs under `plots/`. Generated images are excluded from version control.

### Additional checks

The [parameter audit](parameter_audit/README.md) describes how to regenerate the register for 257 inputs and 28 derived summaries. It includes a one-at-a-time screen of 145 pharmacodynamic inputs at the MIC. The evidence annotations are curated and do not require a network connection to rebuild.

The [classification analysis](classification_robustness/README.md) covers 4,480 perturbed parameter sets plus 14 baselines. Run `python -X utf8 classification_robustness/summarize.py` to regenerate the summary from saved results. For the full simulation, use the Python implementation or the optional C++17 accelerator. Its source is included. The classification analysis documentation gives the commands, sampling design and numerical checks.

## Interpreting the outputs

- The response is the reduction in log₁₀ bacterial density over the specified interval. Negative values indicate growth. The absorbing lower bound limits reductions to six logs.
- Regimen benefit is the mean 24-hour reduction under q6h dosing minus that under q24h dosing across retained daily amounts. At equal daily amounts, the two schedules can have different first-day free AUC.
- The best-fitting index and the assigned category are distinct outputs. The category combines fit and the schedule contrast. The 10 primary agents and four additional agents share model structures. The historical cohort key `validation` indicates those four additional agents. Agreement with assigned categories measures internal consistency.
- `Clin_fAUC_MIC_ss` refers to hours 48–72 of the q24h simulation. This interval may precede steady state.
- Parameter variation ranges are sensitivity scenarios. Their frequencies do not estimate probabilities in patients. For numerical evidence and limitations, consult the parameter register alongside the code comments.
