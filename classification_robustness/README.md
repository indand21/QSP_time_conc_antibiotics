# Classification sensitivity

This post hoc analysis asks how often each model retains its baseline category and leading exposure index under specified changes in its numerical inputs. The denominator is the number of drug–parameter sets. There are 14 baseline sets and 4,480 perturbed sets. Each set contributes 48 first-day regimens and three 12-start bounded Hill fits.

## Design

Joint10 includes two independent Sobol scrambles of 64 points per agent. Each scramble contributes its first 32 points to PK10, PD10 and Joint20. Within drug and scramble, the latter analyses use matched unit-cube coordinates. The seed is 260000 plus 100 times the scramble number (1 or 2) plus the zero-based drug index in registry order. The generator is scipy.stats.qmc.Sobol. Coordinates enter in the order CL, Vc, Q, Vp, fu, then all PD keys in their registry order.

Each coordinate maps linearly to the baseline times 0.90 to 1.10, or 0.80 to 1.20 for Joint20. The upper endpoint is capped at 1 before mapping for fu, gamma_ar, Kcw, D50, Kdna and S50. This causes asymmetric ranges for some fractions. PK10 changes disposition and binding alone. PD10 changes PD inputs alone, including gmax and Bmax. Joint designs change both groups together. The analysis holds model structures, MIC, infusion duration, initial conditions, dosing grid and classification rules fixed. It neither recalibrates potency nor imposes parameter correlations. Individual values can therefore depart from the within-class equalities and ratios of the original registry.

These design ranges provide standardized stress tests. No population or posterior distribution was estimated. The screens do not test alternative pharmacodynamic structures, patient variability or uncertainty in the MIC itself. Separate arms share sampling coordinates. Results across designs should not be treated as independent scientific replications. The MIC-passing subset selects on calibration behavior. Its high retention is conditional.

## Reproduction

From the repository root, run the following in a working copy. The commands replace the generated classification tables. They use the Python environment described in the main README. The accelerated path requires g++ with C++17 support (tested with MinGW-w64 11.2.0 on Windows). No compiled binary is distributed.

```
python -B classification_robustness/pk_indices.py
python -B classification_robustness/study.py --workers 4 --check
python -B classification_robustness/study.py --workers 4
python -B classification_robustness/recheck.py
python -B classification_robustness/summarize.py
```

Without a compiler, use the original Python workflow with the following commands. Keep the distributed Solver_checks.csv, which records the original comparison of the two computation paths. The Python path takes longer. Small numerical differences in continuous outputs are expected.

```
python -B classification_robustness/study.py --workers 4 --reference
python -B classification_robustness/summarize.py
```

The fast implementation uses the same two-compartment model, piecewise analytical concentration and absorbing bacterial floor. It propagates to each infusion boundary with a Dormand–Prince 5(4) pair, relative tolerance 2 × 10⁻⁸ and absolute tolerance 2 × 10⁻¹⁰. It retains only the endpoint. Concentration indices use linear dose scaling on the same 481-point grid with event times. The original Python multistart fits and decision function operate on the unrounded values. The baseline workflow retains its own solver tolerances.

## Evidence files

- **Draws.csv** stores baseline and perturbed inputs, signed regimen benefit (RB), retained pairs, leading index, class, MIC checks and fit statistics. The Parameters field is JSON. R2_T, R2_A and R2_C refer to time, free AUC and free peak metrics. Slope_cap lists the metrics with fitted Hill power above 19.9999. E0, Ehalf, E1, E4 and E16 are 24-hour log₁₀ reductions at the five tested fixed concentrations.
- **classification_summary.csv** gives per-agent and pooled counts. Rows named All already sum the agents. Broad_same compares the category, Label_same the full subtype and Index_same the leading metric. Both_same requires the same broad category and leading metric. The baseline classification, including its peak/AUC ordering, is the comparator. Pass_N counts sets meeting the original growth, stasis and monotonicity tests. Strict_N excludes cases with no strictly informative pairs. Strict_broad_same compares the strict-filter result to the baseline broad category. Rep1_same and Rep2_same use Rep_N per scramble. RB quantiles are descriptive.
- **Transitions.csv** gives the joint counts by agent, scenario, resulting full category, leading metric and MIC status.
- **Solver_checks.csv** compares all 14 baseline sets plus the first point of the first scramble in each joint design for every drug with the original Python solver. All 42 checks agreed on category, subtype, index, MIC pass, informative counts and strict label. The largest absolute differences were below 0.000005 log₁₀ for regimen reductions, 0.00011 for the five controls and 0.0000001 for R².
- **Decision_checks.csv** gives independent recomputation with the original workflow for all 121 broad changes and 30 other sets near decision boundaries. The selection considers index ties, RB and subtype thresholds, MIC windows and empty primary filters. The exact cutoffs are in recheck.py. All 151 decisions agreed. These checks compare implementations of the same equations and do not provide external validation.

The additional calculations are separate from the baseline classification script. They do not modify the source registry or overwrite the original simulation results.
