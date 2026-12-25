# Parameter provenance

Open **Audit.html** in a browser for the evidence table, source register and local sensitivity check. Everything except the external source links works offline. **parameter_provenance.csv** contains the same 257 drug-level model inputs plus 28 calculated quantities. Filter Role to Input for the primary counts. **Sources.csv** supplies the titles, URLs, locations and study contexts for all 59 source IDs.

This targeted audit concerns a simulation study. It cannot establish clinical efficacy, an individual isolate’s MIC, an administration schedule or a dosing recommendation.

## Reading the evidence

Each record represents a drug and a registry key. Repeated constants count separately. Unit 1 is dimensionless. The column Registry_line refers to antibiotic_mechanistic_refine_parameters.py. The model key macrolide includes clindamycin as a shared 50S template. Additional denotes the four agents stored under the validation key. The organism field is copied from the registry and does not establish that one parameter set applies to every species listed.

- **Direct** means a reference source explicitly supports the amount or duration in the stated context. Equivalent units count as the same value. An independent source found during the audit cannot prove which document the authors originally consulted.
- **Derived** indicates transparent arithmetic, such as a unit conversion of clearance, a complement of the bound fraction, a daily total, an explicit scaling rule or an ODE-derived PK summary. For consistency, a reference infusion stated in equivalent time units is Direct. A clearance requiring conversion from mL/min to L/h is Derived. Values repeated across drugs without a recorded transfer rule remain assumptions.
- **Calibrated** means the project identifies a potency parameter and a target. We could verify the final outcome. The supplied files lack a recoverable record of how each acceptable value was selected. The category does not imply a statistical fit.
- **Assumed** includes rounded, nominal and scenario-specific values, mechanistic quantities with qualitative support only, and values lacking a matched numerical source. Assumptions may be reasonable. They should be identified wherever inference depends on them.

Confidence concerns the evidence for the exact input or the stated arithmetic. High indicates a matched value or clear derivation, Moderate indicates approximations, conflicting reports or limited transferability, and Low indicates weak support for the particular number. High confidence in a derived result does not transfer to its underlying assumptions. Numeric benchmarks retain their source context. If matched empirical bounds were unavailable, the audit records that gap. Neither differences across agents nor the ranges explored in the model constitute empirical confidence intervals.

## Project documentation used for classification

The original project note parameter_validation.md is a historical source. The audit independently evaluates its claims. Its relevant content is summarized here so that it is unnecessary for regeneration.

- Section 1 distinguishes representative adult PK, kinetic time scales informed by literature and effective potency constants chosen against a 24-hour MIC target. Section 2 groups PK sources by drug. See Sources.csv for the independent comparisons.
- Sections 1 and 3.2 associate kinact, Kdm, kon, kbind and kbind_cw with the MIC target for their respective templates. The registry explicitly describes the amikacin Kdm and Csat values as fourfold scalings, so their arithmetic takes precedence. Tests in tests/test_qsp_models.py lines 127–155 specify the actual growth, near-stasis and monotonicity checks.
- Section 3.1 relates response time scales and effects to broad class mechanisms. Links beginning with P provide mechanistic or response context. A growth delay alone cannot identify a molecular rate. The evidence register records discrepancies in the definition and units of adaptation terms.
- Clinical breakpoint comparisons use EUCAST v16.1 only. They apply to specified organism and indication contexts. They do not verify the registry’s broad susceptibility language or establish isolate measurements.

## Other files

| File | Contents |
| --- | --- |
| Calibration_checks.csv | Vss and terminal half-life plus simulated reductions at seven constant concentrations, 14 agents |
| PD_local_screen.csv | 145 PD inputs, baseline and two separate perturbations each, with a second solver comparison |
| Shared_settings.csv | 27 selected assumptions, structural choices, numerical controls and analysis rules outside the drug registry |
| Input_hashes.csv | SHA-256 fingerprints for seven source and result files |
| evidence/ | Curated PK, dosing and MIC source data, including the reference contexts |
| pd_evidence.py and design.py | PD classifications, source metadata and descriptions of common settings |

The response E is the reduction in log₁₀ density at 24 hours. The suffixes low and high denote the input value multiplied by 0.9 or 1.1, respectively. The corresponding response may move in either direction. Outside_either indicates that at least one of the two runs fell outside the closed interval [−0.5, 1.0] at 1× MIC. Each perturbation uses the original MIC with the other parameters held fixed. This is an exploratory audit screen. The study’s original six sweeps and schedule comparisons are separate. The two paired sweeps preserve the ratio of their respective rate constants. This screen changes one parameter at a time.

## Reproduction

Use the Python, NumPy and SciPy environment described in the repository. From the repository root directory, run the following commands in order in a working copy. They regenerate the audit outputs only.

```
python -B parameter_audit/check_values.py
python -B parameter_audit/build_audit.py
python -B parameter_audit/render_report.py
```

The first script recalculates the 14 two-compartment terminal half-lives and checks the 70 stored reductions at the reported precision. It also runs the ±10% screen with RK45 and verifies every window decision with DOP853 using the same model equations. The second validates registry coverage, categories, links between IDs and sources, the two explicit amikacin scaling calculations and the six previously reported sweeps. The third builds the offline report. The evidence judgments are curated inputs, so the scripts do not automatically repeat the literature search. The scripts and report are specific to the audited version. Review the judgments again before use with a changed registry.
