"""Selected shared settings outside the 257 registry inputs."""
M='antibiotic_mechanistic_pd.py'
W='run_antibiotic_qsp_workflow.py'
R='qsp_robustness_analysis.py'
T='tests/test_qsp_models.py'
A='antibiotic_mechanistic_refine_parameters.py'
settings=[
('Reference','Adult scenario','70 kg, creatinine clearance about 100 mL/min','Assumed population context. No covariate model individualizes PK.',A,6),
('Reference','Inhibitor activity','Adequate inhibition by tazobactam assumed','Piperacillin supplies the amounts and PK. No separate inhibitor trajectory.',A,'64–65'),
('Initial conditions','Initial drug amounts','0 mg central and peripheral','Drug-free start. First-day AUC depends on the dosing interval for slow disposition.',M,139),
('Initial conditions','B0','1,000,000 CFU/mL','Defines reduction relative to log₁₀ density 6.',W,'191–200'),
('Initial conditions','Beta-lactam and 50S states','0 occupied, 1 intact function','Unexposed baseline for fractional states.',M,'508, 677'),
('Initial conditions','Other initial PD states','0 for all latent states','Aminoglycoside, quinolone and vancomycin modules. Log density initialized separately.',M,'602, 755, 835'),
('Structural','Gyrase complex power','2','Phenomenological power on bound fraction with no documented fit.',M,740),
('Numerical','Absorbing lower bound','1 CFU/mL, ln B = 0','Holds subsequent states fixed. Reduction is capped at 6 log₁₀.',M,'316–339, 355–390, 423–439'),
('Numerical','Integrator','RK45, relative tolerance 10⁻⁶ and absolute tolerance 10⁻⁸','Adaptive integration split at infusion boundaries.',M,'316–381'),
('Numerical','PK index sampling','481 points plus events','Sampled concentrations, trapezoidal integration and interpolated crossings.',M,'241–284'),
('Calibration','Concentration multiples','0, 0.5, 1, 2, 4, 8, 16 × MIC','Workflow evaluates seven levels over 24 h. Five retained in the summary.',W,'360–375'),
('Calibration','Growth and stasis criteria','E(0.5×) < −0.5 and −0.5 ≤ E(1×) ≤ 1.0','E is 24 h log₁₀ reduction. Monotonicity tested at 0, 0.5, 1, 4 and 16 × MIC.',T,'127–155'),
('Calibration','Early acceleration','4 h ratio for 16× versus 4× MIC','If either reduction is ≤0.05, the workflow substitutes a ratio of 1.',W,'376–388'),
('Design','Daily amount grid','12 levels, 0.02–4 times the reference','Geometric spacing. The 60-level analysis uses the same bounds.',W,342),
('Design','Dose intervals','4, 6, 12, 24 h','Daily amount times interval divided by 24 h. First-day index comparison.',W,'191–214'),
('Design','Reference profiles','72 h with 0.1 h output spacing','Separate from the first-day Hill fits.',W,'342–344'),
('Fit','Hill fit bounds','E0 −4 to 4, amplitude 0 to 12, EC50 10⁻⁶ to max(10, 100 × largest index), power 0.2 to 20','Bounds on summary fits to simulated outcomes. No ODE parameters estimated here.',W,'54–94'),
('Fit','Hill initial values','20th, 45th, 70th, 90th positive-index percentiles crossed with slopes 0.8, 2, 5','Twelve initial pairs. Lowest sum of squared residuals retained.',W,'72–94'),
('Scoring','Precision regularizer','0.02 added to each MSE','Stabilizes reciprocal error weights.',W,'127–138'),
('Scoring','Regimen scales','1.5 for directional tanh, 0.75 for Gaussian term','Heuristic scales in log₁₀ units.',W,'140–143'),
('Scoring','Weights','0.5 each before normalization','Equal coefficients on normalized precision and schedule terms. Schedule terms need not sum to one.',W,'145–155'),
('Classification','Category cutoffs','Mean regimen benefit ±0.5 log₁₀','Decision rules also use leading R². Peak-first subtype includes peak R² ≥0.90 with benefit below −2 or a peak-index win.',W,'157–175'),
('Classification','Response filter','−2.85 and +5.75 log₁₀','Primary excludes pairs both at or beyond the same bound. Strict requires both inside.',R,'64–68, 113–114, 173–176'),
('Robustness','Fine grid and midpoint','60 levels and E = 1.5 log₁₀','Fine-grid contrasts retain 12-level fits. Midpoint lies halfway between −3 and 6.',R,'64–69, 128–130, 161–164, 214–218'),
('Robustness','Prior sweeps','6 sweeps of 6 settings each','Two rate-pair sweeps maintain a constant ratio. See the parameter register for ranges.',W,'264–299'),
('Audit only','Local screen','0.9 and 1.1 times each PD value','One at a time at fixed 1× MIC without recalibration. No probability distribution assumed.','parameter_audit/check_values.py','main'),
('Audit only','Solver check','DOP853 with relative tolerance 10⁻¹⁰ and absolute tolerance 10⁻¹²','Same equations, second check of the window decision.','parameter_audit/check_values.py','cross_check')]


