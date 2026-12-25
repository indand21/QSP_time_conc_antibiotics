"""Check numerical reference values and the shapes of the sensitivity sweeps.

Run python verify_results.py [project-directory] or import run_checks().
The comparison uses CSV results and recomputes the vancomycin AUC ratio
before rounding. It provides internal regression checks for the workflow.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

from antibiotic_mechanistic_pd import TwoCompartmentPK
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS

BL = ["Ceftazidime", "Piperacillin-Tazobactam", "Meropenem", "Cefepime"]
AG = ["Gentamicin", "Tobramycin", "Amikacin"]
FQ = ["Levofloxacin", "Ciprofloxacin", "Moxifloxacin"]
ED = ["Vancomycin", "Azithromycin", "Clindamycin", "Clarithromycin"]
CD = AG + FQ

_fails: list[str] = []
_n_checks = 0
_verbose = True


def _say(msg: str) -> None:
    if _verbose:
        print(msg)


def chk(label: str, got: float, want: float, tol: float = 0.0051) -> None:
    """Assert a single scalar claim, printing the data value beside the claim."""
    global _n_checks
    _n_checks += 1
    ok = abs(got - want) <= tol
    if not ok:
        _fails.append(f"{label}: expected {want}, data gives {got:.4f}")
    _say(f"  [{'OK ' if ok else 'BAD'}] {label}: data={got:.4f} vs claim={want}")


def rng(label: str, series, lo: float, hi: float, tol: float = 0.0051) -> None:
    """Assert that a quoted min-max range matches the data exactly at both ends."""
    chk(label + " (min)", float(series.min()), lo, tol)
    chk(label + " (max)", float(series.max()), hi, tol)


def shape(label: str, holds: bool, described_as: str) -> None:
    """Assert a qualitative shape claim (monotonic / non-monotonic / invariant)."""
    global _n_checks
    _n_checks += 1
    if not holds:
        _fails.append(f"{label}: expected {described_as}, data disagrees")
    _say(f"  [{'OK ' if holds else 'BAD'}] {label} = {holds} (expected: {described_as})")


def run_checks(root: str | None = None, verbose: bool = True) -> tuple[int, list[str]]:
    """Run every claim check against the artifacts in ``root``.

    Returns ``(n_checks, failures)``. Does not raise or exit, so callers such as
    the pytest suite can assert on the result directly.
    """
    global _fails, _n_checks, _verbose
    _fails, _n_checks, _verbose = [], 0, verbose

    ROOT = root or PROJECT_ROOT
    if ROOT != PROJECT_ROOT and ROOT not in sys.path:
        sys.path.insert(0, ROOT)

    s = pd.read_csv(os.path.join(ROOT, "mechanistic_qsp_scores.csv")).set_index("Drug")
    m = pd.read_csv(os.path.join(ROOT, "mechanistic_simulation_results.csv")).set_index("Drug")
    sens = pd.read_csv(os.path.join(ROOT, "sensitivity_analysis_results.csv"))
    rob = pd.read_csv(os.path.join(ROOT, "regimen_benefit_robustness.csv")).set_index("Drug")
    fac = pd.read_csv(os.path.join(ROOT, "aminoglycoside_factorial_interaction.csv"))
    dec = pd.read_csv(os.path.join(ROOT, "aminoglycoside_factorial_decomposition.csv"))

    _say("== Abstract / Results 3.2: beta-lactams ==")
    rng("BL R2 fT>MIC", s.loc[BL, "R2_fT_MIC"], 0.972, 0.994)
    rng("BL RMSE fT>MIC", s.loc[BL, "RMSE_fT_MIC"], 0.298, 0.525)
    rng("BL R2 fAUC", s.loc[BL, "R2_fAUC_MIC"], 0.691, 0.837)
    rng("BL R2 fCmax", s.loc[BL, "R2_fCmax_MIC"], 0.415, 0.509)
    rng("BL TDS", s.loc[BL, "TDS"], 90.2, 98.2, 0.051)
    rng("BL HI", s.loc[BL, "Hybrid_Index"], 0.094, 0.342)
    rng("BL RB", s.loc[BL, "Informative_RB_q6_q24"], 3.45, 4.64, 0.0051)

    _say("== Results 3.2: concentration-dependent ==")
    rng("CD R2 fAUC", s.loc[CD, "R2_fAUC_MIC"], 0.985, 0.997, 0.0051)
    rng("CD R2 fCmax", s.loc[CD, "R2_fCmax_MIC"], 0.885, 0.951)
    rng("AG RB", s.loc[AG, "Informative_RB_q6_q24"], -4.36, -1.74, 0.0051)
    rng("FQ RB", s.loc[FQ, "Informative_RB_q6_q24"], -2.04, -1.43, 0.0051)
    rng("CD CDS", s.loc[CD, "CDS"], 43.5, 56.0, 0.051)
    rng("CD EDS", s.loc[CD, "EDS"], 34.4, 49.8, 0.051)
    rng("CD TDS", s.loc[CD, "TDS"], 6.7, 9.7, 0.051)
    rng("CD HI", s.loc[CD, "Hybrid_Index"], 0.810, 0.852)

    _say("== Results 3.2: exposure-dependent ==")
    rng("ED R2 fAUC", s.loc[ED, "R2_fAUC_MIC"], 0.981, 0.998, 0.0051)
    rng("ED RMSE fAUC", s.loc[ED, "RMSE_fAUC_MIC"], 0.097, 0.160)
    chk("ED max |RB|", float(s.loc[ED, "Informative_RB_q6_q24"].abs().max()), 0.27)
    rng("ED EDS", s.loc[ED, "EDS"], 74.7, 82.1, 0.051)
    rng("ED HI", s.loc[ED, "Hybrid_Index"], 0.529, 0.634)
    chk("Clindamycin TDS", float(s.loc["Clindamycin", "TDS"]), 19.4, 0.051)
    chk("Azithromycin TDS", float(s.loc["Azithromycin", "TDS"]), 5.5, 0.051)

    _say("== Results 3.1: PK / MIC calibration ==")
    rng("fluoroquinolone t1/2 (all 3)", m.loc[FQ, "PK_t12_beta_h"], 4.91, 10.15, 0.0051)
    rng("AG t1/2 primary", m.loc[["Gentamicin", "Tobramycin"], "PK_t12_beta_h"], 3.32, 3.70, 0.0051)
    rng("AG early-kill ratio", m.loc[AG, "EarlyKill_Ratio_16_4"], 7.08, 7.57, 0.0051)
    rng("FQ early-kill ratio", m.loc[FQ, "EarlyKill_Ratio_16_4"], 2.36, 2.52, 0.0051)
    rng("FQ 4h kill @16x", m.loc[FQ, "EarlyKill_4h_16x"], 1.91, 2.15, 0.0051)
    rng("BL early-kill ratio", m.loc[BL, "EarlyKill_Ratio_16_4"], 1.96, 2.75, 0.0051)
    rng("BL 4h kill @16x", m.loc[BL, "EarlyKill_4h_16x"], 1.13, 1.26, 0.0051)
    rng("all 0.5x MIC", m["LogRed_24h_0.5x"], -2.89, -0.72, 0.0051)
    rng("all 1x MIC", m["LogRed_24h_1x"], -0.19, 0.57, 0.0051)
    rng("BL q24h %fT>MIC", m.loc[BL, "Clin_fT_MIC_q24h_pct"], 38.5, 75.4, 0.051)
    rng("gent/tobra q24h fCmax/MIC", m.loc[["Gentamicin", "Tobramycin"], "Clin_fCmax_MIC_q24h"], 21.6, 22.2, 0.051)
    rng("gent/tobra q24h %fT>MIC", m.loc[["Gentamicin", "Tobramycin"], "Clin_fT_MIC_q24h_pct"], 48.5, 53.4, 0.051)
    rng("levo/cipro q24h fCmax/MIC", m.loc[["Levofloxacin", "Ciprofloxacin"], "Clin_fCmax_MIC_q24h"], 16.7, 31.4, 0.051)
    rng("levo/cipro fAUC/MIC", m.loc[["Levofloxacin", "Ciprofloxacin"], "Clin_fAUC_MIC_ss"], 110.4, 129.2, 0.051)
    chk("vancomycin fAUC/MIC", float(m.loc["Vancomycin", "Clin_fAUC_MIC_ss"]), 199.2, 0.051)

    # Recomputed at full precision rather than read from the rounded CSV cell; see
    # the module docstring for why dividing the stored 199.2 by f_u is misleading.
    van = ALL_DRUGS["Vancomycin"]
    van_pk = TwoCompartmentPK(**van["PK"])
    van_idx = van_pk.compute_pk_indices(
        van_pk.build_regimen(dose=van["daily_dose"], tau=24.0, t_end=72.0),
        mic=van["MIC"], t_start=48.0, t_end=72.0,
    )
    chk("vancomycin total AUC/MIC (unrounded)", van_idx["fAUC_MIC"] / van["PK"]["fu"], 442.6, 0.06)

    chk("azithromycin t1/2", float(m.loc["Azithromycin", "PK_t12_beta_h"]), 67.43, 0.0051)
    rng("macrolide 24h @4x-16x",
        m.loc[["Azithromycin", "Clindamycin", "Clarithromycin"], ["LogRed_24h_4x", "LogRed_24h_16x"]].stack(),
        0.50, 0.84, 0.0051)
    rng("vancomycin 24h kill 4x-16x",
        m.loc[["Vancomycin"], ["LogRed_24h_4x", "LogRed_24h_16x"]].stack(), 1.96, 2.37, 0.0051)

    _say("== Results 3.3: sensitivity sweeps ==")
    cef = sens[(sens.Drug == "Ceftazidime")].set_index("Parameter_Value")
    rng("ceftaz R2 fT (koff>=0.4)", cef.loc[[0.4, 0.85, 1.5, 2.5], "R2_fT_MIC"], 0.970, 0.972)
    rng("ceftaz RB (koff>=0.4)", cef.loc[[0.4, 0.85, 1.5, 2.5], "Mean_RB_q6_q24"], 3.09, 3.55, 0.0051)
    rng("ceftaz TDS (koff>=0.4)", cef.loc[[0.4, 0.85, 1.5, 2.5], "TDS"], 88.7, 90.2, 0.051)
    chk("ceftaz RB @koff=0.15", float(cef.loc[0.15, "Mean_RB_q6_q24"]), 1.61, 0.0051)
    chk("ceftaz TDS @koff=0.15", float(cef.loc[0.15, "TDS"]), 60.7, 0.051)
    chk("ceftaz R2fT @koff=0.05", float(cef.loc[0.05, "R2_fT_MIC"]), 0.684)
    chk("ceftaz R2fAUC @koff=0.05", float(cef.loc[0.05, "R2_fAUC_MIC"]), 0.982)
    chk("ceftaz RB @koff=0.05", float(cef.loc[0.05, "Mean_RB_q6_q24"]), -1.28, 0.0051)

    gar = sens[(sens.Drug == "Gentamicin") & (sens.Parameter == "gamma_ar")].set_index("Parameter_Value")
    chk("gamma_ar=0 RB", float(gar.loc[0.0, "Mean_RB_q6_q24"]), -0.84, 0.0051)
    chk("gamma_ar=0.95 RB", float(gar.loc[0.95, "Mean_RB_q6_q24"]), -1.91, 0.0051)
    chk("gamma_ar=0.50 RB", float(gar.loc[0.50, "Mean_RB_q6_q24"]), -1.54, 0.0051)
    chk("gamma_ar=0.70 RB", float(gar.loc[0.70, "Mean_RB_q6_q24"]), -1.27, 0.0051)
    chk("gamma_ar=0 R2fCmax", float(gar.loc[0.0, "R2_fCmax_MIC"]), 0.853)
    chk("gamma_ar=0.95 R2fCmax", float(gar.loc[0.95, "R2_fCmax_MIC"]), 0.904)
    chk("gamma_ar=0 CDS", float(gar.loc[0.0, "CDS"]), 29.3, 0.051)
    chk("gamma_ar=0.95 CDS", float(gar.loc[0.95, "CDS"]), 52.7, 0.051)
    shape("gamma_ar R2_fCmax monotonic increasing",
          bool(np.all(np.diff(gar.sort_index()["R2_fCmax_MIC"].values) >= 0)), "monotonic")
    shape("gamma_ar RB non-monotonic",
          not bool(np.all(np.diff(gar.sort_index()["Mean_RB_q6_q24"].values) <= 0)), "NOT monotonic")

    alp = sens[(sens.Drug == "Gentamicin") & (sens.Parameter == "alpha")].set_index("Parameter_Value")
    chk("alpha=0 RB", float(alp.loc[0.0, "Mean_RB_q6_q24"]), -0.58, 0.0051)
    chk("alpha=10 RB", float(alp.loc[10.0, "Mean_RB_q6_q24"]), -2.49, 0.0051)
    chk("alpha=14 RB", float(alp.loc[14.0, "Mean_RB_q6_q24"]), -2.37, 0.0051)
    chk("alpha=0 CDS", float(alp.loc[0.0, "CDS"]), 22.9, 0.051)
    chk("alpha=10 CDS", float(alp.loc[10.0, "CDS"]), 52.0, 0.051)
    chk("alpha=14 CDS", float(alp.loc[14.0, "CDS"]), 49.4, 0.051)

    cip = sens[(sens.Drug == "Ciprofloxacin")].set_index("Parameter_Value")
    chk("cipro H=1 RB", float(cip.loc[1.0, "Mean_RB_q6_q24"]), -0.86, 0.0051)
    chk("cipro H=4 RB", float(cip.loc[4.0, "Mean_RB_q6_q24"]), -1.62, 0.0051)
    chk("cipro H=1 TDS", float(cip.loc[1.0, "TDS"]), 14.5, 0.051)
    chk("cipro H=4 TDS", float(cip.loc[4.0, "TDS"]), 2.6, 0.051)
    chk("cipro H=1 CDS", float(cip.loc[1.0, "CDS"]), 31.7, 0.051)
    chk("cipro H=4 CDS", float(cip.loc[4.0, "CDS"]), 44.6, 0.051)
    shape("cipro RB monotonic non-increasing",
          bool(np.all(np.diff(cip.sort_index()["Mean_RB_q6_q24"].values) <= 1e-9)), "monotonic")
    shape("cipro TDS monotonic decreasing",
          bool(np.all(np.diff(cip.sort_index()["TDS"].values) <= 1e-9)), "monotonic")

    azi = sens[(sens.Drug == "Azithromycin")].set_index("Parameter_Value")
    chk("azi koff=0.03 R2fCmax", float(azi.loc[0.03, "R2_fCmax_MIC"]), 0.982)
    chk("azi koff=0.03 RB", float(azi.loc[0.03, "Mean_RB_q6_q24"]), -0.61, 0.0051)
    chk("azi koff=0.15 EDS", float(azi.loc[0.15, "EDS"]), 82.1, 0.051)
    chk("azi koff=0.15 RB", float(azi.loc[0.15, "Mean_RB_q6_q24"]), -0.12, 0.0051)
    chk("azi koff=1.20 RB", float(azi.loc[1.20, "Mean_RB_q6_q24"]), 0.40, 0.0051)
    chk("azi koff=1.20 TDS", float(azi.loc[1.20, "TDS"]), 19.9, 0.051)

    vsw = sens[(sens.Drug == "Vancomycin")].set_index("Parameter_Value")
    rng("vanco EDS (slow kbact)", vsw.loc[[0.15, 0.25, 0.35, 0.65], "EDS"], 80.1, 82.1, 0.051)
    chk("vanco max |RB| slow", float(vsw.loc[[0.15, 0.25, 0.35, 0.65], "Mean_RB_q6_q24"].abs().max()), 0.28, 0.0051)
    rng("vanco RB (fast kbact)", vsw.loc[[1.1, 1.8], "Mean_RB_q6_q24"], -1.50, -0.84, 0.0051)
    rng("vanco CDS (fast kbact)", vsw.loc[[1.1, 1.8], "CDS"], 34.9, 52.9, 0.051)

    _say("== Results 3.2.1 / Table S1: robustness (12-dose & converged 60-dose) ==")
    chk("n_inf primary min (CD agents)", float(m.loc[CD, "N_Informative_Doses"].min()), 2.0)
    chk("n_inf primary max (CD agents)", float(m.loc[CD, "N_Informative_Doses"].max()), 3.0)
    rng("n_inf ED agents", m.loc[ED, "N_Informative_Doses"], 10, 12)
    rng("n_inf BL agents", m.loc[BL, "N_Informative_Doses"], 7, 10)
    rng("strict 12d RB beta-lactams", rob.loc[BL, "RB_both"], 4.149, 6.967, 0.0051)
    rng("strict 12d RB conc-dep", rob.loc[CD, "RB_both"], -3.001, -1.433, 0.0051)
    chk("strict 12d RB tobramycin", float(rob.loc["Tobramycin", "RB_both"]), -2.94, 0.0051)
    chk("strict 12d max |RB| exposure-dep", float(rob.loc[ED, "RB_both"].abs().max()), 0.27, 0.0051)
    rng("60d strict n_inf (CD agents)", rob.loc[CD, "N_Informative_dense60_both"], 7, 11)
    rng("60d strict n_inf (BL agents)", rob.loc[BL, "N_Informative_dense60_both"], 8, 14)
    rng("60d strict RB beta-lactams", rob.loc[BL, "RB_dense60_both"], 4.39, 6.73, 0.0051)
    rng("60d strict RB conc-dep", rob.loc[CD, "RB_dense60_both"], -3.61, -1.45, 0.0051)
    chk("60d primary RB tobramycin", float(rob.loc["Tobramycin", "RB_dense60_any"]), -2.99, 0.0051)
    chk("60d strict max |RB| exposure-dep", float(rob.loc[ED, "RB_dense60_both"].abs().max()), 0.28, 0.0051)
    shape(f"category invariant 14/14 across all 5 definitions (n={int(rob.Category_Invariant.sum())})",
          bool(rob.Category_Invariant.all()), "invariant for all 14")
    shape(f"concordant under all 5 definitions 14/14 (n={int(rob.Concordant_All_Definitions.sum())})",
          bool(rob.Concordant_All_Definitions.all()), "concordant for all 14")
    rng("strict 12d n_inf ED agents", rob.loc[ED, "N_Informative_both"], 9, 12)

    _say("== Table 4: converged 60-dose aminoglycoside 2x2 factorial (3 drugs) ==")
    g60 = fac[(fac.Drug == "Gentamicin") & (fac.Grid_Doses == 60)].set_index("Cell")
    chk("gent 60d neither RB_any", float(g60.loc["neither", "RB_Any"]), 0.26, 0.0055)
    chk("gent 60d alpha_only RB_any", float(g60.loc["alpha_only", "RB_Any"]), -0.97, 0.0055)
    chk("gent 60d gamma_only RB_any", float(g60.loc["gamma_AR_only", "RB_Any"]), -0.22, 0.0055)
    chk("gent 60d both RB_any", float(g60.loc["both", "RB_Any"]), -2.04, 0.0055)

    def _drow(drug: str, grid: int, metric: str):
        return dec[(dec.Drug == drug) & (dec.Grid_Doses == grid) & (dec.Metric == metric)].iloc[0]

    gd_any = _drow("Gentamicin", 60, "RB_any")
    chk("gent 60d RB_any eff_alpha", float(gd_any["Simple_Eff_Alpha"]), -1.23, 0.0051)
    chk("gent 60d RB_any eff_gamma", float(gd_any["Simple_Eff_Gamma"]), -0.48, 0.0051)
    chk("gent 60d RB_any additive", float(gd_any["Additive_Pred"]), -1.71, 0.0051)
    chk("gent 60d RB_any observed", float(gd_any["Observed_Combined"]), -2.30, 0.0051)
    chk("gent 60d RB_any interaction", float(gd_any["Interaction"]), -0.59, 0.0051)
    chk("gent 60d RB_any interaction pct", float(gd_any["Interaction_Pct_Additive"]), 34.7, 0.051)

    for dr, pct_strict, pct_area, pct_ed50 in (
        ("Gentamicin", 22.6, 17.1, 29.9),
        ("Amikacin", 23.8, 16.1, 29.0),
        ("Tobramycin", 24.6, 8.3, 24.5),
    ):
        chk(f"{dr} 60d strict RB interaction pct", float(_drow(dr, 60, "RB_both")["Interaction_Pct_Additive"]), pct_strict, 0.051)
        chk(f"{dr} 60d area interaction pct", float(_drow(dr, 60, "Area_q6_q24")["Interaction_Pct_Additive"]), pct_area, 0.051)
        chk(f"{dr} 60d dlog10_ED50 interaction pct", float(_drow(dr, 60, "dlog10_ED50")["Interaction_Pct_Additive"]), pct_ed50, 0.051)

    chk("amikacin 60d neither RB_any", float(_drow("Amikacin", 60, "RB_any")["Neither"]), 0.17, 0.0051)
    chk("amikacin 60d alpha_only RB_any", float(_drow("Amikacin", 60, "RB_any")["Alpha_Only"]), -1.14, 0.0051)
    chk("amikacin 60d gamma_only RB_any", float(_drow("Amikacin", 60, "RB_any")["Gamma_Only"]), -0.32, 0.0051)
    chk("tobramycin 60d neither RB_any", float(_drow("Tobramycin", 60, "RB_any")["Neither"]), -0.56, 0.0051)
    chk("tobramycin 60d both RB_any", float(_drow("Tobramycin", 60, "RB_any")["Both"]), -2.99, 0.0051)
    # 12-dose coarse-grid instability diagnostic values quoted in Table 4 notes
    chk("gent 12d RB_any interaction pct (coarse artifact)", float(_drow("Gentamicin", 12, "RB_any")["Interaction_Pct_Additive"]), 3.4, 0.051)
    chk("amikacin 12d RB_any interaction pct (coarse artifact)", float(_drow("Amikacin", 12, "RB_any")["Interaction_Pct_Additive"]), 49.6, 0.051)
    chk("tobramycin 12d RB_any interaction pct (coarse artifact)", float(_drow("Tobramycin", 12, "RB_any")["Interaction_Pct_Additive"]), 88.2, 0.051)
    sub60 = dec[dec.Grid_Doses == 60]
    shape("all 12 converged 60-dose drug x metric factorial interactions super-additive",
          bool((sub60["Interaction"] < 0).all()), "all 12 negative (super-additive)")

    return _n_checks, list(_fails)


def main(argv: list[str] | None = None) -> int:
    """CLI entry point: run the checks, print a verdict, return an exit code."""
    args = sys.argv[1:] if argv is None else argv
    n_checks, fails = run_checks(args[0] if args else None, verbose=True)

    print("\n" + "=" * 70)
    if fails:
        print(f"FAILED CHECKS ({len(fails)} of {n_checks}):")
        for f in fails:
            print("  - " + f)
        return 1
    print(f"ALL {n_checks} NUMERICAL EXPECTATIONS VERIFIED AGAINST REGENERATED ARTIFACTS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
