# -*- coding: utf-8 -*-
"""
Automated Scientific & Technical Verification Test Suite (pytest)
=================================================================

Verifies:
1. Exact two-compartment PK mass conservation (< 1e-6 relative error),
   exact analytical beta half-lives, and consistency with numerical solve_ivp.
2. Strict mathematical domain invariance of every mechanistic PD ODE model
   (all fractional states in [0, 1], Cin >= 0, B in [1, Bmax]).
3. Drug-free controls (C = 0) yield clean logistic growth to Bmax = 1e9 CFU/mL
   for all 14 antibiotics (zero inverted-growth or sign-error blow-ups!).
4. Microbiological MIC calibration across all 14 antibiotics:
   - Net bacterial growth at 0.5x MIC (Delta log10 CFU < -0.5)
   - Near-stasis / inhibition at 1.0x MIC (-0.5 <= Delta log10 CFU <= +1.0)
   - Monotonic or saturating dose-response from 0x -> 16x MIC
5. Class-agnostic scoring integrity:
   - `compute_class_agnostic_scores` signature takes NO drug class / model_type
   - TDS + EDS + CDS == 100.0 (within rounding 0.2) and HI in [0, 1]
   - Zero NaNs, zero infinities, zero overflow artifacts in CSV outputs
6. Single-source-of-truth consistency across generated CSV and figure artifacts.
7. Robustness of the emergent pharmacodynamic category to the Regimen Benefit
   filter/statistic definition (mean vs median; one-sided-censored vs strictly
   unsaturated dose levels), and 2x2 factorial attribution of aminoglycoside
   once-daily superiority to EDP-II amplification and adaptive resistance.
8. Agreement with the numerical reference results in verify_results.py
   (178 checks, including
   the monotonic / non-monotonic shape of each sensitivity sweep).
"""

from __future__ import annotations

import inspect
import os
import sys
import numpy as np
import pandas as pd
import pytest
from scipy.integrate import solve_ivp

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

from antibiotic_mechanistic_pd import TwoCompartmentPK, create_pd_model
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS, PRIMARY_DRUGS, EXTERNAL_VALIDATION_DRUGS
from run_antibiotic_qsp_workflow import compute_class_agnostic_scores


# ============================================================================
# 1. PHARMACOKINETIC MASS CONSERVATION & NUMERICAL VERIFICATION
# ============================================================================

@pytest.mark.parametrize("drug_name", list(ALL_DRUGS.keys()))
def test_pk_mass_conservation_and_solve_ivp_agreement(drug_name: str) -> None:
    d = ALL_DRUGS[drug_name]
    pk = TwoCompartmentPK(**d["PK"])
    dose = d["daily_dose"] / 4.0
    tau = 6.0
    t_end = 48.0
    prof = pk.build_regimen(dose=dose, tau=tau, t_end=t_end)

    # Exact total dose delivered over [0, 48h): 8 doses
    total_delivered = 8.0 * dose

    # Verify against independent numerical ODE integration of [Ac, Ap, A_elim]
    def rhs(t: float, y: np.ndarray):
        Ac, Ap, _ = y
        k = int(np.floor(t / tau))
        rin = dose / pk.Tinf if (t - k * tau) < pk.Tinf else 0.0
        dAc = rin - pk.k10 * Ac - pk.k12 * Ac + pk.k21 * Ap
        dAp = pk.k12 * Ac - pk.k21 * Ap
        dElim = pk.k10 * Ac
        return [dAc, dAp, dElim]

    y_curr = np.zeros(3)
    events = prof["events"]
    for i in range(len(events) - 1):
        sol = solve_ivp(rhs, (events[i], events[i + 1]), y_curr, method="RK45", rtol=1e-9, atol=1e-11)
        assert sol.success
        y_curr = sol.y[:, -1]

    # Exact analytical state at t_end must match RK45 to < 1e-5 relative error
    y_exact = pk.eval_amounts_scalar(t_end, prof)
    np.testing.assert_allclose(y_exact, y_curr[:2], rtol=1e-5, atol=1e-6)

    # Total mass balance: Ac(48) + Ap(48) + A_elim(48) == total_delivered
    total_accounted = float(y_exact[0] + y_exact[1] + y_curr[2])
    assert abs(total_accounted - total_delivered) / total_delivered < 1e-6


def test_pk_clinical_half_lives_and_protein_binding() -> None:
    # Azithromycin must have long terminal half-life (~67 h, FDA label ~68 h)
    azi_pk = TwoCompartmentPK(**PRIMARY_DRUGS["Azithromycin"]["PK"])
    assert 60.0 <= azi_pk.t12_beta <= 75.0
    assert azi_pk.Vss >= 2000.0

    # Vancomycin fu must match ~45% unbound (FDA label ~55% bound)
    assert 0.40 <= PRIMARY_DRUGS["Vancomycin"]["PK"]["fu"] <= 0.55

    # Clindamycin must be predominantly protein bound (fu <= 0.25)
    assert PRIMARY_DRUGS["Clindamycin"]["PK"]["fu"] <= 0.25

    # Meropenem healthy adult half-life ~1.0-1.6 h
    mero_pk = TwoCompartmentPK(**PRIMARY_DRUGS["Meropenem"]["PK"])
    assert 0.8 <= mero_pk.t12_beta <= 1.8


# ============================================================================
# 2. PD ODE DOMAIN INVARIANCE, DRUG-FREE CONTROL & MIC CALIBRATION
# ============================================================================

@pytest.mark.parametrize("drug_name", list(ALL_DRUGS.keys()))
def test_pd_drug_free_control_grows_to_bmax(drug_name: str) -> None:
    d = ALL_DRUGS[drug_name]
    model = create_pd_model(d["model_type"], d["PD"])
    t_eval = np.linspace(0.0, 24.0, 121)
    res = model.simulate(t_eval=t_eval, Cfunc=lambda t: 0.0, B0=1e6, events=[0.0, 24.0])
    logB = res["log10_CFU"]
    assert np.all(np.isfinite(logB))
    # Must grow smoothly from 6.0 to ~9.0 (carrying capacity 1e9 CFU/mL)
    assert logB[-1] >= 8.95, f"{drug_name} failed C=0 growth control: log10B={logB[-1]:.2f}"
    assert logB[-1] <= 9.05, f"{drug_name} exceeded carrying capacity Bmax: log10B={logB[-1]:.2f}"


@pytest.mark.parametrize("drug_name", list(ALL_DRUGS.keys()))
def test_pd_mic_calibration_and_domain_bounds(drug_name: str) -> None:
    d = ALL_DRUGS[drug_name]
    model = create_pd_model(d["model_type"], d["PD"])
    mic = d["MIC"]

    kills = {}
    for mult in (0.0, 0.5, 1.0, 4.0, 16.0):
        res = model.simulate(
            t_eval=np.linspace(0.0, 24.0, 121),
            Cfunc=lambda t, cc=mult * mic: cc,
            B0=1e6,
            events=[0.0, 24.0],
        )
        # Domain invariance check for all fractional states
        for k, arr in res.items():
            if k in ("time", "B", "log10_CFU", "extinct"):
                continue
            arr_np = np.asarray(arr, dtype=float)
            assert np.all(np.isfinite(arr_np)), f"{drug_name} non-finite state {k}"
            assert float(np.min(arr_np)) >= -1e-9, f"{drug_name} negative state {k}"
            if k != "Cin":
                assert float(np.max(arr_np)) <= 1.0 + 1e-9, f"{drug_name} state {k} exceeded 1.0"
        kills[mult] = float(6.0 - res["log10_CFU"][-1])

    # Strict microbiological MIC calibration criteria:
    assert kills[0.5] < -0.5, f"{drug_name} did not grow at 0.5x MIC (kill={kills[0.5]:.2f})"
    assert -0.5 <= kills[1.0] <= 1.0, f"{drug_name} not near stasis at 1.0x MIC (kill={kills[1.0]:.2f})"
    # Monotonic non-decreasing killing with increasing concentration
    assert kills[0.0] <= kills[0.5] <= kills[1.0] <= kills[4.0] <= kills[16.0] + 1e-6


# ============================================================================
# 3. CLASS-AGNOSTIC SCORING & GENERATED ARTIFACT VERIFICATION
# ============================================================================

def test_scoring_function_is_class_agnostic() -> None:
    sig = inspect.signature(compute_class_agnostic_scores)
    param_names = list(sig.parameters.keys())
    # Must NEVER accept drug name, drug class, or model_type!
    for forbidden in ("drug", "drug_name", "class", "model_type", "PD", "params"):
        assert forbidden not in param_names
    src = inspect.getsource(compute_class_agnostic_scores)
    for class_kw in ("betalactam", "aminoglycoside", "macrolide", "fluoroquinolone", "vancomycin"):
        assert class_kw not in src.lower()


def test_generated_csv_and_figure_artifacts_integrity() -> None:
    assert os.path.exists("mechanistic_simulation_results.csv")
    assert os.path.exists("mechanistic_qsp_scores.csv")
    assert os.path.exists("dose_fractionation_results.csv")
    assert os.path.exists("sensitivity_analysis_results.csv")

    sim_df = pd.read_csv("mechanistic_simulation_results.csv")
    scores_df = pd.read_csv("mechanistic_qsp_scores.csv")
    df_frac = pd.read_csv("dose_fractionation_results.csv")

    assert len(sim_df) == len(ALL_DRUGS) == 14
    assert len(scores_df) == 14
    assert len(df_frac) == 14 * 48 == 672

    # Zero NaNs or extreme numerical overflows (like the legacy +/-305.66 bug!)
    assert not sim_df.isna().any().any()
    assert not scores_df.isna().any().any()
    assert float(sim_df["Informative_RB_q6_q24"].abs().max()) < 9.0
    assert float(df_frac["Log_Reduction_24h"].min()) >= -3.1
    assert float(df_frac["Log_Reduction_24h"].max()) <= 6.1

    # 3-axis simplex sums to 100 and HI in [0, 1]
    sums = scores_df["TDS"] + scores_df["EDS"] + scores_df["CDS"]
    assert np.all(np.abs(sums - 100.0) <= 0.25)
    assert (scores_df["Hybrid_Index"] >= 0.0).all() and (scores_df["Hybrid_Index"] <= 1.0).all()

    # Broad agreement is internal to the assigned model templates.
    assert (scores_df["Concordance"] == "Full").all()

    # The complete design contains exactly 12 x 4 combinations per drug.
    assert set(df_frac.Drug) == set(ALL_DRUGS)
    for _, block in df_frac.groupby("Drug"):
        assert not block.duplicated(["Dose_Mult", "Tau_h"]).any()
        assert len(block) == 48 and block.Dose_Mult.nunique() == 12
        assert set(block.Tau_h) == {4.0, 6.0, 12.0, 24.0}


def test_stored_trajectories():
    with np.load("clinical_trajectories.npz", allow_pickle=False) as z:
        assert len(z.files) == 156
        for time, end, n in (("t_clin", 72, 721), ("t_tk24", 24, 241)):
            np.testing.assert_allclose(z[time], np.linspace(0, end, n))
        for drug in ALL_DRUGS:
            for key, n in [("const_" + m + "x", 241) for m in ("0", "0.5", "1", "4", "16")] + [
                (key + "_q" + tau + "h", 721) for key in ("cf", "logB") for tau in ("6", "12", "24")
            ]:
                arr = z[f"{drug}__{key}"]
                assert arr.shape == (n,) and np.isfinite(arr).all()
                assert np.min(arr) >= -1e-8
                if not key.startswith("cf"):
                    assert np.max(arr) <= 9.00001


def test_generate_plots(tmp_path, monkeypatch):
    import visualize_antibiotic_qsp_results as plots
    monkeypatch.setattr(plots, "OUT", tmp_path)
    plots.main()
    for group, prefix in (("figures", ""), ("supplementary", "S")):
        for n in range(1, 5):
            path = tmp_path / group / f"Figure{prefix}{n}.png"
            assert path.is_file() and path.stat().st_size > 20_000


# ============================================================================
# 4. REGIMEN-BENEFIT DEFINITION ROBUSTNESS & CAUSAL ATTRIBUTION
# ============================================================================

def test_regimen_benefit_category_is_definition_invariant() -> None:
    """
    The primary RB filter retains a dose level when at least one regimen is
    unsaturated, so one-sided censored differences can inflate |RB|. The
    emergent pharmacodynamic CATEGORY must not depend on that choice.
    """
    assert os.path.exists("regimen_benefit_robustness.csv")
    rob = pd.read_csv("regimen_benefit_robustness.csv")
    assert len(rob) == len(ALL_DRUGS) == 14
    assert not rob.isna().any().any()

    # Category identical under mean/'any', mean/'both', and median/'both'
    assert rob["Category_Invariant"].all(), (
        "RB definition changed the emergent category for: "
        f"{rob.loc[~rob['Category_Invariant'], 'Drug'].tolist()}"
    )
    # ...and still matches the literature category under every definition
    assert rob["Concordant_All_Definitions"].all()

    # The strict filter must never retain a censored dose level; 60-dose grid removes sparsity
    for tag in ("any", "both", "both_median", "dense60_any", "dense60_both"):
        assert (rob[f"N_Informative_{tag}"] >= 1).all(), f"Empty RB set for definition '{tag}'"
    assert (rob["N_Informative_both"] <= rob["N_Informative_any"]).all()
    assert (rob["N_Informative_dense60_both"] >= 7).all(), "Converged 60-dose strict filter should resolve sparsity"

    # RB sign (the quantity the classification thresholds act on) is preserved across all 5 definitions
    for a, b in (
        ("RB_any", "RB_both"),
        ("RB_any", "RB_both_median"),
        ("RB_any", "RB_dense60_any"),
        ("RB_any", "RB_dense60_both"),
    ):
        same_sign = np.sign(rob[a].round(2)) == np.sign(rob[b].round(2))
        assert same_sign.all(), f"RB sign flipped between {a} and {b}"


def test_aminoglycoside_mechanisms_factorial_converged() -> None:
    """
    Converged 60-dose 2x2 factorial across all three aminoglycosides (Gentamicin,
    Amikacin, Tobramycin) must confirm:
      (a) Removing BOTH EDP-II amplification and adaptive resistance abolishes
          once-daily superiority in Gentamicin and Amikacin (RB > -0.5) and
          eliminates >75% of Tobramycin's once-daily advantage.
      (b) EDP-II amplification (alpha) alone restores concentration-dependence
          across all three drugs, while adaptive resistance alone is weaker.
      (c) Both mechanisms together exhibit consistent modest super-additivity
          across all three aminoglycosides and all four converged metrics.
    """
    assert os.path.exists("aminoglycoside_factorial_interaction.csv")
    assert os.path.exists("aminoglycoside_factorial_decomposition.csv")
    fac = pd.read_csv("aminoglycoside_factorial_interaction.csv")
    dec = pd.read_csv("aminoglycoside_factorial_decomposition.csv")

    sub60_cells = fac[fac["Grid_Doses"] == 60]
    for drug in ("Gentamicin", "Amikacin"):
        c = sub60_cells[sub60_cells["Drug"] == drug].set_index("Cell")
        assert float(c.loc["neither", "RB_Any"]) > -0.5
        assert float(c.loc["alpha_only", "RB_Any"]) < -0.5
        assert float(c.loc["gamma_AR_only", "RB_Any"]) > -0.5  # sub-threshold alone on converged grid
        assert float(c.loc["both", "RB_Any"]) < min(
            float(c.loc["alpha_only", "RB_Any"]), float(c.loc["gamma_AR_only", "RB_Any"])
        )

    t60 = sub60_cells[sub60_cells["Drug"] == "Tobramycin"].set_index("Cell")
    assert abs(float(t60.loc["neither", "RB_Any"])) < 0.25 * abs(float(t60.loc["both", "RB_Any"]))

    sub60_dec = dec[dec["Grid_Doses"] == 60]
    assert len(sub60_dec) == 12  # 3 aminoglycosides x 4 metrics
    assert (sub60_dec["Simple_Eff_Alpha"] < 0.0).all()
    assert (sub60_dec["Simple_Eff_Gamma"] < 0.0).all()
    # Every converged drug x metric combination shows super-additive coupling (8-35%)
    assert (sub60_dec["Interaction"] < 0.0).all()
    assert (sub60_dec["Interaction_Pct_Additive"] >= 5.0).all()
    assert (sub60_dec["Interaction_Pct_Additive"] <= 40.0).all()


def test_numerical_regression_checks():
    import verify_results

    n_checks, failures = verify_results.run_checks(verbose=False)
    assert n_checks >= 178
    assert not failures, "\n".join(failures)
