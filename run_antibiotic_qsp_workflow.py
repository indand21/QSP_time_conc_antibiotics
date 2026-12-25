# -*- coding: utf-8 -*-
"""
QSP Antibiotic Mechanistic Modeling & Class-Agnostic Dose-Fractionation Workflow
================================================================================

Simulation workflow:
1. Load reference PK/PD parameters (10 primary + 4 additional drugs)
2. Verify microbiological MIC calibration (constant 0x to 16x MIC over 24 h) and
   measure early-phase kill acceleration (4 h kill at 16x vs 4x MIC)
3. Run 72 h clinical-dose simulations across 3 regimens (q6h, q12h, q24h) at each
   drug's reference daily amount and store trajectories for visualization
4. Execute a 48-regimen dose-fractionation matrix (12 log-spaced total daily doses
   x 4 intervals: q4h, q6h, q12h, q24h; 24 h primary endpoint per Craig/Vogelman
   paradigm) for all 14 drugs (672 PK/PD simulations)
5. Fit class-agnostic 4-parameter Hill Emax models separately to %fT>MIC, fAUC/MIC,
   and fCmax/MIC; compute R^2, RMSE, AICc, Akaike weights, informative non-saturated
   Regimen Benefit (RB_q6-q24), 3-axis QSP simplex scores (TDS, EDS, CDS summing to
   100), normalized Shannon Hybrid Index (HI), and class-agnostic classification
   (ZERO `if model_type == ...` branching!)
6. Run mechanistic parameter perturbation sensitivity analyses demonstrating how
   molecular target kinetics shift emergent PK/PD index dominance
7. Export reproducible CSV/NPZ artifacts for tables, figures, and tests

Generated Outputs:
  - mechanistic_simulation_results.csv
  - mechanistic_qsp_scores.csv
  - dose_fractionation_results.csv
  - sensitivity_analysis_results.csv
  - clinical_trajectories.npz
"""

from __future__ import annotations

import time
from typing import Dict, List, Tuple, Any
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

from antibiotic_mechanistic_pd import TwoCompartmentPK, create_pd_model
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS


# ============================================================================
# CLASS-AGNOSTIC NONLINEAR HILL EMAX FITTING & SCORING
# ============================================================================

def hill_emax(x: np.ndarray, E0: float, Emax: float, EC50: float, gamma: float) -> np.ndarray:
    """4-parameter sigmoidal Hill Emax model relating PK/PD index X to log10 kill."""
    x_pos = np.maximum(np.asarray(x, dtype=float), 1e-12)
    return E0 + Emax * (x_pos ** gamma) / (EC50 ** gamma + x_pos ** gamma)


def fit_hill_model(x: np.ndarray, y: np.ndarray) -> Dict[str, Any]:
    """
    Multi-start bounded nonlinear least squares Hill Emax fit.
    Returns R^2, RMSE, MSE, AICc, and optimal parameters [E0, Emax, EC50, gamma].
    """
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    n = len(y_arr)
    y_min, y_max = float(np.min(y_arr)), float(np.max(y_arr))
    x_pos = x_arr[x_arr > 0]
    if len(x_pos) < 4 or (y_max - y_min) < 0.05:
        return {
            "R2": 0.0,
            "RMSE": float(np.std(y_arr)),
            "MSE": float(np.var(y_arr)),
            "AICc": float("inf"),
            "params": [y_min, 0.0, 1.0, 1.0],
        }

    best_rss = float("inf")
    best_popt = [y_min, max(y_max - y_min, 0.5), float(np.median(x_pos)), 1.5]
    quantiles = np.quantile(x_pos, [0.20, 0.45, 0.70, 0.90])
    upper_ec50 = max(float(np.max(x_arr)) * 100.0, 10.0)

    for ec50_init in quantiles:
        for g_init in (0.8, 2.0, 5.0):
            try:
                p0 = [y_min, max(y_max - y_min, 0.5), max(float(ec50_init), 1e-4), g_init]
                bounds = ([-4.0, 0.0, 1e-6, 0.2], [4.0, 12.0, upper_ec50, 20.0])
                popt, _ = curve_fit(hill_emax, x_arr, y_arr, p0=p0, bounds=bounds, maxfev=10000)
                pred = hill_emax(x_arr, *popt)
                rss = float(np.sum((y_arr - pred) ** 2))
                if rss < best_rss:
                    best_rss = rss
                    best_popt = [float(v) for v in popt]
            except Exception:
                continue

    tss = float(np.sum((y_arr - float(np.mean(y_arr))) ** 2))
    r2 = max(0.0, 1.0 - best_rss / tss) if tss > 1e-12 else 0.0
    mse = best_rss / n
    rmse = float(np.sqrt(mse))
    k = 5  # 4 Hill parameters + residual variance
    aicc = float(n * np.log(max(mse, 1e-12)) + 2 * k + (2 * k * (k + 1)) / max(n - k - 1, 1))
    return {
        "R2": r2,
        "RMSE": rmse,
        "MSE": mse,
        "AICc": aicc,
        "params": best_popt,
    }


def compute_class_agnostic_scores(
    fit_T: Dict[str, Any],
    fit_A: Dict[str, Any],
    fit_C: Dict[str, Any],
    mean_rb: float,
) -> Dict[str, Any]:
    """
    100% CLASS-AGNOSTIC QSP scoring and classification algorithm.

    Takes ONLY simulation-derived dose-fractionation fit statistics (for %fT>MIC,
    fAUC/MIC, fCmax/MIC) and informative non-saturated Regimen Benefit
    (mean_rb = mean[log10_red(q6h) - log10_red(q24h)]). Never inspects drug class
    or mechanistic parameter names.

    Outputs:
      - Akaike weights (w_fT, w_fAUC, w_fCmax) from AICc
      - 3-axis QSP simplex scores (TDS, EDS, CDS) summing to 100
      - Normalized Shannon entropy Hybrid Index (HI in [0, 1])
      - Dominant_Index and Classification
    """
    aics = np.array([fit_T["AICc"], fit_A["AICc"], fit_C["AICc"]], dtype=float)
    daics = aics - float(np.min(aics))
    w_aic = np.exp(-0.5 * np.minimum(daics, 700.0))
    w_aic = w_aic / float(np.sum(w_aic))

    # Relative inverse-MSE precision across the 3 PK/PD indices (stabilized with floor eps=0.02)
    eps = 0.02
    prec = np.array(
        [1.0 / (fit_T["MSE"] + eps), 1.0 / (fit_A["MSE"] + eps), 1.0 / (fit_C["MSE"] + eps)],
        dtype=float,
    )
    p_fit = prec / float(np.sum(prec))

    # Directional regimen-sensitivity evidence (universal symmetric mapping)
    reg_T = max(float(np.tanh(mean_rb / 1.5)), 0.0)
    reg_C = max(float(np.tanh(-mean_rb / 1.5)), 0.0)
    reg_E = float(np.exp(-((mean_rb / 0.75) ** 2)))

    # Equal-weight combination of index fit precision (50%) and dynamic regimen sensitivity (50%)
    A_T = 0.50 * p_fit[0] + 0.50 * reg_T
    A_E = 0.50 * p_fit[1] + 0.50 * reg_E
    A_C = 0.50 * p_fit[2] + 0.50 * reg_C
    total_A = A_T + A_E + A_C

    q = np.array([A_T, A_E, A_C], dtype=float) / total_A
    TDS, EDS, CDS = float(100.0 * q[0]), float(100.0 * q[1]), float(100.0 * q[2])

    # Normalized Shannon entropy Hybrid Index on the 3-axis simplex (0 = pure, 1 = equal 3-way)
    HI = float(-np.sum(q * np.log(np.maximum(q, 1e-12))) / np.log(3.0))

    r2_vals = [fit_T["R2"], fit_A["R2"], fit_C["R2"]]
    idx_names = ["%fT>MIC", "fAUC/MIC", "fCmax/MIC"]
    dominant_index = idx_names[int(np.argmax(r2_vals))]

    # Universal class-agnostic classification criteria
    if dominant_index == "%fT>MIC" and mean_rb > 0.5:
        classification = "Time-Dependent (fT>MIC)"
    elif mean_rb < -0.5 and (dominant_index in ("fCmax/MIC", "fAUC/MIC") or fit_C["R2"] >= fit_T["R2"]):
        if dominant_index == "fCmax/MIC" or (fit_C["R2"] >= 0.90 and mean_rb < -2.0):
            classification = "Concentration-Dependent (fCmax/fAUC)"
        else:
            classification = "Concentration-Dependent (fAUC/fCmax)"
    elif dominant_index == "fAUC/MIC" and abs(mean_rb) <= 0.5:
        classification = "Exposure-Dependent (fAUC/MIC)"
    elif mean_rb > 0.5:
        classification = "Hybrid (Time-Biased)"
    elif mean_rb < -0.5:
        classification = "Hybrid (Conc-Biased)"
    else:
        classification = "Balanced Hybrid"

    return {
        "w_AICc_fT": round(float(w_aic[0]), 4),
        "w_AICc_fAUC": round(float(w_aic[1]), 4),
        "w_AICc_fCmax": round(float(w_aic[2]), 4),
        "TDS": round(TDS, 1),
        "EDS": round(EDS, 1),
        "CDS": round(CDS, 1),
        "Hybrid_Index": round(HI, 3),
        "Dominant_Index": dominant_index,
        "Classification": classification,
    }


def evaluate_dose_fractionation(
    pk: TwoCompartmentPK,
    model_type: str,
    pd_params: Dict[str, float],
    mic: float,
    daily_dose: float,
    dose_mults: np.ndarray,
    taus: Tuple[float, ...] = (4.0, 6.0, 12.0, 24.0),
    t_end: float = 24.0,
    B0: float = 1e6,
) -> Tuple[pd.DataFrame, Dict[str, Any], Dict[str, Any], Dict[str, Any], float, int]:
    """Run the 48-regimen dose-fractionation matrix for a single drug/parameter set."""
    model = create_pd_model(model_type, pd_params)
    rows: List[Dict[str, float]] = []

    for dm in dose_mults:
        d_day = float(dm * daily_dose)
        for tau in taus:
            dose = d_day * (tau / 24.0)
            prof = pk.build_regimen(dose=dose, tau=tau, t_end=t_end)
            cf_fn = pk.make_cf_callable(prof)
            res = model.simulate(t_eval=None, Cfunc=cf_fn, B0=B0, events=prof["events"])  # type: ignore[arg-type]
            log_red = float(np.log10(B0) - res["log10_CFU"][-1])  # type: ignore[index]
            idx = pk.compute_pk_indices(prof, mic=mic, t_start=0.0, t_end=t_end)
            rows.append(
                {
                    "Dose_Mult": float(dm),
                    "Daily_Dose_mg": d_day,
                    "Tau_h": float(tau),
                    "Dose_mg": dose,
                    "Log_Reduction_24h": log_red,
                    "pct_fT_above_MIC": idx["pct_fT_above_MIC"],
                    "fAUC_MIC": idx["fAUC_MIC"],
                    "fCmax_MIC": idx["fCmax_MIC"],
                }
            )

    df_df = pd.DataFrame(rows)
    fit_T = fit_hill_model(df_df["pct_fT_above_MIC"].values, df_df["Log_Reduction_24h"].values)
    fit_A = fit_hill_model(df_df["fAUC_MIC"].values, df_df["Log_Reduction_24h"].values)
    fit_C = fit_hill_model(df_df["fCmax_MIC"].values, df_df["Log_Reduction_24h"].values)

    # Informative non-saturated Regimen Benefit: q6h - q24h where response is neither floored nor ceiled
    rbs: List[float] = []
    for dm in dose_mults:
        sub = df_df[np.isclose(df_df["Dose_Mult"], dm)]
        lr6 = float(sub[np.isclose(sub["Tau_h"], 6.0)]["Log_Reduction_24h"].iloc[0])
        lr24 = float(sub[np.isclose(sub["Tau_h"], 24.0)]["Log_Reduction_24h"].iloc[0])
        if (-2.85 < max(lr6, lr24)) and (min(lr6, lr24) < 5.75):
            rbs.append(lr6 - lr24)
    mean_rb = float(np.mean(rbs)) if rbs else 0.0
    return df_df, fit_T, fit_A, fit_C, mean_rb, len(rbs)


def check_concordance(model_cls: str, lit_cls: str) -> str:
    """Strict concordance check comparing broad pharmacodynamic category."""
    def broad(label: str) -> str:
        low = label.lower()
        if low.startswith("time-dependent"):
            return "Time-Dependent"
        if low.startswith("concentration-dependent"):
            return "Concentration-Dependent"
        if low.startswith("exposure-dependent"):
            return "Exposure-Dependent"
        return label

    return "Full" if broad(model_cls) == broad(lit_cls) else "Discordant"


# ============================================================================
# MECHANISTIC PARAMETER SENSITIVITY / PERTURBATION ANALYSIS
# ============================================================================

def run_mechanistic_sensitivity_analysis(dose_mults: np.ndarray) -> pd.DataFrame:
    """
    Sweep key molecular kinetic parameters across 5 representative drugs (one per
    class) and quantify how altering target kinetics shifts emergent dose-fractionation
    R^2 values and Regimen Benefit (RB_q6-q24).
    """
    sweeps = [
        # 1. Beta-lactam (Ceftazidime): PBP recovery rate koff (slow -> fast turnover)
        ("Ceftazidime", "koff", [0.05, 0.15, 0.40, 0.85, 1.50, 2.50], "PBP recovery rate koff (h^-1)"),
        # 2. Aminoglycoside (Gentamicin): adaptive resistance magnitude gamma_ar (0 -> 0.90)
        ("Gentamicin", "gamma_ar", [0.00, 0.25, 0.50, 0.70, 0.88, 0.95], "Adaptive resistance strength gamma_ar"),
        # 3. Aminoglycoside (Gentamicin): EDP-II uptake amplification alpha (0 -> 10)
        ("Gentamicin", "alpha", [0.0, 1.5, 3.5, 7.0, 10.0, 14.0], "EDP-II uptake amplification alpha"),
        # 4. Fluoroquinolone (Ciprofloxacin): killing Hill cooperativity H (1.0 -> 4.0)
        ("Ciprofloxacin", "H", [1.0, 1.5, 2.0, 2.4, 3.2, 4.0], "DNA damage kill Hill coefficient H"),
        # 5. Macrolide (Azithromycin): ribosome off-rate koff_slow (0.03 -> 1.0 h^-1)
        ("Azithromycin", "koff_slow", [0.03, 0.08, 0.15, 0.35, 0.70, 1.20], "Ribosome off-rate koff_slow (h^-1)"),
        # 6. Glycopeptide (Vancomycin): bactericidal rate kbact (0.15 -> 1.80 h^-1)
        ("Vancomycin", "kbact", [0.15, 0.25, 0.35, 0.65, 1.10, 1.80], "Bactericidal rate kbact (h^-1)"),
    ]

    sens_rows: List[Dict[str, Any]] = []
    for drug_name, param_name, values, label in sweeps:
        d = ALL_DRUGS[drug_name]
        pk = TwoCompartmentPK(**d["PK"])
        baseline_val = d["PD"][param_name]
        for val in values:
            pd_mod = dict(d["PD"])
            pd_mod[param_name] = float(val)
            # Keep Kd = koff/kinact approximately constant when sweeping beta-lactam koff
            # so we isolate kinetics (PAE/turnover speed) from potency shift!
            if drug_name == "Ceftazidime" and param_name == "koff":
                pd_mod["kinact"] = d["PD"]["kinact"] * (float(val) / baseline_val)
            if drug_name == "Azithromycin" and param_name == "koff_slow":
                pd_mod["kon"] = d["PD"]["kon"] * (float(val) / baseline_val)

            _, fit_T, fit_A, fit_C, mean_rb, n_inf = evaluate_dose_fractionation(
                pk=pk,
                model_type=d["model_type"],
                pd_params=pd_mod,
                mic=d["MIC"],
                daily_dose=d["daily_dose"],
                dose_mults=dose_mults,
            )
            sc = compute_class_agnostic_scores(fit_T, fit_A, fit_C, mean_rb)
            sens_rows.append(
                {
                    "Drug": drug_name,
                    "Model_Type": d["model_type"],
                    "Parameter": param_name,
                    "Parameter_Label": label,
                    "Parameter_Value": float(val),
                    "Is_Baseline": bool(np.isclose(val, baseline_val)),
                    "R2_fT_MIC": round(fit_T["R2"], 4),
                    "R2_fAUC_MIC": round(fit_A["R2"], 4),
                    "R2_fCmax_MIC": round(fit_C["R2"], 4),
                    "Mean_RB_q6_q24": round(mean_rb, 3),
                    "N_Informative_Doses": n_inf,
                    "TDS": sc["TDS"],
                    "EDS": sc["EDS"],
                    "CDS": sc["CDS"],
                    "Dominant_Index": sc["Dominant_Index"],
                    "Classification": sc["Classification"],
                }
            )
    return pd.DataFrame(sens_rows)


# ============================================================================
# MAIN EXECUTION WORKFLOW
# ============================================================================

def main() -> None:
    t0_wall = time.time()
    print("=" * 92)
    print("QSP ANTIBIOTIC MECHANISTIC MODELING & CLASS-AGNOSTIC DOSE-FRACTIONATION WORKFLOW (v3.0)")
    print("=" * 92)

    dose_mults = np.geomspace(0.02, 4.0, 12)
    t_clin = np.linspace(0.0, 72.0, 721)  # 0.1 h resolution over 72 h clinical protocol
    t_tk24 = np.linspace(0.0, 24.0, 241)

    sim_summary_rows: List[Dict[str, Any]] = []
    score_rows: List[Dict[str, Any]] = []
    df_all_chunks: List[pd.DataFrame] = []
    traj_store: Dict[str, np.ndarray] = {"t_clin": t_clin, "t_tk24": t_tk24}

    print(f"\nRunning 14 antibiotics (10 primary + 4 additional; 48 dose-fractionation regimens each)...")

    for drug_name, d in ALL_DRUGS.items():
        pk = TwoCompartmentPK(**d["PK"])
        model = create_pd_model(d["model_type"], d["PD"])
        mic = float(d["MIC"])
        daily_dose = float(d["daily_dose"])

        # --------------------------------------------------------------------
        # 1. Constant-concentration MIC calibration (0x to 16x MIC, 24 h)
        # --------------------------------------------------------------------
        mic_mults = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
        tk_24_vals: Dict[float, float] = {}
        tk_4h_vals: Dict[float, float] = {}
        for mult in mic_mults:
            c_val = mult * mic
            res24 = model.simulate(t_eval=t_tk24, Cfunc=lambda t, cc=c_val: cc, B0=1e6, events=[0.0, 24.0])
            tk_24_vals[mult] = float(6.0 - res24["log10_CFU"][-1])  # type: ignore[index]
            if mult in (4.0, 16.0):
                idx_4h = int(np.argmin(np.abs(t_tk24 - 4.0)))
                tk_4h_vals[mult] = float(6.0 - res24["log10_CFU"][idx_4h])  # type: ignore[index]
            if mult in (0.0, 0.5, 1.0, 4.0, 16.0):
                key = f"{drug_name}__const_{mult:g}x"
                traj_store[key] = np.asarray(res24["log10_CFU"], dtype=float)

        # Early kill acceleration ratio (4 h kill at 16x vs 4x MIC).
        # NOTE: the ratio is only defined when BOTH 4 h responses are net kill
        # (> 0.05 log10). Bacteriostatic agents (macrolides/lincosamides) are
        # still at net growth or ~zero net change at 4 h, so the ratio would be
        # negative or divide by ~0; a sentinel of exactly 1.00 ("no measurable
        # bactericidal acceleration") is written instead. A value of exactly
        # 1.00 in EarlyKill_Ratio_16_4 therefore denotes "not applicable",
        # NOT a measured 1-fold acceleration.
        kill_4h_4x = tk_4h_vals[4.0]
        kill_4h_16x = tk_4h_vals[16.0]
        early_kill_ratio = (
            kill_4h_16x / kill_4h_4x if (kill_4h_4x > 0.05 and kill_4h_16x > 0.05) else 1.0
        )

        # --------------------------------------------------------------------
        # 2. Clinical-dose 72 h simulations (q6h, q12h, q24h)
        # --------------------------------------------------------------------
        clin_lr: Dict[str, float] = {}
        clin_pk: Dict[str, Dict[str, float]] = {}
        for reg_name, tau in (("q6h", 6.0), ("q12h", 12.0), ("q24h", 24.0)):
            dose = daily_dose * (tau / 24.0)
            prof = pk.build_regimen(dose=dose, tau=tau, t_end=72.0)
            cf_fn = pk.make_cf_callable(prof)
            cf_traj = pk.cf_array(t_clin, prof)
            pd_res = model.simulate(t_eval=t_clin, Cfunc=cf_fn, B0=1e6, events=prof["events"])  # type: ignore[arg-type]
            clin_lr[reg_name] = float(6.0 - pd_res["log10_CFU"][-1])  # type: ignore[index]
            # Steady-state (48-72 h) PK/PD indices at clinical daily dose
            clin_pk[reg_name] = pk.compute_pk_indices(prof, mic=mic, t_start=48.0, t_end=72.0)
            traj_store[f"{drug_name}__cf_{reg_name}"] = cf_traj
            traj_store[f"{drug_name}__logB_{reg_name}"] = np.asarray(pd_res["log10_CFU"], dtype=float)

        # --------------------------------------------------------------------
        # 3. 48-Regimen Dose-Fractionation & Class-Agnostic Hill Model Selection
        # --------------------------------------------------------------------
        df_df, fit_T, fit_A, fit_C, mean_rb, n_inf = evaluate_dose_fractionation(
            pk=pk,
            model_type=d["model_type"],
            pd_params=d["PD"],
            mic=mic,
            daily_dose=daily_dose,
            dose_mults=dose_mults,
            taus=(4.0, 6.0, 12.0, 24.0),
            t_end=24.0,
        )
        df_df.insert(0, "Drug", drug_name)
        df_df.insert(1, "Class", d["class"])
        df_df.insert(2, "Cohort", d["cohort"])
        df_all_chunks.append(df_df)

        scores = compute_class_agnostic_scores(fit_T, fit_A, fit_C, mean_rb)
        concordance = check_concordance(scores["Classification"], d["literature_class"])

        sim_summary_rows.append(
            {
                "Drug": drug_name,
                "Class": d["class"],
                "Model_Type": d["model_type"],
                "Cohort": d["cohort"],
                "MIC_mg_L": mic,
                "Clinical_Daily_Dose_mg": daily_dose,
                "PK_t12_beta_h": round(pk.t12_beta, 2),
                "LogRed_24h_0x": round(tk_24_vals[0.0], 2),
                "LogRed_24h_0.5x": round(tk_24_vals[0.5], 2),
                "LogRed_24h_1x": round(tk_24_vals[1.0], 2),
                "LogRed_24h_4x": round(tk_24_vals[4.0], 2),
                "LogRed_24h_16x": round(tk_24_vals[16.0], 2),
                "EarlyKill_4h_4x": round(kill_4h_4x, 2),
                "EarlyKill_4h_16x": round(kill_4h_16x, 2),
                "EarlyKill_Ratio_16_4": round(early_kill_ratio, 2),
                "Clin_LogRed_72h_q6h": round(clin_lr["q6h"], 2),
                "Clin_LogRed_72h_q12h": round(clin_lr["q12h"], 2),
                "Clin_LogRed_72h_q24h": round(clin_lr["q24h"], 2),
                "Informative_RB_q6_q24": round(mean_rb, 2),
                "N_Informative_Doses": n_inf,
                "Clin_fCmax_q6h_mg_L": round(clin_pk["q6h"]["fCmax"], 2),
                "Clin_fCmax_q24h_mg_L": round(clin_pk["q24h"]["fCmax"], 2),
                "Clin_fCmax_MIC_q6h": round(clin_pk["q6h"]["fCmax_MIC"], 1),
                "Clin_fCmax_MIC_q24h": round(clin_pk["q24h"]["fCmax_MIC"], 1),
                "Clin_fT_MIC_q6h_pct": round(clin_pk["q6h"]["pct_fT_above_MIC"], 1),
                "Clin_fT_MIC_q12h_pct": round(clin_pk["q12h"]["pct_fT_above_MIC"], 1),
                "Clin_fT_MIC_q24h_pct": round(clin_pk["q24h"]["pct_fT_above_MIC"], 1),
                "Clin_fAUC_MIC_ss": round(clin_pk["q24h"]["fAUC_MIC"], 1),
            }
        )

        score_rows.append(
            {
                "Drug": drug_name,
                "Class": d["class"],
                "Model_Type": d["model_type"],
                "Cohort": d["cohort"],
                "R2_fT_MIC": round(fit_T["R2"], 4),
                "R2_fAUC_MIC": round(fit_A["R2"], 4),
                "R2_fCmax_MIC": round(fit_C["R2"], 4),
                "RMSE_fT_MIC": round(fit_T["RMSE"], 3),
                "RMSE_fAUC_MIC": round(fit_A["RMSE"], 3),
                "RMSE_fCmax_MIC": round(fit_C["RMSE"], 3),
                "AICc_fT_MIC": round(fit_T["AICc"], 2),
                "AICc_fAUC_MIC": round(fit_A["AICc"], 2),
                "AICc_fCmax_MIC": round(fit_C["AICc"], 2),
                "w_AICc_fT": scores["w_AICc_fT"],
                "w_AICc_fAUC": scores["w_AICc_fAUC"],
                "w_AICc_fCmax": scores["w_AICc_fCmax"],
                "Informative_RB_q6_q24": round(mean_rb, 2),
                "TDS": scores["TDS"],
                "EDS": scores["EDS"],
                "CDS": scores["CDS"],
                "Hybrid_Index": scores["Hybrid_Index"],
                "Dominant_Index": scores["Dominant_Index"],
                "Classification": scores["Classification"],
                "Literature_Class": d["literature_class"],
                "Concordance": concordance,
            }
        )

        print(
            f"  [{d['cohort']:10s}] {drug_name:24s} | "
            f"R2(T/A/C)={fit_T['R2']:.3f}/{fit_A['R2']:.3f}/{fit_C['R2']:.3f} | "
            f"RB={mean_rb:+5.2f} | TDS/EDS/CDS={scores['TDS']:4.1f}/{scores['EDS']:4.1f}/{scores['CDS']:4.1f} | "
            f"{scores['Classification']} [{concordance}]"
        )

    sim_df = pd.DataFrame(sim_summary_rows)
    scores_df = pd.DataFrame(score_rows)
    df_all = pd.concat(df_all_chunks, ignore_index=True)

    print("\nRunning mechanistic parameter perturbation sensitivity analysis (36 parameter sweeps)...")
    sens_df = run_mechanistic_sensitivity_analysis(dose_mults)

    # Save all canonical output artifacts
    sim_df.to_csv("mechanistic_simulation_results.csv", index=False)
    scores_df.to_csv("mechanistic_qsp_scores.csv", index=False)
    df_all.to_csv("dose_fractionation_results.csv", index=False)
    sens_df.to_csv("sensitivity_analysis_results.csv", index=False)
    np.savez_compressed("clinical_trajectories.npz", **traj_store)

    prim = scores_df[scores_df["Cohort"] == "primary"]
    val = scores_df[scores_df["Cohort"] == "validation"]
    p_acc = int((prim["Concordance"] == "Full").sum())
    v_acc = int((val["Concordance"] == "Full").sum())

    print("\n" + "=" * 92)
    print(f"WORKFLOW COMPLETE in {time.time() - t0_wall:.1f}s")
    print(f"  Primary Cohort Concordance:             {p_acc}/{len(prim)} ({100*p_acc/len(prim):.0f}%)")
    print(f"  Additional Agent Concordance: {v_acc}/{len(val)} ({100*v_acc/len(val):.0f}%)")
    print("  Saved: mechanistic_simulation_results.csv, mechanistic_qsp_scores.csv,")
    print("         dose_fractionation_results.csv, sensitivity_analysis_results.csv,")
    print("         clinical_trajectories.npz")
    print("=" * 92)


if __name__ == "__main__":
    main()
