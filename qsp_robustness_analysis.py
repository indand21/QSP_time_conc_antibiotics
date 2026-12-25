# -*- coding: utf-8 -*-
"""
Robustness & Causal-Attribution Analyses for the Class-Agnostic QSP Framework
=============================================================================

This module supplies two pre-specified confirmatory analyses that address the
two principal methodological vulnerabilities of the primary 48-regimen workflow:

1. `analyze_regimen_benefit_robustness`
   The primary Regimen Benefit statistic (RB_q6-q24) is averaged over daily dose
   levels retained by the filter

       max(E_q6, E_q24) > FLOOR  AND  min(E_q6, E_q24) < CEILING

   i.e. a dose level is retained when AT LEAST ONE of the two regimens is
   unsaturated. Because the simulation is bounded below by complete regrowth
   (E ~ -3.0) and above by the extinction limit B = 1 CFU/mL (E = +6.0), a dose
   level at which exactly one regimen is saturated contributes a one-sided
   CENSORED difference, which inflates |RB|. On the 12-dose primary grid, the
   retained window also narrows to 1-3 dose levels for sharply regimen-dependent
   agents.

   This analysis recomputes RB across FIVE pre-specified definitions spanning
   both filter stringency and dose-grid resolution, verifying that the emergent
   pharmacodynamic CATEGORY is invariant across all 14 drugs:
     - 'any'          : 12-dose primary filter (>= 1 regimen unsaturated)
     - 'both'         : 12-dose strict filter (BOTH regimens unsaturated)
     - 'both_median'  : 12-dose strict filter summarized by median
     - 'dense60_any'  : converged 60-dose grid, primary filter (>= 1 unsaturated)
     - 'dense60_both' : converged 60-dose grid, strict filter (BOTH unsaturated)
   It also reports the threshold-free continuous integrated regimen benefit
   Area_q6_q24 = integral[ (E_q6 - E_q24) d(log10 D) ] over the 60-dose grid.

2. `analyze_aminoglycoside_factorial`
   Crosses EDP-II uptake amplification (alpha) and reversible adaptive
   resistance (gamma_AR) in a 2x2 factorial across ALL THREE aminoglycosides
   (Gentamicin, Amikacin, Tobramycin) on both the primary 12-dose grid and the
   converged 60-dose grid (eliminating coarse-grid discretization noise that
   occurs when n_inf = 2-3). Decomposes RB_any, RB_both, continuous Area_q6_q24,
   and horizontal potency shift (dlog10_ED50) into simple single-mechanism
   effects (from the double-knockout cell) plus an explicit interaction term.

Outputs:
  - regimen_benefit_robustness.csv
  - aminoglycoside_factorial_interaction.csv
  - aminoglycoside_factorial_decomposition.csv
"""

from __future__ import annotations

from typing import Any, Dict, List, Tuple
import numpy as np
import pandas as pd

from antibiotic_mechanistic_pd import TwoCompartmentPK, create_pd_model
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS
from run_antibiotic_qsp_workflow import (
    compute_class_agnostic_scores,
    evaluate_dose_fractionation,
    fit_hill_model,
)

# Saturation limits of the bounded simulation (must match the primary workflow)
RB_FLOOR = -2.85   # complete-regrowth floor (drug-free control reaches -3.00)
RB_CEILING = 5.75  # complete-eradication ceiling (extinction at B = 1 CFU/mL -> +6.00)

DOSE_MULTS_12 = np.geomspace(0.02, 4.0, 12)
DOSE_MULTS_60 = np.geomspace(0.02, 4.0, 60)
AMINOGLYCOSIDES = ("Gentamicin", "Amikacin", "Tobramycin")


def broad_category(label: str) -> str:
    """Collapse a classification label onto its broad pharmacodynamic category."""
    low = label.lower()
    for stem, canonical in (
        ("time-dependent", "Time-Dependent"),
        ("concentration-dependent", "Concentration-Dependent"),
        ("exposure-dependent", "Exposure-Dependent"),
    ):
        if low.startswith(stem):
            return canonical
    return label


def _simulate_q6_q24_grid(
    pk: TwoCompartmentPK,
    model_type: str,
    pd_params: Dict[str, float],
    daily_dose: float,
    dose_mults: np.ndarray,
    t_end: float = 24.0,
    B0: float = 1e6,
) -> Dict[str, Any]:
    """Simulate paired q6h and q24h 24-hour responses across an arbitrary dose grid."""
    model = create_pd_model(model_type, pd_params)
    doses = daily_dose * dose_mults
    e6 = np.empty(len(doses), dtype=float)
    e24 = np.empty(len(doses), dtype=float)
    log10_b0 = float(np.log10(B0))

    for i, d_day in enumerate(doses):
        for tau, arr in ((6.0, e6), (24.0, e24)):
            prof = pk.build_regimen(dose=float(d_day) * (tau / 24.0), tau=tau, t_end=t_end)
            res = model.simulate(
                t_eval=None,
                Cfunc=pk.make_cf_callable(prof),
                B0=B0,
                events=prof["events"],  # type: ignore[arg-type]
            )
            arr[i] = log10_b0 - float(res["log10_CFU"][-1])  # type: ignore[index]

    diff = e6 - e24
    mask_any = (np.maximum(e6, e24) > RB_FLOOR) & (np.minimum(e6, e24) < RB_CEILING)
    mask_both = (e6 > RB_FLOOR) & (e24 > RB_FLOOR) & (e6 < RB_CEILING) & (e24 < RB_CEILING)

    x_log = np.log10(doses)
    area = float(np.trapezoid(diff, x_log))

    def _find_crossing(arr: np.ndarray, target: float) -> float:
        idx = np.where(np.diff(np.sign(arr - target)) != 0)[0]
        if len(idx) == 0:
            return float("nan")
        j = int(idx[0])
        denom = arr[j + 1] - arr[j]
        frac = (target - arr[j]) / denom if abs(denom) > 1e-12 else 0.5
        return float(x_log[j] + frac * (x_log[j + 1] - x_log[j]))

    # Midpoint of [-3, +6] log10 response is +1.5 log10 (ED50); stasis is 0.0 log10
    ed50_q6 = _find_crossing(e6, 1.5)
    ed50_q24 = _find_crossing(e24, 1.5)
    dlog_ed50 = float(ed50_q24 - ed50_q6) if np.isfinite(ed50_q6) and np.isfinite(ed50_q24) else float("nan")

    return {
        "n_any": int(mask_any.sum()),
        "rb_any": float(np.mean(diff[mask_any])) if mask_any.any() else 0.0,
        "n_both": int(mask_both.sum()),
        "rb_both": float(np.mean(diff[mask_both])) if mask_both.any() else 0.0,
        "rb_both_median": float(np.median(diff[mask_both])) if mask_both.any() else 0.0,
        "n_censored": int(np.sum(mask_any & ~mask_both)),
        "area_q6_q24": area,
        "dlog10_ed50": dlog_ed50,
    }


def analyze_regimen_benefit_robustness(
    frac_csv: str = "dose_fractionation_results.csv",
) -> pd.DataFrame:
    """
    Recompute RB and emergent category across 12-dose filter variants AND a
    converged 60-dose grid (primary, strict, and continuous integrated area)
    for all 14 antibiotics.
    """
    df = pd.read_csv(frac_csv)
    rows: List[Dict[str, Any]] = []

    for drug_name, d in ALL_DRUGS.items():
        sub = df[df["Drug"] == drug_name]
        if sub.empty:
            raise ValueError(f"No dose-fractionation rows found for {drug_name} in {frac_csv}.")

        y = sub["Log_Reduction_24h"].values
        fit_T = fit_hill_model(sub["pct_fT_above_MIC"].values, y)
        fit_A = fit_hill_model(sub["fAUC_MIC"].values, y)
        fit_C = fit_hill_model(sub["fCmax_MIC"].values, y)

        pivot = sub[sub["Tau_h"].isin([6.0, 24.0])].pivot_table(
            index="Dose_Mult", columns="Tau_h", values="Log_Reduction_24h"
        )
        e6 = pivot[6.0].values
        e24 = pivot[24.0].values
        rb_all = e6 - e24

        mask_any = (np.maximum(e6, e24) > RB_FLOOR) & (np.minimum(e6, e24) < RB_CEILING)
        mask_both = (
            (e6 > RB_FLOOR) & (e24 > RB_FLOOR) & (e6 < RB_CEILING) & (e24 < RB_CEILING)
        )
        n_censored = int(np.sum(mask_any & ~mask_both))

        # Converged 60-dose paired q6h/q24h simulation
        pk = TwoCompartmentPK(**d["PK"])
        dense = _simulate_q6_q24_grid(
            pk=pk,
            model_type=d["model_type"],
            pd_params=d["PD"],
            daily_dose=float(d["daily_dose"]),
            dose_mults=DOSE_MULTS_60,
        )

        row: Dict[str, Any] = {
            "Drug": drug_name,
            "Class": d["class"],
            "Cohort": d["cohort"],
            "Literature_Category": broad_category(d["literature_class"]),
            "N_Dose_Levels": int(len(rb_all)),
            "N_Censored_Dose_Levels": n_censored,
        }

        for tag, mask, stat in (
            ("any", mask_any, "mean"),
            ("both", mask_both, "mean"),
            ("both_median", mask_both, "median"),
        ):
            vals = rb_all[mask]
            rb = 0.0 if len(vals) == 0 else (float(np.mean(vals)) if stat == "mean" else float(np.median(vals)))
            sc = compute_class_agnostic_scores(fit_T, fit_A, fit_C, rb)
            row[f"N_Informative_{tag}"] = int(mask.sum())
            row[f"RB_{tag}"] = round(rb, 3)
            row[f"TDS_{tag}"] = sc["TDS"]
            row[f"EDS_{tag}"] = sc["EDS"]
            row[f"CDS_{tag}"] = sc["CDS"]
            row[f"Category_{tag}"] = broad_category(sc["Classification"])

        # Add converged 60-dose metrics & emergent category
        for tag, n_val, rb_val in (
            ("dense60_any", dense["n_any"], dense["rb_any"]),
            ("dense60_both", dense["n_both"], dense["rb_both"]),
        ):
            sc = compute_class_agnostic_scores(fit_T, fit_A, fit_C, rb_val)
            row[f"N_Informative_{tag}"] = int(n_val)
            row[f"RB_{tag}"] = round(float(rb_val), 3)
            row[f"TDS_{tag}"] = sc["TDS"]
            row[f"EDS_{tag}"] = sc["EDS"]
            row[f"CDS_{tag}"] = sc["CDS"]
            row[f"Category_{tag}"] = broad_category(sc["Classification"])

        row["Area_q6_q24_dense60"] = round(float(dense["area_q6_q24"]), 3)

        cats = [
            row["Category_any"],
            row["Category_both"],
            row["Category_both_median"],
            row["Category_dense60_any"],
            row["Category_dense60_both"],
        ]
        row["Category_Invariant"] = bool(len(set(cats)) == 1)
        row["Concordant_All_Definitions"] = bool(
            row["Category_Invariant"] and row["Category_any"] == row["Literature_Category"]
        )
        rows.append(row)

    return pd.DataFrame(rows)


def _classify_interaction(interaction: float, additive: float) -> Tuple[float, str]:
    """Classify factorial interaction relative to the additive prediction."""
    rel_pct = 100.0 * abs(interaction) / max(abs(additive), 1e-12)
    if rel_pct < 10.0:
        verdict = "approximately additive"
    elif (interaction < 0 and additive < 0) or (interaction > 0 and additive > 0):
        verdict = "modestly super-additive" if rel_pct < 40.0 else "strongly super-additive"
    else:
        verdict = "sub-additive"
    return rel_pct, verdict


def analyze_aminoglycoside_factorial(
    drugs: Tuple[str, ...] = AMINOGLYCOSIDES,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    2x2 factorial decomposition of EDP-II amplification (alpha) and adaptive
    resistance (gamma_AR) across all three aminoglycosides on both the primary
    12-dose grid and the converged 60-dose grid.

    Returns
    -------
    cell_df : DataFrame
        Per-cell simulation outputs (clean schema, zero overloaded summary rows).
    decomp_df : DataFrame
        Explicit effect decomposition for each drug, grid resolution, and metric
        (RB_any, RB_both, continuous Area_q6_q24, and dlog10_ED50).
    """
    cell_rows: List[Dict[str, Any]] = []
    decomp_rows: List[Dict[str, Any]] = []

    for drug_name in drugs:
        d = ALL_DRUGS[drug_name]
        if d["model_type"] != "aminoglycoside":
            raise ValueError(f"{drug_name} is not an aminoglycoside-model drug.")

        pk = TwoCompartmentPK(**d["PK"])
        alpha_on = float(d["PD"]["alpha"])
        gamma_on = float(d["PD"]["gamma_ar"])

        store: Dict[int, Dict[str, Dict[str, float]]] = {12: {}, 60: {}}

        for label, alpha, gamma in (
            ("neither", 0.0, 0.0),
            ("alpha_only", alpha_on, 0.0),
            ("gamma_AR_only", 0.0, gamma_on),
            ("both", alpha_on, gamma_on),
        ):
            pd_mod = dict(d["PD"])
            pd_mod["alpha"] = alpha
            pd_mod["gamma_ar"] = gamma

            # 12-dose full 48-regimen dose-fractionation matrix (provides Hill R^2 & primary RB)
            df_12, fit_T, fit_A, fit_C, mean_rb_12, n_inf_12 = evaluate_dose_fractionation(
                pk=pk,
                model_type=d["model_type"],
                pd_params=pd_mod,
                mic=float(d["MIC"]),
                daily_dose=float(d["daily_dose"]),
                dose_mults=DOSE_MULTS_12,
            )
            piv = df_12[df_12["Tau_h"].isin([6.0, 24.0])].pivot_table(
                index="Dose_Mult", columns="Tau_h", values="Log_Reduction_24h"
            )
            e6_12, e24_12 = piv[6.0].values, piv[24.0].values
            diff_12 = e6_12 - e24_12
            m_both_12 = (e6_12 > RB_FLOOR) & (e24_12 > RB_FLOOR) & (e6_12 < RB_CEILING) & (e24_12 < RB_CEILING)
            rb_both_12 = float(np.mean(diff_12[m_both_12])) if m_both_12.any() else 0.0
            area_12 = float(np.trapezoid(diff_12, np.log10(float(d["daily_dose"]) * DOSE_MULTS_12)))
            sc_12 = compute_class_agnostic_scores(fit_T, fit_A, fit_C, mean_rb_12)

            store[12][label] = {
                "RB_any": mean_rb_12,
                "RB_both": rb_both_12,
                "Area_q6_q24": area_12,
            }
            cell_rows.append(
                {
                    "Drug": drug_name,
                    "Grid_Doses": 12,
                    "Cell": label,
                    "alpha": alpha,
                    "gamma_AR": gamma,
                    "N_Inf_Any": int(n_inf_12),
                    "RB_Any": round(mean_rb_12, 3),
                    "N_Inf_Both": int(m_both_12.sum()),
                    "RB_Both": round(rb_both_12, 3),
                    "Area_q6_q24": round(area_12, 3),
                    "dlog10_ED50": np.nan,
                    "R2_fT_MIC": round(fit_T["R2"], 4),
                    "R2_fAUC_MIC": round(fit_A["R2"], 4),
                    "R2_fCmax_MIC": round(fit_C["R2"], 4),
                    "TDS": sc_12["TDS"],
                    "EDS": sc_12["EDS"],
                    "CDS": sc_12["CDS"],
                    "Category": broad_category(sc_12["Classification"]),
                }
            )

            # Converged 60-dose grid (eliminates coarse-grid discretization jumps)
            d60 = _simulate_q6_q24_grid(
                pk=pk,
                model_type=d["model_type"],
                pd_params=pd_mod,
                daily_dose=float(d["daily_dose"]),
                dose_mults=DOSE_MULTS_60,
            )
            sc_60 = compute_class_agnostic_scores(fit_T, fit_A, fit_C, d60["rb_any"])
            store[60][label] = {
                "RB_any": d60["rb_any"],
                "RB_both": d60["rb_both"],
                "Area_q6_q24": d60["area_q6_q24"],
                "dlog10_ED50": d60["dlog10_ed50"],
            }
            cell_rows.append(
                {
                    "Drug": drug_name,
                    "Grid_Doses": 60,
                    "Cell": label,
                    "alpha": alpha,
                    "gamma_AR": gamma,
                    "N_Inf_Any": d60["n_any"],
                    "RB_Any": round(d60["rb_any"], 3),
                    "N_Inf_Both": d60["n_both"],
                    "RB_Both": round(d60["rb_both"], 3),
                    "Area_q6_q24": round(d60["area_q6_q24"], 3),
                    "dlog10_ED50": round(d60["dlog10_ed50"], 4) if np.isfinite(d60["dlog10_ed50"]) else np.nan,
                    "R2_fT_MIC": round(fit_T["R2"], 4),
                    "R2_fAUC_MIC": round(fit_A["R2"], 4),
                    "R2_fCmax_MIC": round(fit_C["R2"], 4),
                    "TDS": sc_60["TDS"],
                    "EDS": sc_60["EDS"],
                    "CDS": sc_60["CDS"],
                    "Category": broad_category(sc_60["Classification"]),
                }
            )

        # Clean effect decomposition rows (simple effects from double-knockout + interaction)
        for grid_n, metrics in ((60, ("RB_any", "RB_both", "Area_q6_q24", "dlog10_ED50")), (12, ("RB_any", "RB_both"))):
            gcells = store[grid_n]
            for metric in metrics:
                base = gcells["neither"][metric]
                va = gcells["alpha_only"][metric]
                vg = gcells["gamma_AR_only"][metric]
                vb = gcells["both"][metric]
                eff_a = va - base
                eff_g = vg - base
                obs = vb - base
                add = eff_a + eff_g
                inter = obs - add
                rel_pct, verdict = _classify_interaction(inter, add)
                # Conventional averaged factorial main effects
                main_a = 0.5 * ((va - base) + (vb - vg))
                main_g = 0.5 * ((vg - base) + (vb - va))
                decomp_rows.append(
                    {
                        "Drug": drug_name,
                        "Grid_Doses": grid_n,
                        "Metric": metric,
                        "Neither": round(base, 4),
                        "Alpha_Only": round(va, 4),
                        "Gamma_Only": round(vg, 4),
                        "Both": round(vb, 4),
                        "Simple_Eff_Alpha": round(eff_a, 4),
                        "Simple_Eff_Gamma": round(eff_g, 4),
                        "Main_Eff_Alpha": round(main_a, 4),
                        "Main_Eff_Gamma": round(main_g, 4),
                        "Additive_Pred": round(add, 4),
                        "Observed_Combined": round(obs, 4),
                        "Interaction": round(inter, 4),
                        "Interaction_Pct_Additive": round(rel_pct, 1),
                        "Verdict": verdict,
                    }
                )

    return pd.DataFrame(cell_rows), pd.DataFrame(decomp_rows)


def main() -> None:
    print("=" * 96)
    print("QSP ROBUSTNESS & CONVERGED CAUSAL-ATTRIBUTION ANALYSES (12-DOSE + 60-DOSE)")
    print("=" * 96)

    rob = analyze_regimen_benefit_robustness()
    rob.to_csv("regimen_benefit_robustness.csv", index=False)
    print("\n[1] Regimen Benefit robustness across 5 definitions (12-dose & converged 60-dose)")
    print(
        rob[
            [
                "Drug",
                "N_Informative_any",
                "RB_any",
                "N_Informative_both",
                "RB_both",
                "N_Informative_dense60_both",
                "RB_dense60_any",
                "RB_dense60_both",
                "Area_q6_q24_dense60",
                "Category_Invariant",
            ]
        ].to_string(index=False)
    )
    n_inv = int(rob["Category_Invariant"].sum())
    n_con = int(rob["Concordant_All_Definitions"].sum())
    print(f"\n  Category invariant across all 5 RB definitions: {n_inv}/{len(rob)}")
    print(f"  Literature-concordant under all 5 definitions:   {n_con}/{len(rob)}")

    cell_df, decomp_df = analyze_aminoglycoside_factorial()
    cell_df.to_csv("aminoglycoside_factorial_interaction.csv", index=False)
    decomp_df.to_csv("aminoglycoside_factorial_decomposition.csv", index=False)
    print("\n[2] 2x2 Aminoglycoside Factorial (Converged 60-Dose Grid — All 3 Aminoglycosides)")
    sub60 = decomp_df[decomp_df["Grid_Doses"] == 60]
    print(
        sub60[
            [
                "Drug",
                "Metric",
                "Neither",
                "Alpha_Only",
                "Gamma_Only",
                "Both",
                "Simple_Eff_Alpha",
                "Simple_Eff_Gamma",
                "Interaction",
                "Interaction_Pct_Additive",
                "Verdict",
            ]
        ].to_string(index=False)
    )
    print(
        "\n  Saved: regimen_benefit_robustness.csv, "
        "aminoglycoside_factorial_interaction.csv, "
        "aminoglycoside_factorial_decomposition.csv"
    )
    print("=" * 96)


if __name__ == "__main__":
    main()
