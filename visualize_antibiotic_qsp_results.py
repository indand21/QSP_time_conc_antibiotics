"""Generate eight analysis plots from the reference results and model."""

from __future__ import annotations

from pathlib import Path
ROOT = Path(__file__).resolve().parent
OUT = ROOT / "plots"
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns

from antibiotic_mechanistic_refine_parameters import ALL_DRUGS, PRIMARY_DRUGS
from run_antibiotic_qsp_workflow import hill_emax, fit_hill_model

from antibiotic_mechanistic_pd import TwoCompartmentPK, create_pd_model
sns.set_style("whitegrid")
plt.rcParams.update(
    {
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
    }
)
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False,
                     "grid.alpha": 0.25, "axes.axisbelow": True})


def save(fig, number):
    folder = OUT / ("supplementary" if str(number).startswith("S") else "figures")
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"Figure{number}.png"
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    print(f"Saved {path.name}", flush=True)


def load_artifacts():
    sim_df = pd.read_csv(ROOT / "mechanistic_simulation_results.csv")
    scores_df = pd.read_csv(ROOT / "mechanistic_qsp_scores.csv")
    df_frac = pd.read_csv(ROOT / "dose_fractionation_results.csv")
    sens_df = pd.read_csv(ROOT / "sensitivity_analysis_results.csv")
    rob_df = pd.read_csv(ROOT / "regimen_benefit_robustness.csv")
    fact_df = pd.read_csv(ROOT / "aminoglycoside_factorial_interaction.csv")
    decomp_df = pd.read_csv(ROOT / "aminoglycoside_factorial_decomposition.csv")
    traj = np.load(ROOT / "clinical_trajectories.npz", allow_pickle=False)
    return sim_df, scores_df, df_frac, sens_df, rob_df, fact_df, decomp_df, traj


def plot_figure1_pk_profiles(sim_df: pd.DataFrame, traj) -> None:
    prim_names = list(PRIMARY_DRUGS.keys())
    t_clin = traj["t_clin"]
    fig, axes = plt.subplots(5, 2, figsize=(11.7, 14.3))
    fig.suptitle("Figure 1. Simulated unbound plasma concentrations over 72 h", fontsize=15, fontweight="bold")
    axes = axes.flatten()

    for idx, drug_name in enumerate(prim_names):
        ax = axes[idx]
        d = PRIMARY_DRUGS[drug_name]
        # Display the piperacillin component of the combination only.
        mic = d["MIC"]
        daily_dose = d["daily_dose"]
        row = sim_df[sim_df["Drug"] == drug_name].iloc[0]
        assert row["Clinical_Daily_Dose_mg"] == daily_dose and row["MIC_mg_L"] == mic
        cf_q6 = traj[f"{drug_name}__cf_q6h"]
        cf_q12 = traj[f"{drug_name}__cf_q12h"]
        cf_q24 = traj[f"{drug_name}__cf_q24h"]
        ax.plot(t_clin, cf_q6, color="#1f77b4", lw=1.6, label="q6h")
        ax.plot(t_clin, cf_q12, color="#2ca02c", lw=1.5, linestyle="-.", label="q12h")
        ax.plot(t_clin, cf_q24, color="#ff7f0e", lw=1.5, label="q24h")
        ax.axhline(mic, color="#d62728", linestyle="--", lw=1.2, label="MIC")
        name = "Piperacillin (with tazobactam)" if drug_name.startswith("Piperacillin") else drug_name
        ax.set_title(f"{name} ({daily_dose:g} mg/day)", fontsize=11.2, fontweight="bold", pad=20)
        ax.text(0.5, 1.04, f"t½ = {row['PK_t12_beta_h']:.2f} h     fᵤ = {d['PK']['fu']:.2f}     MIC = {mic:g} mg/L",
                fontsize=10, ha="center", transform=ax.transAxes)
        ax.set_ylabel("Unbound drug (mg/L)", fontsize=10)
        ax.set_xlim(0, 72)
        ax.set_xticks(np.arange(0,73,12))
        if idx >= 8:
            ax.set_xlabel("Time (h)")
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.24)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(.5,.962), fontsize=11)
    fig.tight_layout(rect=[0,0,1,.938], h_pad=1.3)
    save(fig, 1)


def plot_figure2_scores(scores_df: pd.DataFrame) -> None:
    # Preserve the order within each set used in the submitted graphics.
    order_prim = scores_df[scores_df["Cohort"] == "primary"].sort_values(["TDS", "EDS"], ascending=[False, False])
    order_val = scores_df[scores_df["Cohort"] == "validation"].sort_values(["TDS", "EDS"], ascending=[False, False])
    df = pd.concat([order_prim, order_val], ignore_index=True)

    labels = [f"{r['Drug']}*" if r["Cohort"] == "validation" else r["Drug"] for _, r in df.iterrows()]
    x = np.arange(len(df))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15, 10.5), sharex=True)
    fig.suptitle(
        "Figure 2. Hill model fits and composite pharmacodynamic scores",
        fontsize=14,
        fontweight="bold",
        y=0.98,
    )

    # Panel A: Hill Emax R^2 across %fT>MIC, fAUC/MIC, fCmax/MIC
    w = 0.26
    ax1.bar(x - w, df["R2_fT_MIC"], w, label="%fT>MIC", color="#2ca02c", edgecolor="black", lw=0.5, alpha=0.88)
    ax1.bar(x, df["R2_fAUC_MIC"], w, label="fAUC/MIC", color="#1f77b4", edgecolor="black", lw=0.5, alpha=0.88)
    ax1.bar(x + w, df["R2_fCmax_MIC"], w, label="fCmax/MIC", color="#d62728", edgecolor="black", lw=0.5, alpha=0.88)
    ax1.axvline(len(order_prim) - 0.5, color="black", linestyle="--", lw=1.2, alpha=0.7)
    ax1.text(len(order_prim) / 2 - 0.5, 1.04, "Primary agents (n = 10)", ha="center", fontweight="bold", fontsize=10)
    ax1.text(len(order_prim) + len(order_val) / 2 - 0.5, 1.04, "Additional agents (n = 4)*", ha="center", fontweight="bold", fontsize=10)
    ax1.set_ylabel("Hill fit R² (48 regimens)", fontweight="bold")
    ax1.set_ylim(0, 1.13)
    ax1.set_yticks(np.arange(0,1.01,.2))
    ax1.set_title("A. Fit of each exposure index", fontweight="bold", loc="left")
    ax1.legend(loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=3, fontsize=9.5, frameon=False)
    ax1.grid(False, axis="x")
    ax1.grid(True, alpha=0.3, axis="y")

    # Panel B: 3-Axis QSP Simplex Scores (TDS, EDS, CDS summing to 100) + Hybrid Index (HI)
    b1 = ax2.bar(x, df["TDS"], width=0.58, label="TDS (Time-Dependence)", color="#2ca02c", edgecolor="black", lw=0.5, alpha=0.85)
    b2 = ax2.bar(x, df["EDS"], width=0.58, bottom=df["TDS"], label="EDS (Exposure/AUC-Dependence)", color="#1f77b4", edgecolor="black", lw=0.5, alpha=0.85)
    b3 = ax2.bar(x, df["CDS"], width=0.58, bottom=df["TDS"] + df["EDS"], label="CDS (Concentration-Dependence)", color="#d62728", edgecolor="black", lw=0.5, alpha=0.85)
    ax2.axvline(len(order_prim) - 0.5, color="black", linestyle="--", lw=1.2, alpha=0.7)

    for i, row in df.iterrows():
        ax2.text(i, 102.0, f"HI={row['Hybrid_Index']:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        if row["TDS"] >= 12:
            ax2.text(i, row["TDS"] / 2, f"{row['TDS']:.1f}", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        if row["EDS"] >= 12:
            ax2.text(i, row["TDS"] + row["EDS"] / 2, f"{row['EDS']:.1f}", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        if row["CDS"] >= 12:
            ax2.text(i, row["TDS"] + row["EDS"] + row["CDS"] / 2, f"{row['CDS']:.1f}", ha="center", va="center", color="white", fontsize=8, fontweight="bold")

    ax2.set_ylabel("Composite score", fontweight="bold")
    ax2.set_xlabel("* Additional agent", fontsize=10, loc="right")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=38, ha="right")
    ax2.set_ylim(0, 114)
    ax2.set_yticks(np.arange(0,101,20))
    ax2.set_title("B. Scores and Hybrid Index (HI)", fontweight="bold", loc="left")
    ax2.legend(loc="lower right", bbox_to_anchor=(1, 1.01), ncol=3, frameon=False)
    ax2.grid(False, axis="x")
    ax2.grid(True, alpha=0.3, axis="y")
    fig.tight_layout(rect=[0,0,1,.955], h_pad=1.5)
    save(fig, 2)


def plot_figure3_dose_fractionation(df_frac: pd.DataFrame, scores_df: pd.DataFrame) -> None:
    rep_drugs = ["Piperacillin-Tazobactam", "Gentamicin", "Ciprofloxacin", "Vancomycin"]
    tau_styles = {
        4.0: ("o", "#1f77b4", "q4h"),
        6.0: ("s", "#2ca02c", "q6h"),
        12.0: ("^", "#ff7f0e", "q12h"),
        24.0: ("D", "#d62728", "q24h"),
    }
    indices = [
        ("pct_fT_above_MIC", "Time above MIC (%)", False, "R2_fT_MIC"),
        ("fAUC_MIC", "fAUC₀–₂₄ / MIC (h)", True, "R2_fAUC_MIC"),
        ("fCmax_MIC", "fCmax / MIC", True, "R2_fCmax_MIC"),
    ]

    fig, axes = plt.subplots(len(rep_drugs), 3, figsize=(16, 13.5))
    fig.suptitle(
        "Figure 3. Simulated exposure and 24-hour bacterial reduction across 48 regimens per agent",
        fontsize=14,
        fontweight="bold",
        y=0.99,
    )

    for r_idx, drug_name in enumerate(rep_drugs):
        sub = df_frac[df_frac["Drug"] == drug_name]
        srow = scores_df[scores_df["Drug"] == drug_name].iloc[0]

        for c_idx, (col, xlabel, use_log, r2_col) in enumerate(indices):
            ax = axes[r_idx, c_idx]
            x_all = sub[col].values
            y_all = sub["Log_Reduction_24h"].values
            fit = fit_hill_model(x_all, y_all)
            assert len(sub) == 48 and abs(fit["R2"] - srow[r2_col]) < .000051

            for tau_val, (marker, color, tlabel) in tau_styles.items():
                st = sub[np.isclose(sub["Tau_h"], tau_val)]
                ax.scatter(
                    np.maximum(st[col].values, 1e-2 if use_log else 0.0),
                    st["Log_Reduction_24h"].values,
                    marker=marker,
                    color=color,
                    s=36,
                    alpha=0.82,
                    edgecolor="black",
                    lw=0.4,
                    label=tlabel if (r_idx == 0 and c_idx == 0) else None,
                )

            if use_log:
                x_pos = np.maximum(x_all, 1e-2)
                x_grid = np.geomspace(max(float(np.min(x_pos)), 1e-2), float(np.max(x_pos)), 200)
                ax.set_xscale("log")
            else:
                x_grid = np.linspace(0.0, 100.0, 200)
            y_grid = hill_emax(x_grid, *fit["params"])
            ax.plot(x_grid, y_grid, color="black", lw=1.8, alpha=0.85)

            ax.axhline(0.0, color="gray", linestyle=":", lw=1.0)
            # Use unrounded fit["R2"] directly to avoid double-rounding drift
            # (e.g., Ciprofloxacin 0.997499 -> 0.9975 in CSV -> 0.998 if re-rounded)
            ax.text(
                0.04,
                0.92,
                f"R² = {fit['R2']:.3f}",
                transform=ax.transAxes,
                fontsize=9.5,
                fontweight="bold",
                va="top",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.88, edgecolor="gray"),
            )
            if r_idx == 0:
                ax.set_title(xlabel, fontsize=11, fontweight="bold")
            if r_idx == len(rep_drugs) - 1:
                ax.set_xlabel(xlabel, fontsize=9.5)
            if c_idx == 0:
                ax.set_ylabel(f"{drug_name}\n" + r"24 h reduction ($\log_{10}$)", fontsize=9.5, fontweight="bold")
            ax.set_ylim(-3.5, 6.7)
            ax.grid(True, alpha=0.28)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=4,
               frameon=False, title="Dosing interval", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.925])
    save(fig, 3)


def plot_figure4_regimen_benefit(scores_df: pd.DataFrame) -> None:
    df = scores_df.sort_values("Informative_RB_q6_q24", ascending=True).reset_index(drop=True)
    labels = [f"{r['Drug']}*" if r["Cohort"] == "validation" else r["Drug"] for _, r in df.iterrows()]
    vals = df["Informative_RB_q6_q24"].values

    bar_colors = []
    for v in vals:
        if v > 0.5:
            bar_colors.append("#2ca02c")
        elif v < -0.5:
            bar_colors.append("#d62728")
        else:
            bar_colors.append("#1f77b4")

    fig, ax = plt.subplots(figsize=(12, 7.5))
    fig.suptitle(
        "Figure 4. Simulated 24-hour regimen differences at equal daily doses",
        fontsize=13.5,
        fontweight="bold",
        y=0.97,
    )

    bars = ax.barh(labels, vals, color=bar_colors, edgecolor="black", lw=1.0, alpha=0.88)
    ax.axvline(0.0, color="black", lw=1.3)
    ax.axvspan(-0.5, 0.5, color="#1f77b4", alpha=0.08)

    for bar, v in zip(bars, vals):
        pad = 0.12 if v >= 0 else -0.12
        ha = "left" if v >= 0 else "right"
        ax.text(v + pad, bar.get_y() + bar.get_height() / 2.0, f"{v:+.2f}", ha=ha, va="center", fontsize=9.5, fontweight="bold")

    ax.set_xlabel(r"Mean difference in $\log_{10}$ reduction (q6h − q24h)", fontweight="bold")
    ax.set_ylabel("Antibiotic (* additional agent)", fontweight="bold")
    ax.set_xlim(min(vals) - 1.0, max(vals) + 1.0)
    ax.grid(True, alpha=0.3, axis="x")
    ax.grid(False, axis="y")
    legend_elements = [
        Patch(facecolor="#2ca02c", edgecolor="black", label="Larger reduction with q6h (RB > +0.5)"),
        Patch(facecolor="#1f77b4", edgecolor="black", label="Within the threshold band (|RB| ≤ 0.5)"),
        Patch(facecolor="#d62728", edgecolor="black", label="Larger reduction with q24h (RB < −0.5)"),
    ]
    ax.legend(handles=legend_elements, loc="lower right", fontsize=9, framealpha=0.94)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save(fig, 4)


def plot_figureS1_mic_calibration(sim_df: pd.DataFrame) -> None:
    mults = [0.0, 0.5, 1.0, 4.0, 16.0]
    cols = ["LogRed_24h_0x", "LogRed_24h_0.5x", "LogRed_24h_1x", "LogRed_24h_4x", "LogRed_24h_16x"]
    x_pos = np.arange(len(mults))
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.8), sharey=True)
    axes = axes.flatten()
    fig.suptitle("Figure S1. Net bacterial reduction after 24 h at a constant unbound concentration",
                 fontsize=14, fontweight="bold")
    class_panels = [
        ("betalactam", "Beta-Lactams (n = 4)"),
        ("aminoglycoside", "Aminoglycosides (n = 3)"),
        ("macrolide", "Macrolides / Lincosamide (n = 3)"),
        ("fluoroquinolone", "Fluoroquinolones (n = 3)"),
        ("vancomycin", "Glycopeptide (n = 1)"),
    ]
    markers = ["o", "s", "^", "D"]

    for idx, (mtype, title) in enumerate(class_panels):
        ax = axes[idx]
        sub = sim_df[sim_df["Model_Type"] == mtype]
        for j, (_, row) in enumerate(sub.iterrows()):
            y = [float(row[c]) for c in cols]
            lbl = f"{row['Drug']}*" if row["Cohort"] == "validation" else row["Drug"]
            ax.plot(x_pos, y, marker=markers[j % len(markers)], lw=2.0, markersize=6, label=lbl)

        ax.axhline(0.0, color="black", linestyle="--", lw=1.0, alpha=0.7)
        ax.axvline(2, color="red", linestyle=":", lw=1.2, alpha=0.8)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(["0", "0.5", "1", "4", "16"])
        ax.set_xlabel("Unbound concentration (× MIC)")
        ax.set_title(title, fontweight="bold", fontsize=11)
        if idx in (0,3):
            ax.set_ylabel(r"24 h reduction ($\log_{10}$)", fontweight="bold")
        ax.set_ylim(-3.5, 6.6)
        ax.grid(True, alpha=0.3)
        ax.legend(loc="lower right", fontsize=9, framealpha=0.96)
    axes[-1].axis("off")
    axes[-1].text(0.05, .74, "Reading the panels", fontsize=13, fontweight="bold", transform=axes[-1].transAxes)
    axes[-1].text(0.05, .61, "The red dotted line marks 1 × MIC.\nThe dashed line marks no net change.\n"
                  "Negative values indicate net growth.\nThe model caps reduction at 6 log₁₀.\n\n"
                  "* Additional agent", fontsize=11, va="top", linespacing=1.5, transform=axes[-1].transAxes)
    fig.tight_layout(rect=[0, 0, 1, .946], h_pad=1.55)
    save(fig, "S1")


def plot_figureS2_time_kill() -> None:
    # The selected fractional-dose trajectories are not stored in the NPZ file.
    reps = [
        ("Piperacillin-Tazobactam", 0.20, "Beta-Lactam (20% of reference dose)"),
        ("Gentamicin", 0.25, "Aminoglycoside (25% of reference dose)"),
        ("Azithromycin", 0.50, "Macrolide (50% of reference dose)"),
        ("Ciprofloxacin", 0.20, "Fluoroquinolone (20% of reference dose)"),
        ("Vancomycin", 0.50, "Glycopeptide (50% of reference dose)"),
    ]
    t_eval = np.linspace(0.0, 72.0, 361)
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.8), sharey=True)
    axes = axes.flatten()
    fig.suptitle("Figure S2. Simulated bacterial density over 72 h at fractions of the reference daily dose",
                 fontsize=14, fontweight="bold")
    for idx, (drug_name, dm, title) in enumerate(reps):
        ax = axes[idx]
        d = ALL_DRUGS[drug_name]
        pk = TwoCompartmentPK(**d["PK"])
        model = create_pd_model(d["model_type"], d["PD"])
        d_day = dm * d["daily_dose"]

        # Drug-free growth control
        res0 = model.simulate(t_eval=t_eval, Cfunc=lambda t: 0.0, B0=1e6, events=[0.0, 72.0])
        ax.plot(t_eval, res0["log10_CFU"], color="black", linestyle=":", lw=1.4, label="Control (C=0)")

        for reg_name, tau, col, ls in (
            ("q6h", 6.0, "#1f77b4", "-"),
            ("q12h", 12.0, "#2ca02c", "-."),
            ("q24h", 24.0, "#d62728", "--"),
        ):
            prof = pk.build_regimen(dose=d_day * tau / 24.0, tau=tau, t_end=72.0)
            res = model.simulate(t_eval=t_eval, Cfunc=pk.make_cf_callable(prof), B0=1e6, events=prof["events"])
            ax.plot(t_eval, res["log10_CFU"], color=col, linestyle=ls, lw=2.0, label=reg_name)

        ax.axhline(6.0, color="gray", linestyle="--", lw=0.8, alpha=0.6)
        ax.set_title(f"{drug_name}\n{title}", fontsize=9.8, fontweight="bold")
        ax.set_xlabel("Time (h)")
        if idx in (0,3):
            ax.set_ylabel(r"Bacterial density ($\log_{10}$ CFU/mL)", fontweight="bold")
        ax.set_xlim(0, 72)
        ax.set_xticks(np.arange(0,73,12))
        ax.set_ylim(-0.3, 9.5)
        ax.grid(True, alpha=0.3)
    axes[-1].axis("off")
    axes[-1].legend(*axes[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(.05,.91),
                    frameon=False, fontsize=11, handlelength=3)
    axes[-1].text(.08, .37, "The grey line marks the starting density.\n"
                  "The model holds density at 1 CFU/mL\nafter the trajectory reaches this floor.",
                  fontsize=11, va="top", linespacing=1.5, transform=axes[-1].transAxes)
    fig.tight_layout(rect=[0, 0, 1, .946], h_pad=1.55)
    save(fig, "S2")


def plot_figureS3_sensitivity(sens_df: pd.DataFrame) -> None:
    groups = list(sens_df.groupby(["Drug", "Parameter", "Parameter_Label"], sort=False))
    fig, axes = plt.subplots(2, 3, figsize=(17, 9.5))
    fig.suptitle(
        "Figure S3. Sensitivity of index fits and regimen differences to model parameters",
        fontsize=14, fontweight="bold", y=0.99)
    axes = axes.flatten()
    panels = {
        "koff": ("PBP recovery", r"$k_{\mathrm{off}}$ (h$^{-1}$)"),
        "gamma_ar": ("Adaptive resistance", r"$\gamma_{\mathrm{AR}}$"),
        "alpha": ("Uptake amplification", r"$\alpha$"),
        "H": ("Hill coefficient for killing", "H"),
        "koff_slow": ("Ribosomal dissociation", r"$k_{\mathrm{off,slow}}$ (h$^{-1}$)"),
        "kbact": ("Bactericidal rate", r"$k_{\mathrm{bact}}$ (h$^{-1}$)"),
    }
    for idx, ((drug, param, label), grp) in enumerate(groups):
        ax = axes[idx]
        x = grp["Parameter_Value"].values
        ax.plot(x, grp["R2_fT_MIC"], "o-", color="#2ca02c", lw=2.0, label="R² (%fT>MIC)")
        ax.plot(x, grp["R2_fAUC_MIC"], "s-", color="#1f77b4", lw=2.0, label="R² (fAUC/MIC)")
        ax.plot(x, grp["R2_fCmax_MIC"], "^-", color="#d62728", lw=2.0, label="R² (fCmax/MIC)")

        base = grp[grp["Is_Baseline"]]
        if len(base) > 0:
            ax.axvline(float(base["Parameter_Value"].iloc[0]), color="black", linestyle="--", lw=1.1, alpha=0.65, label="Baseline")

        ax2 = ax.twinx()
        ax2.plot(x, grp["Mean_RB_q6_q24"], "D--", color="#6a3d9a", lw=1.6, alpha=0.85, label="RB (q6h−q24h)")
        ax2.axhline(0.0, color="#6a3d9a", linestyle=":", lw=0.8, alpha=0.5)
        ax2.set_ylabel(r"Mean RB ($\log_{10}$)", color="#6a3d9a", fontsize=10)
        ax2.tick_params(axis="y", labelcolor="#6a3d9a")
        ax2.grid(False)
        title, xlabel = panels[param]
        ax.set_title(f"{drug}   {title}", fontsize=11, fontweight="bold")
        ax.set_xlabel(xlabel, fontweight="bold")
        ax.set_ylabel("Hill fit R²", fontweight="bold")
        ax.set_ylim(0.25, 1.05)
        ax.grid(True, alpha=0.28)
        if idx == 0:
            h1, l1 = ax.get_legend_handles_labels()
            h2, l2 = ax2.get_legend_handles_labels()
            fig.legend(h1+h2, l1+l2, loc="upper center", bbox_to_anchor=(0.5,.955), ncol=5,
                       fontsize=10.5, frameon=False)
    fig.tight_layout(rect=[0,0,1,.914], h_pad=1.4)
    save(fig, "S3")


def plot_figureS4_robustness_and_factorial(
    rob_df: pd.DataFrame, fact_df: pd.DataFrame, decomp_df: pd.DataFrame
) -> None:
    from matplotlib.gridspec import GridSpec

    CAT_ORDER = ["Time-Dependent", "Exposure-Dependent", "Concentration-Dependent"]
    CAT_COLOR = {
        "Time-Dependent": "#2ca02c",
        "Exposure-Dependent": "#1f77b4",
        "Concentration-Dependent": "#d62728",
    }
    DEFS = [
        ("any", "12 doses, primary", "#dadaeb"),
        ("both", "12 doses, strict", "#9e9ac8"),
        ("dense60_any", "60 doses, primary", "#756bb1"),
        ("dense60_both", "60 doses, strict", "#3f007d"),
    ]

    df = rob_df.copy()
    df["_cat_rank"] = df["Literature_Category"].apply(CAT_ORDER.index)
    df = df.sort_values(["_cat_rank", "RB_any"], ascending=[True, False]).reset_index(drop=True)
    labels = [f"{r['Drug']}*" if r["Cohort"] == "validation" else r["Drug"] for _, r in df.iterrows()]
    y = np.arange(len(df), dtype=float)

    fig = plt.figure(figsize=(19.2, 10.0))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.48, 1.0], height_ratios=[1.22, 0.88], wspace=0.20, hspace=0.34)
    axA = fig.add_subplot(gs[:, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 1])

    fig.suptitle(
        "Figure S4. Regimen differences across dose grids and aminoglycoside factorial contrasts",
        fontsize=14, fontweight="bold", y=0.985)
    # ---------------- Panel A: RB across 4 filter/grid definitions ----------------
    h = 0.20
    offsets = [-1.5 * h, -0.5 * h, 0.5 * h, 1.5 * h]
    for k, (suf, lab, col) in enumerate(DEFS):
        vals = df[f"RB_{suf}"].values
        axA.barh(y + offsets[k], vals, height=h, label=lab, color=col,
                 edgecolor="black", lw=0.45, alpha=0.96, zorder=3)
        # Annotate 12-dose primary and 60-dose strict cleanly to avoid clutter
        if suf in ("any", "dense60_both"):
            for yi, v in zip(y + offsets[k], vals):
                pad = 0.10 if v >= 0 else -0.10
                axA.text(v + pad, yi, f"{v:+.2f}", ha="left" if v >= 0 else "right",
                         va="center", fontsize=7.4,
                         fontweight="bold" if suf == "dense60_both" else "normal",
                         color="#3f007d" if suf == "dense60_both" else "#333333", zorder=4)

    all_vals = np.concatenate([df[f"RB_{s}"].values for s, _, _ in DEFS])
    lo, hi = float(all_vals.min()), float(all_vals.max())
    x_n12 = hi + 1.55
    x_n60 = hi + 3.15
    axA.set_xlim(lo - 2.15, hi + 4.05)

    axA.axvspan(-0.5, 0.5, color="#1f77b4", alpha=0.10, zorder=0)
    axA.axvline(0.0, color="black", lw=1.3, zorder=2)
    axA.axvline(-0.5, color="#1f77b4", lw=0.9, ls=":", alpha=0.8, zorder=2)
    axA.axvline(0.5, color="#1f77b4", lw=0.9, ls=":", alpha=0.8, zorder=2)

    axA.text(x_n12, -1.15, "$n_{inf}$ (12-dose)\nany / strict", ha="center", va="center",
             fontsize=7.5, fontweight="bold")
    axA.text(x_n60, -1.15, "$n_{inf}$ (60-dose)\nany / strict", ha="center", va="center",
             fontsize=7.5, fontweight="bold", color="#3f007d")
    for i, r in df.iterrows():
        n12_b = int(r["N_Informative_both"])
        axA.text(x_n12, i, f"{int(r['N_Informative_any'])} / {n12_b}",
                 ha="center", va="center", fontsize=7.8,
                 color="#b2182b" if n12_b <= 2 else "black",
                 fontweight="bold" if n12_b <= 2 else "normal")
        axA.text(x_n60, i, f"{int(r['N_Informative_dense60_any'])} / {int(r['N_Informative_dense60_both'])}",
                 ha="center", va="center", fontsize=7.8, color="#3f007d", fontweight="bold")

    bounds = [j for j in range(1, len(df)) if df.loc[j, "_cat_rank"] != df.loc[j - 1, "_cat_rank"]]
    for b in bounds:
        axA.axhline(b - 0.5, color="black", lw=1.1, ls="--", alpha=0.55, zorder=1)
    for cat in CAT_ORDER:
        idx = df.index[df["Literature_Category"] == cat]
        if len(idx) == 0:
            continue
        axA.text(lo - 1.72, float(np.mean(idx)), cat.replace("-", "-\n"),
                 rotation=90, ha="center", va="center", fontsize=8.4,
                 fontweight="bold", color=CAT_COLOR[cat], alpha=0.92)

    axA.set_yticks(y)
    axA.set_yticklabels(labels, fontsize=9.3)
    axA.set_ylim(len(df) - 0.5, -1.70)
    axA.set_xlabel(r"Mean difference in $\log_{10}$ reduction (q6h − q24h)", fontweight="bold")
    axA.set_title("A. Four definitions of mean regimen benefit", fontweight="bold", loc="left", fontsize=11)
    axA.set_xticks(np.arange(-6,8,2))
    axA.grid(False, axis="y")
    axA.grid(True, alpha=0.28, axis="x", zorder=0)
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.072), ncol=2, fontsize=9.2,
               framealpha=0.95, title="Dose grid and response filter (* additional agent)", title_fontsize=9.2)

    # Gentamicin 2x2 interaction on the 60-dose grid. Use the four-decimal
    # cell summaries to avoid double rounding the displayed means.
    d_any = decomp_df[
        (decomp_df["Drug"] == "Gentamicin") & (decomp_df["Grid_Doses"] == 60) & (decomp_df["Metric"] == "RB_any")
    ].iloc[0]

    base = float(d_any["Neither"])
    rb_a = float(d_any["Alpha_Only"])
    rb_g = float(d_any["Gamma_Only"])
    rb_b = float(d_any["Both"])
    g60 = fact_df[(fact_df["Drug"] == "Gentamicin") & (fact_df["Grid_Doses"] == 60)]
    assert len(g60) == 4
    assert np.allclose(g60.set_index("Cell").loc[["neither","alpha_only","gamma_AR_only","both"], "RB_Any"],
                       [base,rb_a,rb_g,rb_b], atol=.00055)
    eff_alpha = float(d_any["Simple_Eff_Alpha"])
    eff_gamma = float(d_any["Simple_Eff_Gamma"])
    inter = float(d_any["Interaction"])
    pct = float(d_any["Interaction_Pct_Additive"])
    additive_pred = base + eff_alpha + eff_gamma

    xs = np.array([0.0, 1.0])
    axB.axhspan(-0.5, 0.5, color="#1f77b4", alpha=0.10, zorder=0)
    axB.axhline(0.0, color="black", lw=1.1, zorder=1)
    axB.axhline(-0.5, color="#1f77b4", lw=0.9, ls=":", alpha=0.8, zorder=1)
    axB.axhline(0.5, color="#1f77b4", lw=0.9, ls=":", alpha=0.8, zorder=1)

    axB.plot(xs, [base, rb_a], "o-", color="#1f77b4", lw=2.3, ms=9.0, zorder=4,
             label=r"$\gamma_{AR} = 0$ (adaptive resistance off)")
    axB.plot(xs, [rb_g, rb_b], "s-", color="#b2182b", lw=2.3, ms=8.5, zorder=4,
             label=r"$\gamma_{AR} = 0.88$ (adaptive resistance on)")
    axB.plot([1.0], [additive_pred], "D", mfc="none", mec="black", mew=1.8, ms=11, zorder=5,
             label=f"Additive prediction ({additive_pred:+.2f})")

    # Bracket illustrating the super-additive coupling gap
    axB.annotate(
        "", xy=(1.07, rb_b), xytext=(1.07, additive_pred),
        arrowprops=dict(arrowstyle="<->", color="black", lw=1.4),
    )
    axB.text(
        1.11, 0.5 * (rb_b + additive_pred),
        f"Interaction\n{inter:+.2f} log₁₀\n({pct:.1f}%)",
        ha="left", va="center", fontsize=8.1, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff7ec", ec="#b2182b", lw=0.8),
    )

    axB.annotate(f"{base:+.2f}", (0.0, base), xytext=(12, 14),
                 textcoords="offset points", ha="left", fontsize=8.3, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82))
    axB.annotate(f"{rb_a:+.2f}", (1.0, rb_a), xytext=(0, 10),
                 textcoords="offset points", ha="center", fontsize=8.5, fontweight="bold", color="#1f77b4")
    axB.annotate(f"{rb_g:+.2f}\n(sub-threshold)", (0.0, rb_g), xytext=(-14, -22),
                 textcoords="offset points", ha="center", fontsize=8.1, fontweight="bold", color="#b2182b",
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.85))
    axB.annotate(f"{rb_b:+.2f}", (1.0, rb_b), xytext=(0, -16),
                 textcoords="offset points", ha="center", fontsize=8.5, fontweight="bold", color="#b2182b")

    axB.set_xticks(xs)
    axB.set_xticklabels([r"$\alpha = 0$ (EDP-II off)", r"$\alpha = 7.0$ (EDP-II on)"], fontsize=9.0)
    axB.set_xlim(-0.28, 1.58)
    axB.set_ylim(-2.45, 0.80)
    axB.set_ylabel(r"Primary RB ($\log_{10}$)", fontweight="bold")
    axB.set_title("B. Gentamicin factorial contrasts at 60 dose levels",
                  fontweight="bold", loc="left", fontsize=11)
    axB.grid(True, alpha=0.28, axis="y", zorder=0)
    axB.legend(loc="lower left", fontsize=7.8, framealpha=0.95)

    # ---------------- Panel C: Cross-aminoglycoside interaction consistency ----------------
    sub60 = decomp_df[decomp_df["Grid_Doses"] == 60].copy()
    drugs_order = ["Gentamicin", "Amikacin", "Tobramycin"]
    metrics_spec = [
        ("RB_any", "60-dose RB (primary)", "#756bb1"),
        ("RB_both", "60-dose RB (strict)", "#3f007d"),
        ("Area_q6_q24", "Integrated area", "#2ca02c"),
        ("dlog10_ED50", "Dose shift at 1.5 log₁₀", "#e6550d"),
    ]
    x_d = np.arange(len(drugs_order), dtype=float)
    bw = 0.19
    for idx_m, (mcol, mlab, mcolr) in enumerate(metrics_spec):
        vals = []
        for dr in drugs_order:
            row = sub60[(sub60["Drug"] == dr) & (sub60["Metric"] == mcol)].iloc[0]
            # Signed super-additivity percentage (+ = super-additive in direction of additive sum)
            sign = 1.0 if (row["Interaction"] * row["Additive_Pred"] > 0) else -1.0
            vals.append(sign * float(row["Interaction_Pct_Additive"]))
        xpos = x_d + (idx_m - 1.5) * bw
        bars = axC.bar(xpos, vals, width=bw, label=mlab, color=mcolr, edgecolor="black", lw=0.5, alpha=0.90)
        for bx, bv in zip(xpos, vals):
            axC.text(bx, bv + 0.8, f"{bv:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.80))

    axC.axhline(10.0, color="gray", linestyle="--", lw=1.0, alpha=0.8, label="10% threshold")
    axC.set_xticks(x_d)
    axC.set_xticklabels(["Gentamicin", "Amikacin*", "Tobramycin"], fontsize=10, fontweight="bold")
    axC.set_ylabel("Interaction magnitude\n(% of additive effect)", fontweight="bold")
    axC.set_ylim(0, 47)
    axC.set_title("C. Interaction magnitude at 60 dose levels",
                  fontweight="bold", loc="left", fontsize=11)
    axC.grid(False, axis="x")
    axC.grid(True, alpha=0.28, axis="y")
    axC.legend(loc="upper right", ncol=2, fontsize=8.6, framealpha=0.95)
    plt.subplots_adjust(left=0.10, right=0.985, top=0.915, bottom=0.115)
    save(fig, "S4")


def main() -> None:
    sim_df, scores_df, df_frac, sens_df, rob_df, fact_df, decomp_df, traj = load_artifacts()
    assert len(sim_df) == len(scores_df) == len(rob_df) == 14
    assert len(df_frac) == 672 and len(sens_df) == 36
    with traj:
        plot_figure1_pk_profiles(sim_df, traj)
    plot_figure2_scores(scores_df)
    plot_figure3_dose_fractionation(df_frac, scores_df)
    plot_figure4_regimen_benefit(scores_df)
    plot_figureS1_mic_calibration(sim_df)
    plot_figureS2_time_kill()
    plot_figureS3_sensitivity(sens_df)
    plot_figureS4_robustness_and_factorial(rob_df, fact_df, decomp_df)


if __name__ == "__main__":
    main()
