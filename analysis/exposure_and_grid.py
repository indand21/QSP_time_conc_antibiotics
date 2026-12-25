"""Independent sensitivity checks. Run with the project's Python environment.
The two result tables are written next to this script.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
sys.path.insert(0, str(ROOT))
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS
from antibiotic_mechanistic_pd import TwoCompartmentPK, create_pd_model
from qsp_robustness_analysis import _simulate_q6_q24_grid, AMINOGLYCOSIDES


def auc_check():
    """Keep q6h unchanged, rescale q24h to match q6h first-day AUC by linearity."""
    df = pd.read_csv(ROOT / "dose_fractionation_results.csv")
    saved = pd.read_csv(ROOT / "regimen_benefit_robustness.csv").set_index("Drug")
    out = []
    for drug, d in ALL_DRUGS.items():
        pk = TwoCompartmentPK(**d["PK"])
        model = create_pd_model(d["model_type"], d["PD"])
        sub = df.loc[df.Drug == drug]
        auc = sub.pivot(index="Dose_Mult", columns="Tau_h", values="fAUC_MIC")
        ratios = auc[24] / auc[6]
        assert np.ptp(ratios) < 1e-9
        scale = 1 / ratios.iloc[0]
        def response(m, tau):
            prof = pk.build_regimen(dose=m*d["daily_dose"]*tau/24, tau=tau, t_end=24.)
            r = model.simulate(t_eval=None, Cfunc=pk.make_cf_callable(prof), B0=1e6, events=prof["events"])
            return 6 - r["log10_CFU"][-1]
        for n in [12, 60]:
            mult = np.geomspace(.02, 4., n)
            e6 = np.array([response(x,6.) for x in mult])
            e24 = np.array([response(x,24.) for x in mult])
            matched = np.array([response(x*scale,24.) for x in mult])
            def mask(y):
                return (np.maximum(e6,y)>-2.85) & (np.minimum(e6,y)<5.75)
            orig, new = mask(e24), mask(matched)
            rb = (e6-e24)[orig].mean()
            assert abs(rb - saved.loc[drug, 'RB_any' if n==12 else 'RB_dense60_any']) < .00051
            out.append(dict(drug=drug, grid=n, auc24_over_auc6=1/scale, q24_multiplier=scale,
                n_original=orig.sum(), rb_original=rb, n_matched=new.sum(),
                rb_matched=(e6-matched)[new].mean(), rb_matched_on_original_mask=(e6-matched)[orig].mean(),
                area_original=np.trapezoid(e6-e24, np.log10(mult)),
                area_matched=np.trapezoid(e6-matched, np.log10(mult))))
            print(drug,n,round(rb,3), round(out[-1]["rb_matched"],3),flush=True)
    pd.DataFrame(out).to_csv(OUT / "exposure_check.csv",index=False,float_format="%.7g")


def grid_check():
    """Repeat four-cell contrasts at finer resolution using the same project solver."""
    out = []
    for drug in AMINOGLYCOSIDES:
        d = ALL_DRUGS[drug]
        pk = TwoCompartmentPK(**d["PK"])
        for n in (60,120,240):
            cells = [_simulate_q6_q24_grid(pk,d["model_type"],
                dict(d["PD"],alpha=a*d["PD"]["alpha"],gamma_ar=g*d["PD"]["gamma_ar"]),
                d["daily_dose"],np.geomspace(.02,4.,n)) for a,g in [(0,0),(1,0),(0,1),(1,1)]]
            for metric in ("rb_any","rb_both","area_q6_q24","dlog10_ed50"):
                z,a,g,b=[c[metric] for c in cells]
                interaction=b-a-g+z
                out.append(dict(drug=drug,grid=n,metric=metric,neither=z,alpha_only=a,
                    gamma_only=g,both=b,interaction=interaction,
                    absolute_pct=100*abs(interaction/(a+g-2*z))))
            print(drug, n,flush=True)
            pd.DataFrame(out).to_csv(OUT / "grid_check.csv",index=False,float_format="%.7g")


if __name__ == "__main__":
    if len(sys.argv)==1 or "auc" in sys.argv: auc_check()
    if len(sys.argv)==1 or "grid" in sys.argv: grid_check()

