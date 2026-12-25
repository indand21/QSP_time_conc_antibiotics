# -*- coding: utf-8 -*-
"""
Mechanistic QSP Submodels: Exact Two-Compartment PK & Class-Specific Bounded PD ODEs
=====================================================================================

This module implements:
1. Exact analytical piecewise-constant two-compartment IV infusion pharmacokinetics
   (`TwoCompartmentPK`) using eigendecomposition matrix exponentials, guaranteeing
   machine-precision mass conservation and exact peak evaluation at infusion end.
2. Five mathematically well-posed, domain-invariant mechanistic pharmacodynamic
   ODE models solved in log-bacterial space (z = ln B) via adaptive Runge-Kutta
   integration (`scipy.integrate.solve_ivp`, RK45) with piecewise integration across
   infusion discontinuities and a smooth terminal extinction event at B = 1 CFU/mL:

   - BetaLactam_Mechanistic:
       PBP acylation/turnover -> bounded cell wall integrity CW in [0, 1] ->
       growth-coupled logistic proliferation + saturable osmotic lysis
   - Aminoglycoside_Mechanistic:
       EDP-I + damage-amplified EDP-II uptake with adaptive resistance (AR in [0, 1]) ->
       intracellular accumulation -> bounded ribosomal damage D in [0, 1] ->
       high-ceiling concentration-dependent bactericidal killing & PAE
   - Macrolide_Mechanistic:
       50S ribosome binding with slow dissociation -> bounded protein synthesis
       capacity Psyn in [0, 1] -> predominantly bacteriostatic growth arrest
   - Fluoroquinolone_Mechanistic:
       DNA gyrase/topoisomerase IV complex trapping -> quadratic double-strand
       break accumulation D_DNA in [0, 1] -> cooperative Hill killing
   - Vancomycin_Mechanistic:
       D-Ala-D-Ala lipid II precursor sequestration -> coupled envelope stress
       accumulation S in [0, 1] -> growth inhibition + slow bactericidal killing

All state variables are mathematically invariant on their physical domains,
and solver failures raise explicit exceptions (warnings are never suppressed).
"""

from __future__ import annotations

from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple
import numpy as np
from scipy.integrate import solve_ivp


# ============================================================================
# EXACT TWO-COMPARTMENT IV INFUSION PHARMACOKINETIC MODEL
# ============================================================================

class TwoCompartmentPK:
    """
    Exact analytical two-compartment mammillary PK model with intermittent
    zero-order IV infusions.

    ODE system:
        dAc/dt = R_in(t) - (CL/Vc)*Ac - (Q/Vc)*Ac + (Q/Vp)*Ap
        dAp/dt = (Q/Vc)*Ac - (Q/Vp)*Ap
        Cf(t)  = fu * Ac(t) / Vc
    """

    def __init__(
        self,
        CL: float,
        Vc: float,
        Q: float,
        Vp: float,
        fu: float,
        infusion_duration: float = 0.5,
    ) -> None:
        if min(CL, Vc, Q, Vp, infusion_duration) <= 0:
            raise ValueError("CL, Vc, Q, Vp, and infusion_duration must be strictly positive.")
        if not (0.0 < fu <= 1.0):
            raise ValueError("Fraction unbound (fu) must lie in (0, 1].")

        self.CL = float(CL)
        self.Vc = float(Vc)
        self.Q = float(Q)
        self.Vp = float(Vp)
        self.fu = float(fu)
        self.Tinf = float(infusion_duration)
        self.Vss = self.Vc + self.Vp

        # Micro-rate constants (h^-1)
        self.k10 = self.CL / self.Vc
        self.k12 = self.Q / self.Vc
        self.k21 = self.Q / self.Vp

        # Linear system matrix dY/dt = A*Y + b(t)
        self.A = np.array(
            [[-(self.k10 + self.k12), self.k21], [self.k12, -self.k21]],
            dtype=float,
        )
        self.Ainv = np.linalg.inv(self.A)

        # Real distinct eigenvalues for any positive 2-compartment mammillary system
        s = self.k10 + self.k12 + self.k21
        disc = float(np.sqrt(max(s * s - 4.0 * self.k10 * self.k21, 0.0)))
        self.alpha = 0.5 * (s + disc)
        self.beta = 0.5 * (s - disc)
        self.t12_alpha = float(np.log(2.0) / self.alpha)
        self.t12_beta = float(np.log(2.0) / self.beta)

        eigvals, V = np.linalg.eig(self.A)
        self._eigvals = eigvals.real
        self._V = V.real
        self._Vinv = np.linalg.inv(self._V)

    def _expm_2x2(self, dt: float) -> np.ndarray:
        d = np.exp(self._eigvals * dt)
        return (self._V * d) @ self._Vinv

    def build_regimen(
        self,
        dose: float,
        tau: float,
        t_end: float,
        y0: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        """
        Precompute exact state vectors [Ac, Ap] at every infusion start/stop
        breakpoint in [0, t_end].
        """
        if dose < 0:
            raise ValueError("Dose must be non-negative.")
        if tau <= self.Tinf:
            raise ValueError(f"Dosing interval tau ({tau} h) must exceed Tinf ({self.Tinf} h).")
        if t_end <= 0:
            raise ValueError("t_end must be positive.")

        events: List[float] = [0.0]
        n_int = int(np.ceil(t_end / tau)) + 1
        for i in range(n_int):
            ts = i * tau
            te = i * tau + self.Tinf
            if ts < t_end:
                events.append(float(ts))
            if te < t_end:
                events.append(float(te))
        events.append(float(t_end))
        events = sorted(set(events))

        y_init = np.array([0.0, 0.0], dtype=float) if y0 is None else np.array(y0, dtype=float)
        y_events: List[np.ndarray] = [y_init.copy()]
        in_inf_flags: List[bool] = []
        rin_rate = dose / self.Tinf

        for idx in range(len(events) - 1):
            t0, t1 = events[idx], events[idx + 1]
            dt = t1 - t0
            mid = 0.5 * (t0 + t1)
            k = int(np.floor(mid / tau))
            in_inf = (mid - k * tau) < self.Tinf
            in_inf_flags.append(in_inf)
            E = self._expm_2x2(dt)
            if in_inf and rin_rate > 0.0:
                b = np.array([rin_rate, 0.0], dtype=float)
                y1 = E @ y_events[-1] + self.Ainv @ (E - np.eye(2)) @ b
            else:
                y1 = E @ y_events[-1]
            y_events.append(y1)

        return {
            "events": events,
            "y_events": y_events,
            "in_inf_flags": in_inf_flags,
            "dose": float(dose),
            "tau": float(tau),
            "t_end": float(t_end),
            "rin_rate": float(rin_rate),
        }

    def eval_amounts_scalar(self, tk: float, profile: Dict[str, object]) -> np.ndarray:
        """Return exact [Ac(tk), Ap(tk)] (mg) at scalar time tk."""
        events: List[float] = profile["events"]  # type: ignore[assignment]
        y_events: List[np.ndarray] = profile["y_events"]  # type: ignore[assignment]
        in_inf_flags: List[bool] = profile["in_inf_flags"]  # type: ignore[assignment]
        rin_rate: float = profile["rin_rate"]  # type: ignore[assignment]

        if tk <= events[0]:
            return y_events[0].copy()
        if tk >= events[-1]:
            return y_events[-1].copy()

        idx = int(np.searchsorted(events, tk, side="right")) - 1
        idx = min(max(idx, 0), len(in_inf_flags) - 1)
        dt = tk - events[idx]
        if dt <= 0.0:
            return y_events[idx].copy()

        E = self._expm_2x2(dt)
        if in_inf_flags[idx] and rin_rate > 0.0:
            b = np.array([rin_rate, 0.0], dtype=float)
            return E @ y_events[idx] + self.Ainv @ (E - np.eye(2)) @ b
        return E @ y_events[idx]

    def cf_scalar(self, tk: float, profile: Dict[str, object]) -> float:
        """Return exact free central concentration Cf(tk) (mg/L) at scalar time tk."""
        Ac = float(self.eval_amounts_scalar(tk, profile)[0])
        return self.fu * max(Ac, 0.0) / self.Vc

    def cf_array(self, t_arr: Sequence[float], profile: Dict[str, object]) -> np.ndarray:
        """Return exact free central concentration Cf(t) (mg/L) over an array of times."""
        return np.array([self.cf_scalar(float(tk), profile) for tk in t_arr], dtype=float)

    def make_cf_callable(self, profile: Dict[str, object]) -> Callable[[float], float]:
        """Return a fast scalar callable Cf(t) for ODE integration."""
        events: List[float] = profile["events"]  # type: ignore[assignment]
        y_events: List[np.ndarray] = profile["y_events"]  # type: ignore[assignment]
        in_inf_flags: List[bool] = profile["in_inf_flags"]  # type: ignore[assignment]
        rin_rate: float = profile["rin_rate"]  # type: ignore[assignment]
        fu_over_vc = self.fu / self.Vc
        Ainv = self.Ainv
        eigvals = self._eigvals
        V = self._V
        Vinv = self._Vinv
        n_seg = len(in_inf_flags)
        b_inf = np.array([rin_rate, 0.0], dtype=float)

        def cf(tk: float) -> float:
            if tk <= events[0]:
                Ac = float(y_events[0][0])
            elif tk >= events[-1]:
                Ac = float(y_events[-1][0])
            else:
                idx = int(np.searchsorted(events, tk, side="right")) - 1
                if idx < 0:
                    idx = 0
                elif idx >= n_seg:
                    idx = n_seg - 1
                dt = tk - events[idx]
                if dt <= 0.0:
                    Ac = float(y_events[idx][0])
                else:
                    d = np.exp(eigvals * dt)
                    E = (V * d) @ Vinv
                    y = E @ y_events[idx]
                    if in_inf_flags[idx] and rin_rate > 0.0:
                        y = y + Ainv @ ((E - np.eye(2)) @ b_inf)
                    Ac = float(y[0])
            return fu_over_vc * (Ac if Ac > 0.0 else 0.0)

        return cf

    def compute_pk_indices(
        self,
        profile: Dict[str, object],
        mic: float,
        t_start: float = 0.0,
        t_end: float = 24.0,
        n_grid: int = 481,
    ) -> Dict[str, float]:
        """
        Compute exact PK/PD exposure indices over [t_start, t_end]:
        - fCmax (mg/L), fCmin (mg/L), fCmax/MIC
        - fAUC (mg*h/L), fAUC/MIC (h)
        - pct_fT_above_MIC (%)
        """
        events: List[float] = profile["events"]  # type: ignore[assignment]
        ev_in = [e for e in events if t_start <= e <= t_end]
        t_eval = np.sort(np.unique(np.concatenate([np.linspace(t_start, t_end, n_grid), ev_in])))
        cf_fn = self.make_cf_callable(profile)
        cf_vals = np.array([cf_fn(float(tk)) for tk in t_eval], dtype=float)

        # Exact piecewise time above MIC using linear interpolation on fine grid + breakpoints
        dt_seg = np.diff(t_eval)
        c0 = cf_vals[:-1]
        c1 = cf_vals[1:]
        frac_above = np.zeros_like(dt_seg)
        both_above = (c0 > mic) & (c1 > mic)
        frac_above[both_above] = 1.0
        cross_up = (c0 <= mic) & (c1 > mic)
        if np.any(cross_up):
            frac_above[cross_up] = (c1[cross_up] - mic) / (c1[cross_up] - c0[cross_up])
        cross_dn = (c0 > mic) & (c1 <= mic)
        if np.any(cross_dn):
            frac_above[cross_dn] = (c0[cross_dn] - mic) / (c0[cross_dn] - c1[cross_dn])

        duration = t_end - t_start
        pct_ft_mic = float(np.sum(frac_above * dt_seg) / duration * 100.0)
        fauc = float(np.trapezoid(cf_vals, t_eval))
        fcmax = float(np.max(cf_vals))
        fcmin = float(np.min(cf_vals[1:])) if len(cf_vals) > 1 else float(cf_vals[0])

        return {
            "fCmax": fcmax,
            "fCmin": fcmin,
            "fCmax_MIC": fcmax / mic,
            "fAUC": fauc,
            "fAUC_MIC": fauc / mic,
            "pct_fT_above_MIC": pct_ft_mic,
        }


def pk_2cpt(
    t: Sequence[float] | float,
    dose: float,
    tau: float,
    CL: float,
    Vc: float,
    Q: float,
    Vp: float,
    fu: float,
    infusion_duration: float = 0.5,
) -> np.ndarray | float:
    """Convenience wrapper matching legacy signature using exact analytical PK solver."""
    scalar = np.isscalar(t)
    t_arr = np.array([float(t)]) if scalar else np.asarray(t, dtype=float)
    t_end = max(float(np.max(t_arr)), tau)
    pk = TwoCompartmentPK(CL=CL, Vc=Vc, Q=Q, Vp=Vp, fu=fu, infusion_duration=infusion_duration)
    prof = pk.build_regimen(dose=dose, tau=tau, t_end=t_end)
    cf = pk.cf_array(t_arr, prof)
    return float(cf[0]) if scalar else cf


# ============================================================================
# SHARED PIECEWISE SMOOTH ODE SOLVER FOR MECHANISTIC PD MODELS
# ============================================================================

def _integrate_piecewise_pd(
    rhs: Callable[[float, np.ndarray], List[float]],
    y0: Sequence[float],
    events: Sequence[float],
    t_eval: Optional[np.ndarray] = None,
    z_floor: float = 0.0,
    rtol: float = 1e-6,
    atol: float = 1e-8,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Integrate a smooth PD ODE system piecewise across PK infusion breakpoints
    using adaptive RK45 with a terminal bacterial extinction event at z = z_floor
    (B = 1.0 CFU/mL when z_floor = 0.0).
    """
    y_curr = np.array(y0, dtype=float)
    ev = sorted(set(float(e) for e in events))

    def ext_event(t: float, y: np.ndarray) -> float:
        return float(y[-1] - z_floor)

    ext_event.terminal = True  # type: ignore[attr-defined]
    ext_event.direction = -1  # type: ignore[attr-defined]

    extinct = False

    if t_eval is not None:
        t_eval_arr = np.asarray(t_eval, dtype=float)
        y_out = np.zeros((len(t_eval_arr), len(y_curr)), dtype=float)
        filled = np.zeros(len(t_eval_arr), dtype=bool)
        if abs(t_eval_arr[0] - ev[0]) < 1e-12:
            y_out[0] = y_curr
            filled[0] = True

        for i in range(len(ev) - 1):
            t0, t1 = ev[i], ev[i + 1]
            if t1 <= t0:
                continue
            mask = (t_eval_arr >= t0 - 1e-12) & (t_eval_arr <= t1 + 1e-12) & (~filled)
            seg_t = np.clip(t_eval_arr[mask], t0, t1)
            if extinct:
                if np.any(mask):
                    y_ext = y_curr.copy()
                    y_ext[-1] = z_floor
                    y_out[mask] = y_ext
                    filled[mask] = True
                continue

            sol = solve_ivp(
                rhs,
                (t0, t1),
                y_curr,
                method="RK45",
                t_eval=seg_t if len(seg_t) > 0 else None,
                events=ext_event,
                rtol=rtol,
                atol=atol,
            )
            if not sol.success:
                raise RuntimeError(f"PD ODE integration failed on [{t0}, {t1}]: {sol.message}")

            if sol.status == 1:
                extinct = True
                t_ext = float(sol.t_events[0][0])
                y_ext_state = sol.y_events[0][0].copy()
                y_ext_state[-1] = z_floor
                if np.any(mask):
                    # Populate evaluated points before extinction
                    n_eval = sol.y.shape[1]
                    idx_mask = np.where(mask)[0]
                    for j_local in range(len(idx_mask)):
                        if j_local < n_eval and seg_t[j_local] <= t_ext + 1e-12:
                            y_out[idx_mask[j_local]] = sol.y[:, j_local]
                        else:
                            y_out[idx_mask[j_local]] = y_ext_state
                    filled[mask] = True
                y_curr = y_ext_state
            else:
                if np.any(mask):
                    y_out[mask] = sol.y.T
                    filled[mask] = True
                # Advance y_curr to exact t1 if t_eval didn't end at t1
                if len(seg_t) > 0 and abs(seg_t[-1] - t1) < 1e-12:
                    y_curr = sol.y[:, -1].copy()
                else:
                    sol_end = solve_ivp(
                        rhs, (t0, t1), y_curr, method="RK45", events=ext_event, rtol=rtol, atol=atol
                    )
                    if not sol_end.success:
                        raise RuntimeError(f"PD endpoint ODE failed on [{t0}, {t1}]: {sol_end.message}")
                    if sol_end.status == 1:
                        extinct = True
                        y_curr = sol_end.y_events[0][0].copy()
                        y_curr[-1] = z_floor
                    else:
                        y_curr = sol_end.y[:, -1].copy()

        # Clamp any tiny numerical overshoot on z_floor
        y_out[:, -1] = np.maximum(y_out[:, -1], z_floor)
        return t_eval_arr, y_out, extinct

    # Endpoint-only fast path (for dose-fractionation sweeps)
    t_all = [ev[0]]
    y_all = [y_curr.copy()]
    for i in range(len(ev) - 1):
        t0, t1 = ev[i], ev[i + 1]
        if t1 <= t0:
            continue
        if extinct:
            y_curr[-1] = z_floor
            t_all.append(t1)
            y_all.append(y_curr.copy())
            continue
        sol = solve_ivp(rhs, (t0, t1), y_curr, method="RK45", events=ext_event, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(f"PD ODE integration failed on [{t0}, {t1}]: {sol.message}")
        if sol.status == 1:
            extinct = True
            y_curr = sol.y_events[0][0].copy()
            y_curr[-1] = z_floor
            t_all.append(float(sol.t_events[0][0]))
            y_all.append(y_curr.copy())
            if t_all[-1] < t1:
                t_all.append(t1)
                y_all.append(y_curr.copy())
        else:
            y_curr = sol.y[:, -1].copy()
            t_all.extend(sol.t[1:])
            y_all.extend(sol.y[:, 1:].T)

    y_arr = np.array(y_all, dtype=float)
    y_arr[:, -1] = np.maximum(y_arr[:, -1], z_floor)
    return np.array(t_all, dtype=float), y_arr, extinct


# ============================================================================
# CLASS 1: BETA-LACTAMS (PBP Acylation -> Cell Wall Integrity -> Lysis)
# ============================================================================

class BetaLactam_Mechanistic:
    """
    Bounded PBP saturation and cell wall turnover/lysis model.

    State variables:
        P_bound in [0, 1] : Fraction of penicillin-binding proteins acylated
        CW      in [0, 1] : Cell wall structural integrity (1 = intact)
        z = ln(B)         : Natural log bacterial density (B in [1, Bmax] CFU/mL)

    Equations:
        dP_bound/dt = kinact * C * (1 - P_bound) - koff * P_bound
        dCW/dt      = ksyn * (1 - P_bound) * (1 - CW) - kdeg * P_bound * CW
        dz/dt       = gmax * CW * (1 - B/Bmax) - klysis * (1 - CW)^n_lys / (Kcw^n_lys + (1 - CW)^n_lys)
    """

    def __init__(self, params: Dict[str, float]) -> None:
        self.params = dict(params)

    def _rhs(self, Cfunc: Callable[[float], float]) -> Callable[[float, np.ndarray], List[float]]:
        p = self.params
        kinact = p["kinact"]
        koff = p["koff"]
        ksyn = p["ksyn"]
        kdeg = p["kdeg"]
        klysis = p["klysis"]
        Kcw_n = p["Kcw"] ** p["n_lys"]
        n_lys = p["n_lys"]
        gmax = p["gmax"]
        Bmax = p["Bmax"]
        ln_Bmax_cap = float(np.log(Bmax) + 1.0)

        def rhs(t: float, y: np.ndarray) -> List[float]:
            P, CW, z = float(y[0]), float(y[1]), float(y[2])
            C = max(float(Cfunc(t)), 0.0)
            P_c = min(max(P, 0.0), 1.0)
            CW_c = min(max(CW, 0.0), 1.0)
            B = float(np.exp(min(z, ln_Bmax_cap)))
            dP = kinact * C * (1.0 - P_c) - koff * P_c
            dCW = ksyn * (1.0 - P_c) * (1.0 - CW_c) - kdeg * P_c * CW_c
            dam = 1.0 - CW_c
            dam_n = dam ** n_lys
            growth = gmax * CW_c * max(1.0 - B / Bmax, 0.0)
            lysis = klysis * dam_n / (Kcw_n + dam_n)
            return [dP, dCW, growth - lysis]

        return rhs

    def simulate(
        self,
        t_eval: Optional[Sequence[float]],
        Cfunc: Callable[[float], float],
        B0: float = 1e6,
        events: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        y0 = [0.0, 1.0, float(np.log(B0))]
        if events is None:
            if t_eval is None:
                raise ValueError("Either t_eval or events must be provided.")
            events = [float(t_eval[0]), float(t_eval[-1])]
        t_out, y_out, extinct = _integrate_piecewise_pd(
            self._rhs(Cfunc), y0, events, t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float)
        )
        z = y_out[:, 2]
        log10_B = z / np.log(10.0)
        return {
            "time": t_out,
            "PBP_bound": np.clip(y_out[:, 0], 0.0, 1.0),
            "CW_integrity": np.clip(y_out[:, 1], 0.0, 1.0),
            "B": np.exp(z),
            "log10_CFU": log10_B,
            "extinct": extinct,
        }


# ============================================================================
# CLASS 2: AMINOGLYCOSIDES (EDP-I/EDP-II + Adaptive Resistance + Ribosomal Damage)
# ============================================================================

class Aminoglycoside_Mechanistic:
    """
    Damage-amplified uptake (EDP-I/EDP-II), adaptive resistance, and ribosomal
    damage model.

    State variables:
        Cin >= 0       : Intracellular drug concentration (mg/L)
        D   in [0, 1]  : Bounded ribosomal damage fraction
        AR  in [0, 1]  : Adaptive resistance state (downregulated uptake/efflux)
        z = ln(B)      : Natural log bacterial density

    Equations:
        dCin/dt = kup0 * (1 - gamma_ar * AR) * (1 + alpha * D) * C / (1 + C/Csat) - kefflux * Cin
        dD/dt   = kdam * (Cin^n_d / (Kdm^n_d + Cin^n_d)) * (1 - D) - krep * D
        dAR/dt  = kar_on * (C / (EC50_ar + C)) * (1 - AR) - kar_off * AR
        dz/dt   = gmax * (1 - B/Bmax) - kkill * D^n_kill / (D50^n_kill + D^n_kill)
    """

    def __init__(self, params: Dict[str, float]) -> None:
        self.params = dict(params)

    def _rhs(self, Cfunc: Callable[[float], float]) -> Callable[[float, np.ndarray], List[float]]:
        p = self.params
        kup0 = p["kup0"]
        alpha = p["alpha"]
        Csat = p["Csat"]
        kefflux = p["kefflux"]
        kdam = p["kdam"]
        Kdm_n = p["Kdm"] ** p["n_d"]
        n_d = p["n_d"]
        krep = p["krep"]
        kar_on = p["kar_on"]
        kar_off = p["kar_off"]
        EC50_ar = p["EC50_ar"]
        gamma_ar = p["gamma_ar"]
        kkill = p["kkill"]
        D50_n = p["D50"] ** p["n_kill"]
        n_kill = p["n_kill"]
        gmax = p["gmax"]
        Bmax = p["Bmax"]
        ln_Bmax_cap = float(np.log(Bmax) + 1.0)

        def rhs(t: float, y: np.ndarray) -> List[float]:
            Cin, D, AR, z = float(y[0]), float(y[1]), float(y[2]), float(y[3])
            C = max(float(Cfunc(t)), 0.0)
            Cin_c = max(Cin, 0.0)
            D_c = min(max(D, 0.0), 1.0)
            AR_c = min(max(AR, 0.0), 1.0)
            B = float(np.exp(min(z, ln_Bmax_cap)))

            uptake = kup0 * (1.0 - gamma_ar * AR_c) * (1.0 + alpha * D_c) * (C / (1.0 + C / Csat))
            dCin = uptake - kefflux * Cin_c
            cin_n = Cin_c ** n_d
            dD = kdam * (cin_n / (Kdm_n + cin_n)) * (1.0 - D_c) - krep * D_c
            dAR = kar_on * (C / (EC50_ar + C)) * (1.0 - AR_c) - kar_off * AR_c

            d_n = D_c ** n_kill
            growth = gmax * max(1.0 - B / Bmax, 0.0)
            kill = kkill * d_n / (D50_n + d_n)
            return [dCin, dD, dAR, growth - kill]

        return rhs

    def simulate(
        self,
        t_eval: Optional[Sequence[float]],
        Cfunc: Callable[[float], float],
        B0: float = 1e6,
        events: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        y0 = [0.0, 0.0, 0.0, float(np.log(B0))]
        if events is None:
            if t_eval is None:
                raise ValueError("Either t_eval or events must be provided.")
            events = [float(t_eval[0]), float(t_eval[-1])]
        t_out, y_out, extinct = _integrate_piecewise_pd(
            self._rhs(Cfunc), y0, events, t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float)
        )
        z = y_out[:, 3]
        return {
            "time": t_out,
            "Cin": np.maximum(y_out[:, 0], 0.0),
            "Damage": np.clip(y_out[:, 1], 0.0, 1.0),
            "Adaptive_Resistance": np.clip(y_out[:, 2], 0.0, 1.0),
            "B": np.exp(z),
            "log10_CFU": z / np.log(10.0),
            "extinct": extinct,
        }


# ============================================================================
# CLASS 3: MACROLIDES & LINCOSAMIDES (50S Ribosome Binding -> Protein Synthesis Arrest)
# ============================================================================

class Macrolide_Mechanistic:
    """
    Bounded 50S ribosomal occupancy and protein synthesis inhibition model.

    State variables:
        R_occ in [0, 1] : Fraction of 50S ribosomes occupied by antibiotic
        Psyn  in [0, 1] : Active protein synthesis capacity (1 = full normal rate)
        z = ln(B)       : Natural log bacterial density

    Equations:
        dR_occ/dt = kon * C * (1 - R_occ) - koff_slow * R_occ
        dPsyn/dt  = krep_prot * (1 - Psyn) - kprot_inhib * R_occ * Psyn
        dz/dt     = gmax * Psyn * (1 - B/Bmax) - kkill_slow * (1 - Psyn)
    """

    def __init__(self, params: Dict[str, float]) -> None:
        self.params = dict(params)

    def _rhs(self, Cfunc: Callable[[float], float]) -> Callable[[float, np.ndarray], List[float]]:
        p = self.params
        kon = p["kon"]
        koff_slow = p["koff_slow"]
        kprot_inhib = p["kprot_inhib"]
        krep_prot = p["krep_prot"]
        kkill_slow = p["kkill_slow"]
        gmax = p["gmax"]
        Bmax = p["Bmax"]
        ln_Bmax_cap = float(np.log(Bmax) + 1.0)

        def rhs(t: float, y: np.ndarray) -> List[float]:
            R, Psyn, z = float(y[0]), float(y[1]), float(y[2])
            C = max(float(Cfunc(t)), 0.0)
            R_c = min(max(R, 0.0), 1.0)
            P_c = min(max(Psyn, 0.0), 1.0)
            B = float(np.exp(min(z, ln_Bmax_cap)))

            dR = kon * C * (1.0 - R_c) - koff_slow * R_c
            dP = krep_prot * (1.0 - P_c) - kprot_inhib * R_c * P_c
            growth = gmax * P_c * max(1.0 - B / Bmax, 0.0)
            kill = kkill_slow * (1.0 - P_c)
            return [dR, dP, growth - kill]

        return rhs

    def simulate(
        self,
        t_eval: Optional[Sequence[float]],
        Cfunc: Callable[[float], float],
        B0: float = 1e6,
        events: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        y0 = [0.0, 1.0, float(np.log(B0))]
        if events is None:
            if t_eval is None:
                raise ValueError("Either t_eval or events must be provided.")
            events = [float(t_eval[0]), float(t_eval[-1])]
        t_out, y_out, extinct = _integrate_piecewise_pd(
            self._rhs(Cfunc), y0, events, t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float)
        )
        z = y_out[:, 2]
        return {
            "time": t_out,
            "Ribo_occ": np.clip(y_out[:, 0], 0.0, 1.0),
            "Protein_syn": np.clip(y_out[:, 1], 0.0, 1.0),
            "B": np.exp(z),
            "log10_CFU": z / np.log(10.0),
            "extinct": extinct,
        }


# ============================================================================
# CLASS 4: FLUOROQUINOLONES (DNA Gyrase Trapping -> Double-Strand Break Accumulation)
# ============================================================================

class Fluoroquinolone_Mechanistic:
    """
    Bounded DNA gyrase/topoisomerase IV cleavage complex and cooperative
    DNA damage killing model.

    State variables:
        G_bound in [0, 1] : Fraction of gyrase-DNA complexes trapped by drug
        D_DNA   in [0, 1] : Bounded DNA lesion / double-strand break level
        z = ln(B)         : Natural log bacterial density

    Equations:
        dG_bound/dt = kbind * C * (1 - G_bound) - kunbind * G_bound
        dD_DNA/dt   = kdna_gen * G_bound^2 * (1 - D_DNA) - kdna_rep * D_DNA
        dz/dt       = gmax * (1 - B/Bmax) - kkill * D_DNA^H / (Kdna^H + D_DNA^H)
    """

    def __init__(self, params: Dict[str, float]) -> None:
        self.params = dict(params)

    def _rhs(self, Cfunc: Callable[[float], float]) -> Callable[[float, np.ndarray], List[float]]:
        p = self.params
        kbind = p["kbind"]
        kunbind = p["kunbind"]
        kdna_gen = p["kdna_gen"]
        kdna_rep = p["kdna_rep"]
        kkill = p["kkill"]
        H = p["H"]
        Kdna_H = p["Kdna"] ** H
        gmax = p["gmax"]
        Bmax = p["Bmax"]
        ln_Bmax_cap = float(np.log(Bmax) + 1.0)

        def rhs(t: float, y: np.ndarray) -> List[float]:
            G, D, z = float(y[0]), float(y[1]), float(y[2])
            C = max(float(Cfunc(t)), 0.0)
            G_c = min(max(G, 0.0), 1.0)
            D_c = min(max(D, 0.0), 1.0)
            B = float(np.exp(min(z, ln_Bmax_cap)))

            dG = kbind * C * (1.0 - G_c) - kunbind * G_c
            dD = kdna_gen * (G_c * G_c) * (1.0 - D_c) - kdna_rep * D_c
            d_H = D_c ** H
            growth = gmax * max(1.0 - B / Bmax, 0.0)
            kill = kkill * d_H / (Kdna_H + d_H)
            return [dG, dD, growth - kill]

        return rhs

    def simulate(
        self,
        t_eval: Optional[Sequence[float]],
        Cfunc: Callable[[float], float],
        B0: float = 1e6,
        events: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        y0 = [0.0, 0.0, float(np.log(B0))]
        if events is None:
            if t_eval is None:
                raise ValueError("Either t_eval or events must be provided.")
            events = [float(t_eval[0]), float(t_eval[-1])]
        t_out, y_out, extinct = _integrate_piecewise_pd(
            self._rhs(Cfunc), y0, events, t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float)
        )
        z = y_out[:, 2]
        return {
            "time": t_out,
            "Gyrase_bound": np.clip(y_out[:, 0], 0.0, 1.0),
            "DNA_damage": np.clip(y_out[:, 1], 0.0, 1.0),
            "B": np.exp(z),
            "log10_CFU": z / np.log(10.0),
            "extinct": extinct,
        }


# ============================================================================
# CLASS 5: GLYCOPEPTIDES / VANCOMYCIN (D-Ala-D-Ala Sequestration -> Stress -> Slow Kill)
# ============================================================================

class Vancomycin_Mechanistic:
    """
    Bounded lipid II D-Ala-D-Ala precursor sequestration and coupled envelope
    stress slow bactericidal model.

    State variables:
        P_blocked in [0, 1] : Fraction of D-Ala-D-Ala precursors sequestered
        S         in [0, 1] : Envelope / metabolic stress state (coupled to lysis)
        z = ln(B)           : Natural log bacterial density

    Equations:
        dP_blocked/dt = kbind_cw * C * (1 - P_blocked) - koff_cw * P_blocked
        dS/dt         = kstress * P_blocked * (1 - S) - kstress_rep * S
        dz/dt         = gmax * (1 - P_blocked)^n_growth * (1 - B/Bmax)
                        - kbact * S^n_lys / (S50^n_lys + S^n_lys)
    """

    def __init__(self, params: Dict[str, float]) -> None:
        self.params = dict(params)

    def _rhs(self, Cfunc: Callable[[float], float]) -> Callable[[float, np.ndarray], List[float]]:
        p = self.params
        kbind_cw = p["kbind_cw"]
        koff_cw = p["koff_cw"]
        kstress = p["kstress"]
        kstress_rep = p["kstress_rep"]
        kbact = p["kbact"]
        n_growth = p["n_growth"]
        n_lys = p["n_lys"]
        S50_n = p["S50"] ** n_lys
        gmax = p["gmax"]
        Bmax = p["Bmax"]
        ln_Bmax_cap = float(np.log(Bmax) + 1.0)

        def rhs(t: float, y: np.ndarray) -> List[float]:
            P, S, z = float(y[0]), float(y[1]), float(y[2])
            C = max(float(Cfunc(t)), 0.0)
            P_c = min(max(P, 0.0), 1.0)
            S_c = min(max(S, 0.0), 1.0)
            B = float(np.exp(min(z, ln_Bmax_cap)))

            dP = kbind_cw * C * (1.0 - P_c) - koff_cw * P_c
            dS = kstress * P_c * (1.0 - S_c) - kstress_rep * S_c
            s_n = S_c ** n_lys
            growth = gmax * ((1.0 - P_c) ** n_growth) * max(1.0 - B / Bmax, 0.0)
            kill = kbact * s_n / (S50_n + s_n)
            return [dP, dS, growth - kill]

        return rhs

    def simulate(
        self,
        t_eval: Optional[Sequence[float]],
        Cfunc: Callable[[float], float],
        B0: float = 1e6,
        events: Optional[Sequence[float]] = None,
    ) -> Dict[str, object]:
        y0 = [0.0, 0.0, float(np.log(B0))]
        if events is None:
            if t_eval is None:
                raise ValueError("Either t_eval or events must be provided.")
            events = [float(t_eval[0]), float(t_eval[-1])]
        t_out, y_out, extinct = _integrate_piecewise_pd(
            self._rhs(Cfunc), y0, events, t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float)
        )
        z = y_out[:, 2]
        return {
            "time": t_out,
            "Precursor_blocked": np.clip(y_out[:, 0], 0.0, 1.0),
            "Stress_level": np.clip(y_out[:, 1], 0.0, 1.0),
            "B": np.exp(z),
            "log10_CFU": z / np.log(10.0),
            "extinct": extinct,
        }


MODEL_REGISTRY = {
    "betalactam": BetaLactam_Mechanistic,
    "aminoglycoside": Aminoglycoside_Mechanistic,
    "macrolide": Macrolide_Mechanistic,
    "fluoroquinolone": Fluoroquinolone_Mechanistic,
    "vancomycin": Vancomycin_Mechanistic,
}


def create_pd_model(model_type: str, pd_params: Dict[str, float]):
    """Instantiate the mechanistic PD model corresponding to `model_type`."""
    if model_type not in MODEL_REGISTRY:
        raise KeyError(f"Unknown model_type '{model_type}'. Expected one of {list(MODEL_REGISTRY)}.")
    return MODEL_REGISTRY[model_type](pd_params)


if __name__ == "__main__":
    print("Loaded 5 bounded mechanistic PD submodels + exact TwoCompartmentPK solver:")
    for k, cls in MODEL_REGISTRY.items():
        print(f"  - {k:16s} -> {cls.__name__}")
