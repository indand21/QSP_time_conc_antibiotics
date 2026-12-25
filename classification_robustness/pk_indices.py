"""First-day exposure indices on the original dose-fractionation grid.

Run this file directly to compare with TwoCompartmentPK.compute_pk_indices.
"""

import numpy as np


_TAUS = (4.0, 6.0, 12.0, 24.0)
_TIMES = np.linspace(0.0, 24.0, 481)


def _profile(pk, daily_dose, tau):
    """Evaluate the original piecewise solution at all grid and event times."""
    profile = pk.build_regimen(dose=daily_dose * (tau / 24.0), tau=tau, t_end=24.0)
    events = np.asarray(profile["events"])
    t = np.union1d(_TIMES, events)
    seg = np.searchsorted(events, t, side="right") - 1
    dt = t - events[seg]
    states = np.asarray(profile["y_events"])[seg]

    # Reuse the model's eigensystem. Only the first row of exp(A dt)
    # contributes to the central amount from the starting state.
    exp_a = (pk._V * np.exp(dt[:, None, None] * pk._eigvals)) @ pk._Vinv
    ac = exp_a[:, 0, 0] * states[:, 0] + exp_a[:, 0, 1] * states[:, 1]
    # A^-1 (exp(A dt) - I) b for a central infusion. The last grid point
    # is itself an event and has no following infusion segment.
    infusing = np.asarray([*profile["in_inf_flags"], False])[seg]
    ac[infusing] += profile["rin_rate"] * (
        pk.Ainv[0, 0] * (exp_a[infusing, 0, 0] - 1.0)
        + pk.Ainv[0, 1] * exp_a[infusing, 1, 0]
    )
    at_event = dt == 0.0
    ac[at_event] = states[at_event, 0]
    return t, (pk.fu / pk.Vc) * np.maximum(ac, 0.0)


def indices(pk, mic, daily_dose, mults):
    """Return [percent fT>MIC, fAUC/MIC (h), fCmax/MIC] in dose-major order.

    The zero initial condition and linear PK allow one reference profile per
    interval. Each multiplier contributes rows for q4h, q6h, q12h and q24h.
    """
    mults = np.asarray(mults, dtype=float)
    if mults.ndim != 1 or not np.isfinite(mults).all() or (mults < 0).any():
        raise ValueError("mults must be a vector of finite, nonnegative values")
    if not np.isfinite(mic) or mic <= 0 or not np.isfinite(daily_dose) or daily_dose < 0:
        raise ValueError("Expected a positive MIC and nonnegative daily dose, both finite")

    result = np.empty((mults.size, len(_TAUS), 3), dtype=float)
    for j, tau in enumerate(_TAUS):
        t, cf = _profile(pk, daily_dose, tau)
        c = mults[:, None] * cf
        left, right = c[:, :-1], c[:, 1:]
        above = c > mic
        fraction = (above[:, :-1] & above[:, 1:]).astype(float)
        # On crossing segments the same linear interpolation covers both
        # directions. Masking avoids division by zero on flat segments.
        cross = above[:, :-1] != above[:, 1:]
        c0, c1 = left[cross], right[cross]
        fraction[cross] = (np.maximum(c0, c1) - mic) / np.abs(c1 - c0)
        result[:, j, 0] = np.sum(fraction * np.diff(t), axis=1) / 24.0 * 100.0
        result[:, j, 1] = np.trapezoid(cf, t) * mults / mic
        result[:, j, 2] = cf.max() * mults / mic
    return result.reshape(-1, 3)


if __name__ == "__main__":
    from pathlib import Path
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from antibiotic_mechanistic_pd import TwoCompartmentPK
    from antibiotic_mechanistic_refine_parameters import ALL_DRUGS

    mults = np.geomspace(0.02, 4.0, 12)
    keys = ("pct_fT_above_MIC", "fAUC_MIC", "fCmax_MIC")
    max_error = np.zeros(3)
    count = 0
    for name, drug in ALL_DRUGS.items():
        # Include both original infusion durations and different half-lives.
        factors = (1.0, 0.9, 1.1) if name in ("Ceftazidime", "Azithromycin") else (1.0,)
        for f in factors:
            pk = TwoCompartmentPK(**{k: v * f for k, v in drug["PK"].items()})
            daily, mic = drug["daily_dose"], drug["MIC"]
            actual = indices(pk, mic, daily, mults)
            reference = []
            for m in mults:
                for tau in (4.0, 6.0, 12.0, 24.0):
                    profile = pk.build_regimen(float(m * daily) * (tau / 24.0), tau, 24.0)
                    row = pk.compute_pk_indices(profile, mic)
                    reference.append([row[k] for k in keys])
            np.testing.assert_allclose(actual, reference, rtol=1e-11, atol=1e-11,
                                       err_msg=f"{name} PK factor {f}")
            max_error = np.maximum(max_error, np.abs(actual - reference).max(axis=0))
            count += len(reference)
    print(f"Checked {count} regimens. Maximum absolute differences", dict(zip(keys, max_error.tolist())))
