"""Consistency of the additional analyses distributed with the model."""
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from antibiotic_mechanistic_refine_parameters import ALL_DRUGS

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "parameter_audit"
ROBUSTNESS = ROOT / "classification_robustness"


def test_registry_and_evidence_coverage():
    registry = pd.read_csv(AUDIT / "parameter_provenance.csv")
    ids = set(pd.read_csv(AUDIT / "Sources.csv")["ID"])
    assert len(registry) == 285 and len(ids) == 59
    assert not registry.duplicated(["Drug", "Parameter"]).any()
    inputs = registry[registry.Role == "Input"].set_index(["Drug", "Parameter"])
    assert len(inputs) == 257
    for name, drug in ALL_DRUGS.items():
        values = {**drug["PK"], **drug["PD"], "MIC": drug["MIC"], "daily_dose": drug["daily_dose"]}
        assert set(values) == set(inputs.loc[name].index)
        for key, value in values.items():
            assert inputs.at[(name, key), "Value"] == value
    for labels in registry.Source_IDs.dropna():
        assert set(labels.split()) <= ids


def test_local_screen():
    screen = pd.read_csv(AUDIT / "PD_local_screen.csv")
    assert len(screen) == 145
    assert set(zip(screen.Drug, screen.Parameter)) == {
        (agent, key) for agent, drug in ALL_DRUGS.items() for key in drug["PD"]
    }
    assert np.isfinite(screen[["E_low", "E_base", "E_high"]]).all().all()
    assert screen.Outside_either.sum() == 82
    assert screen.DOP853_max_abs_diff.max() < 1e-6


def test_additional_simulation_grids():
    exposure = pd.read_csv(ROOT / "analysis" / "exposure_check.csv")
    assert set(zip(exposure.drug, exposure.grid)) == {
        (drug, grid) for drug in ALL_DRUGS for grid in (12, 60)
    }
    np.testing.assert_allclose(exposure.auc24_over_auc6 * exposure.q24_multiplier, 1, rtol=1e-6)
    grid = pd.read_csv(ROOT / "analysis" / "grid_check.csv")
    assert len(grid) == 36 and set(grid.grid) == {60, 120, 240}
    np.testing.assert_allclose(
        grid.both - grid.alpha_only - grid.gamma_only + grid.neither,
        grid.interaction, atol=3e-6,
    )


def test_robustness_summary():
    draws = pd.read_csv(ROBUSTNESS / "Draws.csv")
    summary = pd.read_csv(ROBUSTNESS / "classification_summary.csv")
    assert len(draws) == 4494
    assert not draws.duplicated(["Drug", "Design", "Scramble", "Point"]).any()
    assert set(draws.Drug) == set(ALL_DRUGS)
    for row in draws[draws.Design == "Base"].itertuples():
        drug = ALL_DRUGS[row.Drug]
        assert json.loads(row.Parameters) == {**drug["PK"], **drug["PD"]}
    for row in summary.itertuples():
        case = draws[draws.Design == row.Design]
        if row.Drug != "All":
            case = case[case.Drug == row.Drug]
        assert row.N == len(case)
        assert row.Broad_same == case.Broad_same.sum()
        assert row.Label_same == case.Label_same.sum()
        assert row.Index_same == case.Index_same.sum()
        assert row.Pass_N == case.MIC_pass.sum()
        assert row.Pass_broad_same == case.loc[case.MIC_pass == 1, "Broad_same"].sum()
    totals = summary[summary.Drug == "All"].set_index("Design")
    assert totals.Broad_same.to_dict() == {"Joint10": 1751, "PK10": 896, "PD10": 881, "Joint20": 831}


def test_accelerated_decisions():
    for filename, expected, key in [
        ("Solver_checks.csv", 42, "Decisions_match"),
        ("Decision_checks.csv", 151, "Agreement"),
    ]:
        with (ROBUSTNESS / filename).open(encoding="utf-8-sig", newline="") as stream:
            checks = list(csv.DictReader(stream))
        assert len(checks) == expected and all(row[key] == "1" for row in checks)
