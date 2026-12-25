# -*- coding: utf-8 -*-
"""
Canonical Single-Source-of-Truth PK/PD Parameter Registry
=========================================================

Representative adult inputs (70 kg, normal renal function CrCL ~100 mL/min)
two-compartment IV pharmacokinetic parameters, reference daily amounts,
illustrative MIC values and mechanistic PD assumptions with potency targets
for:
  - 10 Primary Study Antibiotics across 5 mechanistic classes
  -  4 additional agents sharing the same model templates

All workflow, visualization, table generation, and test scripts import directly
from this module to prevent parameter duplication or drift.

Primary PK sources:
  - FDA Prescribing Information (Fortaz, Zosyn, Merrem, Gentamicin, Tobramycin,
    Zithromax, Cleocin, Levaquin, Cipro, Vancocin, Maxipime, Amikin, Avelox, Biaxin)
  - For numerical evidence and limitations see parameter_audit/parameter_provenance.csv
"""

from __future__ import annotations

from typing import Dict, Any


PRIMARY_DRUGS: Dict[str, Dict[str, Any]] = {
    # =========================================================================
    # CLASS 1: BETA-LACTAMS (PBP Acylation -> Cell Wall Integrity -> Lysis)
    # =========================================================================
    "Ceftazidime": {
        "class": "Cephalosporin",
        "model_type": "betalactam",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 1.0,              # mg/L (EUCAST Enterobacterales S <= 1 mg/L)
        "daily_dose": 6000.0,    # mg/day (clinical: 2 g q8h IV)
        "literature_class": "Time-Dependent (fT>MIC)",
        "PK": {
            "CL": 6.5,           # L/h (~108 mL/min; FDA label ~115 mL/min)
            "Vc": 10.0,          # L
            "Q": 7.0,            # L/h
            "Vp": 8.0,           # L (Vss = 18.0 L; t1/2_beta ~ 2.35 h)
            "fu": 0.90,          # <10% protein bound (FDA label)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kinact": 0.62,      # (mg/L)^-1 h^-1 (Kd = koff/kinact = 1.37 mg/L)
            "koff": 0.85,        # h^-1 (effective PBP turnover + deacylation; minimal Gram-neg PAE)
            "ksyn": 1.20,        # h^-1 (peptidoglycan wall synthesis recovery)
            "kdeg": 1.20,        # h^-1 (autolysin-driven wall weakening)
            "klysis": 1.50,      # h^-1 (maximal osmotic lysis rate)
            "Kcw": 0.55,         # dimensionless cell-wall damage EC50
            "n_lys": 2.20,       # Hill exponent for osmotic rupture
            "gmax": 0.85,        # h^-1 (net maximal exponential growth rate)
            "Bmax": 1e9,         # CFU/mL (in vitro carrying capacity)
        },
    },
    "Piperacillin-Tazobactam": {
        "class": "Penicillin + BLI",
        "model_type": "betalactam",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 4.0,              # mg/L (piperacillin with fixed 4 mg/L tazobactam; EUCAST S <= 8)
        "daily_dose": 16000.0,   # mg/day piperacillin component (clinical: 4 g q6h IV)
        "literature_class": "Time-Dependent (fT>MIC)",
        "PK": {
            "CL": 12.0,          # L/h (200 mL/min; FDA Zosyn label 200-260 mL/min)
            "Vc": 10.0,          # L
            "Q": 8.0,            # L/h
            "Vp": 8.0,           # L (Vss = 18.0 L; t1/2_beta ~ 1.46 h)
            "fu": 0.70,          # ~30% protein bound (FDA label, Bulitta 2007)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kinact": 0.18,      # (mg/L)^-1 h^-1 (scaled to MIC = 4.0 mg/L)
            "koff": 0.95,        # h^-1 (rapid PBP turnover, short PAE)
            "ksyn": 1.30,        # h^-1
            "kdeg": 1.30,        # h^-1
            "klysis": 1.45,      # h^-1
            "Kcw": 0.55,         # dimensionless
            "n_lys": 2.20,       # dimensionless
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },
    "Meropenem": {
        "class": "Carbapenem",
        "model_type": "betalactam",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 0.5,              # mg/L (EUCAST Enterobacterales S <= 2 mg/L)
        "daily_dose": 3000.0,    # mg/day (clinical: 1 g q8h IV)
        "literature_class": "Time-Dependent (fT>MIC)",
        "PK": {
            "CL": 14.0,          # L/h (~233 mL/min; FDA Merrem label 200-287 mL/min)
            "Vc": 11.0,          # L
            "Q": 9.0,            # L/h
            "Vp": 9.0,           # L (Vss = 20.0 L; t1/2_beta ~ 1.42 h)
            "fu": 0.98,          # ~2% protein bound (FDA label)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kinact": 0.60,      # (mg/L)^-1 h^-1 (high PBP2/PBP3 affinity)
            "koff": 0.45,        # h^-1 (slower recovery -> modest carbapenem PAE ~1-2 h)
            "ksyn": 1.10,        # h^-1
            "kdeg": 1.20,        # h^-1
            "klysis": 1.70,      # h^-1 (rapid carbapenem bactericidal activity)
            "Kcw": 0.55,         # dimensionless
            "n_lys": 2.20,       # dimensionless
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },

    # =========================================================================
    # CLASS 2: AMINOGLYCOSIDES (EDP-I/EDP-II + Adaptive Resistance + Ribosomal Damage)
    # =========================================================================
    "Gentamicin": {
        "class": "Aminoglycoside",
        "model_type": "aminoglycoside",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 1.0,              # mg/L (EUCAST Enterobacterales S <= 2 mg/L)
        "daily_dose": 350.0,     # mg/day (clinical: 5 mg/kg/day for 70 kg adult)
        "literature_class": "Concentration-Dependent (fCmax/fAUC)",
        "PK": {
            "CL": 4.8,           # L/h (~80 mL/min renal filtration)
            "Vc": 12.0,          # L
            "Q": 4.0,            # L/h
            "Vp": 7.0,           # L (Vss = 19.0 L ~ 0.27 L/kg; t1/2_beta ~ 3.32 h)
            "fu": 0.90,          # <10-15% protein bound
            "infusion_duration": 0.5,
        },
        "PD": {
            "kup0": 0.52,        # h^-1 (EDP-I basal uptake)
            "alpha": 7.0,        # dimensionless (EDP-II damage-amplified uptake multiplier)
            "Csat": 50.0,        # mg/L (high uptake saturation threshold)
            "kefflux": 0.55,     # h^-1 (intracellular clearance/efflux)
            "kdam": 0.90,        # h^-1 (30S ribosomal damage rate)
            "Kdm": 3.70,         # mg/L (intracellular half-saturation for ribosomal damage)
            "n_d": 1.30,         # Hill exponent for ribosomal damage
            "krep": 0.25,        # h^-1 (ribosomal repair -> ~3-4 h PAE)
            "kar_on": 0.55,      # h^-1 (adaptive resistance onset rate; Mohamed 2012)
            "kar_off": 0.09,     # h^-1 (adaptive resistance washout; t1/2 ~ 7.7 h)
            "EC50_ar": 0.50,     # mg/L (concentration triggering adaptive resistance)
            "gamma_ar": 0.88,    # dimensionless (max fractional uptake reduction by AR)
            "kkill": 3.50,       # h^-1 (rapid concentration-dependent kill ceiling)
            "D50": 0.48,         # dimensionless damage threshold for 50% kill
            "n_kill": 1.80,      # Hill exponent for bactericidal killing
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },
    "Tobramycin": {
        "class": "Aminoglycoside",
        "model_type": "aminoglycoside",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 1.0,              # mg/L (EUCAST Enterobacterales S <= 2 mg/L)
        "daily_dose": 350.0,     # mg/day (clinical: 5 mg/kg/day for 70 kg adult)
        "literature_class": "Concentration-Dependent (fCmax/fAUC)",
        "PK": {
            "CL": 4.5,           # L/h (~75 mL/min; Hennig 2013)
            "Vc": 12.5,          # L
            "Q": 4.0,            # L/h
            "Vp": 7.5,           # L (Vss = 20.0 L ~ 0.29 L/kg; t1/2_beta ~ 3.70 h)
            "fu": 0.90,          # minimal protein binding (<10%, FDA label)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kup0": 0.55,        # h^-1
            "alpha": 7.5,        # dimensionless (strong EDP-II amplification; Bulitta 2015)
            "Csat": 50.0,        # mg/L
            "kefflux": 0.55,     # h^-1
            "kdam": 0.95,        # h^-1
            "Kdm": 4.55,         # mg/L (calibrated for 1x MIC stasis)
            "n_d": 1.30,         # dimensionless
            "krep": 0.22,        # h^-1 (PAE ~ 3-5 h)
            "kar_on": 0.55,      # h^-1
            "kar_off": 0.09,     # h^-1
            "EC50_ar": 0.50,     # mg/L
            "gamma_ar": 0.88,    # dimensionless
            "kkill": 3.80,       # h^-1
            "D50": 0.48,         # dimensionless
            "n_kill": 1.90,      # dimensionless
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },

    # =========================================================================
    # CLASS 3: MACROLIDES & LINCOSAMIDES (50S Ribosome -> Bacteriostatic + PAE)
    # =========================================================================
    "Azithromycin": {
        "class": "Macrolide",
        "model_type": "macrolide",
        "cohort": "primary",
        "target_pathogen": "S. pneumoniae / Respiratory Gram-positives",
        "MIC": 0.125,            # mg/L (EUCAST S. pneumoniae S <= 0.25 mg/L)
        "daily_dose": 500.0,     # mg/day (clinical: 500 mg q24h IV)
        "literature_class": "Exposure-Dependent (fAUC/MIC)",
        "PK": {
            "CL": 38.0,          # L/h (~633 mL/min; FDA Zithromax label 630 mL/min)
            "Vc": 180.0,         # L
            "Q": 45.0,           # L/h
            "Vp": 1950.0,        # L (Vss = 2130 L ~ 30.4 L/kg vs FDA 31.1 L/kg; t1/2_beta = 67.4 h vs FDA 68 h!)
            "fu": 0.70,          # midpoint of concentration-dependent 49-93% unbound (FDA label)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kon": 1.50,         # (mg/L)^-1 h^-1
            "koff_slow": 0.15,   # h^-1 (residence time ~ 6.7 h; Odenholt 1995 in vitro PAE 3-8 h)
            "kprot_inhib": 3.20, # h^-1 (50S peptide exit tunnel blockade)
            "krep_prot": 0.25,   # h^-1 (protein synthesis recovery)
            "kkill_slow": 0.16,  # h^-1 (predominantly bacteriostatic / weak slow kill)
            "gmax": 0.75,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },
    "Clindamycin": {
        "class": "Lincosamide",
        "model_type": "macrolide",
        "cohort": "primary",
        "target_pathogen": "S. aureus",
        "MIC": 0.125,            # mg/L (EUCAST S. aureus S <= 0.25 mg/L)
        "daily_dose": 1800.0,    # mg/day (clinical: 600 mg q8h IV)
        "literature_class": "Exposure-Dependent (fAUC/MIC)",
        "PK": {
            "CL": 15.0,          # L/h (Gatti 1993 healthy adult hepatic CL)
            "Vc": 30.0,          # L
            "Q": 15.0,           # L/h
            "Vp": 25.0,          # L (Vss = 55.0 L ~ 0.79 L/kg; t1/2_beta ~ 3.20 h)
            "fu": 0.15,          # ~85% bound to albumin/AAG (FDA label 40-94% bound)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kon": 2.50,         # (mg/L)^-1 h^-1
            "koff_slow": 0.25,   # h^-1 (in vitro PAE ~ 3-4 h)
            "kprot_inhib": 3.20, # h^-1
            "krep_prot": 0.30,   # h^-1
            "kkill_slow": 0.18,  # h^-1 (bacteriostatic-dominant)
            "gmax": 0.75,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },

    # =========================================================================
    # CLASS 4: FLUOROQUINOLONES (Gyrase Trapping -> Quadratic DNA Breaks -> Hill Kill)
    # =========================================================================
    "Levofloxacin": {
        "class": "Fluoroquinolone",
        "model_type": "fluoroquinolone",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / S. pneumoniae",
        "MIC": 0.5,              # mg/L (EUCAST Enterobacterales S <= 0.5 mg/L)
        "daily_dose": 750.0,     # mg/day (clinical: 750 mg q24h IV)
        "literature_class": "Concentration-Dependent (fAUC/fCmax)",
        "PK": {
            "CL": 9.5,           # L/h (~158 mL/min; FDA Levaquin label 144-226 mL/min)
            "Vc": 55.0,          # L
            "Q": 15.0,           # L/h
            "Vp": 40.0,          # L (Vss = 95.0 L vs FDA 74-112 L; t1/2_beta ~ 7.83 h vs FDA 6-8 h)
            "fu": 0.70,          # 24-38% protein bound (FDA label, Fish & Chow 1997)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kbind": 0.50,       # (mg/L)^-1 h^-1 (Kd = 1.80 mg/L = 3.6x MIC -> non-saturating up to ~12x MIC)
            "kunbind": 0.90,     # h^-1 (reversible gyrase cleavage complex)
            "kdna_gen": 2.50,    # h^-1 (double-strand break generation from G^2)
            "kdna_rep": 0.22,    # h^-1 (RecA/SOS DNA repair -> ~3-4 h PAE)
            "kkill": 2.80,       # h^-1 (rapid concentration-dependent bactericidal ceiling)
            "H": 2.20,           # Hill coefficient for cooperative DNA-damage death
            "Kdna": 0.42,        # dimensionless DNA damage EC50
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },
    "Ciprofloxacin": {
        "class": "Fluoroquinolone",
        "model_type": "fluoroquinolone",
        "cohort": "primary",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 0.25,             # mg/L (EUCAST Enterobacterales S <= 0.25 mg/L)
        "daily_dose": 1200.0,    # mg/day (clinical: 400 mg q8h IV)
        "literature_class": "Concentration-Dependent (fAUC/fCmax)",
        "PK": {
            "CL": 26.0,          # L/h (renal + non-renal; Forrest 1993, FDA Cipro label)
            "Vc": 80.0,          # L
            "Q": 30.0,           # L/h
            "Vp": 70.0,          # L (Vss = 150.0 L ~ 2.1 L/kg; t1/2_beta ~ 4.91 h vs FDA ~4 h)
            "fu": 0.70,          # 20-40% protein bound (FDA label)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kbind": 0.92,       # (mg/L)^-1 h^-1 (Kd = 0.98 mg/L = 3.9x MIC)
            "kunbind": 0.90,     # h^-1
            "kdna_gen": 2.60,    # h^-1
            "kdna_rep": 0.20,    # h^-1
            "kkill": 3.00,       # h^-1
            "H": 2.40,           # steeper Hill cooperativity
            "Kdna": 0.44,        # dimensionless
            "gmax": 0.85,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },

    # =========================================================================
    # CLASS 5: GLYCOPEPTIDES (D-Ala-D-Ala Sequestration -> Stress -> Slow Kill)
    # =========================================================================
    "Vancomycin": {
        "class": "Glycopeptide",
        "model_type": "vancomycin",
        "cohort": "primary",
        "target_pathogen": "S. aureus (MRSA)",
        "MIC": 1.0,              # mg/L (EUCAST/CLSI S. aureus S <= 2 mg/L)
        "daily_dose": 2000.0,    # mg/day (clinical: 1 g q12h IV; total AUC/MIC ~ 444)
        "literature_class": "Exposure-Dependent (fAUC/MIC)",
        "PK": {
            "CL": 4.5,           # L/h (~75 mL/min; Matzke 1984, Rybak 2020)
            "Vc": 25.0,          # L
            "Q": 6.0,            # L/h
            "Vp": 25.0,          # L (Vss = 50.0 L ~ 0.71 L/kg; t1/2_beta ~ 9.41 h)
            "fu": 0.45,          # ~55% protein bound (FDA Vancocin label, Rybak 2020)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kbind_cw": 0.50,    # (mg/L)^-1 h^-1 (D-Ala-D-Ala hydrogen-bond complexation)
            "koff_cw": 0.30,     # h^-1 (modest dissociation -> ~2-3 h PAE; Lowdin 1998)
            "kstress": 0.60,     # h^-1 (envelope/metabolic stress accumulation)
            "kstress_rep": 0.22, # h^-1 (stress recovery)
            "kbact": 0.35,       # h^-1 (characteristic slow bactericidal rate)
            "S50": 0.45,         # dimensionless stress EC50 for killing
            "n_growth": 1.60,    # growth suppression exponent
            "n_lys": 1.80,       # stress-mediated kill Hill exponent
            "gmax": 0.75,        # h^-1
            "Bmax": 1e9,         # CFU/mL
        },
    },
}


# =============================================================================
# ADDITIONAL AGENTS (legacy cohort key retained for reproducibility)
# =============================================================================
EXTERNAL_VALIDATION_DRUGS: Dict[str, Dict[str, Any]] = {
    "Cefepime": {
        "class": "Cephalosporin (4th gen)",
        "model_type": "betalactam",
        "cohort": "validation",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 1.0,              # mg/L (EUCAST Enterobacterales S <= 1 mg/L)
        "daily_dose": 6000.0,    # mg/day (clinical: 2 g q8h IV)
        "literature_class": "Time-Dependent (fT>MIC)",
        "PK": {
            "CL": 7.2,           # L/h (~120 mL/min; FDA Maxipime label, Pais 2022)
            "Vc": 10.5,          # L
            "Q": 7.5,            # L/h
            "Vp": 7.5,           # L (Vss = 18.0 L; t1/2_beta ~ 2.09 h vs FDA ~2.0-2.3 h)
            "fu": 0.80,          # ~20% protein bound (FDA label)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kinact": 0.58,
            "koff": 0.80,
            "ksyn": 1.20,
            "kdeg": 1.25,
            "klysis": 1.60,
            "Kcw": 0.55,
            "n_lys": 2.20,
            "gmax": 0.85,
            "Bmax": 1e9,
        },
    },
    "Amikacin": {
        "class": "Aminoglycoside",
        "model_type": "aminoglycoside",
        "cohort": "validation",
        "target_pathogen": "Enterobacterales / P. aeruginosa",
        "MIC": 4.0,              # mg/L (EUCAST Enterobacterales S <= 8 mg/L)
        "daily_dose": 1050.0,    # mg/day (clinical: 15 mg/kg/day for 70 kg adult)
        "literature_class": "Concentration-Dependent (fCmax/fAUC)",
        "PK": {
            "CL": 6.0,           # L/h (~100 mL/min; FDA Amikin label)
            "Vc": 14.0,          # L
            "Q": 5.0,            # L/h
            "Vp": 10.0,          # L (Vss = 24.0 L vs FDA 24 L; t1/2_beta ~ 3.52 h)
            "fu": 0.92,          # 0-11% protein bound (FDA label)
            "infusion_duration": 0.5,
        },
        "PD": {
            "kup0": 0.52,
            "alpha": 7.0,
            "Csat": 200.0,       # scaled 4x with MIC = 4 mg/L
            "kefflux": 0.55,
            "kdam": 0.90,
            "Kdm": 14.8,         # scaled 4x with MIC = 4 mg/L
            "n_d": 1.30,
            "krep": 0.24,
            "kar_on": 0.55,
            "kar_off": 0.09,
            "EC50_ar": 2.00,
            "gamma_ar": 0.88,
            "kkill": 3.50,
            "D50": 0.48,
            "n_kill": 1.80,
            "gmax": 0.85,
            "Bmax": 1e9,
        },
    },
    "Moxifloxacin": {
        "class": "Fluoroquinolone",
        "model_type": "fluoroquinolone",
        "cohort": "validation",
        "target_pathogen": "S. pneumoniae / Enterobacterales",
        "MIC": 0.25,             # mg/L (EUCAST S <= 0.25-0.5 mg/L)
        "daily_dose": 400.0,     # mg/day (clinical: 400 mg q24h IV)
        "literature_class": "Concentration-Dependent (fAUC/fCmax)",
        "PK": {
            "CL": 12.0,          # L/h (Stass 1998, FDA Avelox label)
            "Vc": 75.0,          # L
            "Q": 20.0,           # L/h
            "Vp": 75.0,          # L (Vss = 150 L ~ 2.1 L/kg; t1/2_beta ~ 10.15 h vs FDA 8-15 h)
            "fu": 0.60,          # 30-50% protein bound (FDA label)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kbind": 0.92,
            "kunbind": 0.90,
            "kdna_gen": 2.60,
            "kdna_rep": 0.20,
            "kkill": 2.90,
            "H": 2.30,
            "Kdna": 0.43,
            "gmax": 0.85,
            "Bmax": 1e9,
        },
    },
    "Clarithromycin": {
        "class": "Macrolide",
        "model_type": "macrolide",
        "cohort": "validation",
        "target_pathogen": "S. pneumoniae / S. aureus",
        "MIC": 0.25,             # mg/L (EUCAST S. pneumoniae S <= 0.25 mg/L)
        "daily_dose": 1000.0,    # mg/day (clinical: 500 mg q12h)
        "literature_class": "Exposure-Dependent (fAUC/MIC)",
        "PK": {
            "CL": 30.0,          # L/h (Chu 1992, FDA Biaxin label)
            "Vc": 120.0,         # L
            "Q": 35.0,           # L/h
            "Vp": 130.0,         # L (Vss = 250 L vs label 200-400 L; t1/2_beta ~ 7.38 h)
            "fu": 0.30,          # ~70% protein bound (label)
            "infusion_duration": 1.0,
        },
        "PD": {
            "kon": 1.20,
            "koff_slow": 0.22,
            "kprot_inhib": 3.20,
            "krep_prot": 0.28,
            "kkill_slow": 0.16,
            "gmax": 0.75,
            "Bmax": 1e9,
        },
    },
}

ALL_DRUGS: Dict[str, Dict[str, Any]] = {**PRIMARY_DRUGS, **EXTERNAL_VALIDATION_DRUGS}

# Backward-compatible export name
mechanistic_drugs_v2 = PRIMARY_DRUGS
