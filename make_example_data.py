#!/usr/bin/env python3
"""
Write FAKE example LMEM results files for network_plot.py (no real results).

Same columns as the lipid x RBANS and lipid x regional MRI results exported by
the PreventE4 R scripts; estimates and p values are random.

Run:  python3 make_example_data.py [outdir]     (default ./example_data)
"""
import os
import sys

import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)
OUT = sys.argv[1] if len(sys.argv) > 1 else "example_data"
os.makedirs(OUT, exist_ok=True)

LIPIDS = ["DHA", "X4.HDHA", "X17.HDHA", "X21.HDHA", "EPA", "X5.HEPE", "LXA5",
          "DPA", "X14.HDPA", "X17.HDPA", "AA", "Adrenic.acid", "X5.HETE",
          "X11.HETE", "X12.HETE", "X15.HETE", "X14.15.EET", "X5.6.DiHET",
          "X11.12.DiHET", "X14.15.DiHET", "Linoleic.Acid",
          "Dihomo.y.linolenic.Acid", "X9.HODE", "X13.HODE", "X9.OxoODE",
          "X13.OxoODE", "X9.10.EpOME", "X12.13.EpOME", "X9.10.DiHOME",
          "X12.13.DiHOME"]
CSF_LIPIDS = ["DHA", "EPA", "LXA5", "DPA", "AA", "X5.HETE", "X11.HETE",
              "X12.HETE", "X15.HETE", "X14.15.DiHET", "X9.HODE", "X13.HODE",
              "X9.OxoODE", "X13.OxoODE", "X9.10.EpOME", "X12.13.EpOME",
              "X9.10.DiHOME", "X12.13.DiHOME"]
RATIOS = ["DHA/AA", "EPA/AA", "DPA/AA", "EPA/DHA", "DPA/EPA", "LXA5/EPA",
          "5-HEPE/EPA"]
CSF_RATIOS = ["DHA/AA", "EPA/AA", "DPA/AA", "EPA/DHA", "DPA/EPA", "LXA5/EPA"]
RBANS = ["Total scale", "Immediate memory", "Visuospatial", "Language",
         "Attention", "Delayed memory"]
MRI = {"hippocampal": ["Bilateral hippocampus", "Bilateral CA1",
                       "Bilateral CA23DG", "Bilateral subiculum",
                       "Bilateral parahippocampal"],
       "prefrontal": ["Caudal anterior cingulate", "Rostral anterior cingulate",
                      "Caudal middle frontal", "Rostral middle frontal",
                      "Superior frontal", "Pars orbitalis",
                      "Lateral orbitofrontal", "Medial orbitofrontal",
                      "Pars opercularis", "Pars triangularis"],
       "language": ["Pars opercularis", "Pars triangularis",
                    "Superior temporal", "Banks of STS", "Middle temporal",
                    "Temporal pole", "Supramarginal", "Inferior parietal"]}
N = {"Plasma": (120, 450), "CSF": (50, 190)}     # fake N_subjects, N_obs


def preds(matrix):
    lip = LIPIDS if matrix == "Plasma" else CSF_LIPIDS
    rat = RATIOS if matrix == "Plasma" else CSF_RATIOS
    return [("Individual lipid", p) for p in lip] + [("Ratio", p) for p in rat]


def stats(scale):
    est = rng.normal(0, scale)
    se = abs(rng.normal(scale, scale / 4))
    t = est / se
    p = float(min(1.0, 2 * np.exp(-0.717 * abs(t) - 0.416 * t * t)))
    return est, se, t, p


def rows(outcome_key, outcomes, unit_of, scale_of, extra=None):
    out = []
    for mx in ("Plasma", "CSF"):
        ns, no = N[mx]
        for ptype, p in preds(mx):
            for o in outcomes:
                for term in ("L", "L:Time_yr"):
                    sc = scale_of(o) * (0.4 if term == "L:Time_yr" else 1)
                    est, se, t, pv = stats(sc)
                    r = dict(matrix=mx, predictor_type=ptype, predictor=p,
                             predictor_label=p, **{outcome_key: o},
                             model="m4", stratum="all",
                             carry="measured_plus_LOCF",
                             rhs="L * Time_yr + covariates", term=term,
                             estimate=est, SE=se, ci_low=est - 1.96 * se,
                             ci_high=est + 1.96 * se, p=pv,
                             df=float(rng.integers(100, 600)), t_lmer=t,
                             N_obs=no, N_subjects=ns, singular=False,
                             converged=True, est_source="rlmer",
                             p_source="lmerTest Satterthwaite",
                             fdr_family=ptype, q=np.nan, n_tests_fdr=np.nan)
                    if unit_of:
                        r["unit"] = unit_of(o)
                    if extra:
                        r.update(extra)
                    out.append(r)
    return pd.DataFrame(out)


rb = rows("outcome", RBANS, None, lambda o: 1.0)
rb.to_csv(f"{OUT}/Lipid_x_RBANS_LMEM_results.csv", index=False)
for rs, regs in MRI.items():
    vol = rs == "hippocampal"
    d = rows("region", regs, lambda o: "mm3" if vol else "mm",
             lambda o: 25.0 if vol else 0.01,
             extra=dict(region_set=rs, hemisphere="bilateral"))
    d.to_csv(f"{OUT}/Lipid_x_RegionalMRI_LMEM_results_{rs}.csv", index=False)
print("wrote fake example files to", OUT)
