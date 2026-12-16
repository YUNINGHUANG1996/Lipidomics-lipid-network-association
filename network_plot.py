#!/usr/bin/env python3
"""
PreventE4 lipid -> clinical outcome "network" plots.

Lipid families (DHA / EPA / DPA / AA / LA + metabolites, ratios) on the left,
outcomes on the right (6 RBANS indexes, or 21 regional MRI measures). One line
per lipid x outcome pair with p < 0.1:
  red = positive estimate, blue = negative; solid = p < 0.05, dashed = 0.05-0.1;
  on the lipid x Time plots, line width is proportional to |estimate|.

Input: the LMEM results CSVs from the lipid x RBANS / lipid x regional MRI R
scripts (columns: matrix, predictor, outcome or region, unit (MRI), model,
term, estimate, p, N_subjects).

Run:
  python3 network_plot.py --rbans Lipid_x_RBANS_LMEM_results.csv --outdir out
  python3 network_plot.py --mri hippocampal.csv,prefrontal.csv,language.csv --outdir out
  python3 network_plot.py --rbans R.csv --mri M.csv --model m4
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path

MODEL = "m4"   # main model; change with --model (e.g. m6_DHA, m7_E4)

FAMILIES = [
    ("DHA + metabolites", ["DHA", "X4.HDHA", "X17.HDHA", "X21.HDHA"]),
    ("EPA + metabolites", ["EPA", "X5.HEPE", "LXA5"]),
    ("DPA + metabolites", ["DPA", "X14.HDPA", "X17.HDPA"]),
    ("AA + metabolites",  ["AA", "Adrenic.acid", "X5.HETE", "X11.HETE", "X12.HETE", "X15.HETE",
                           "X14.15.EET", "X5.6.DiHET", "X11.12.DiHET", "X14.15.DiHET"]),
    ("LA + metabolites",  ["Linoleic.Acid", "Dihomo.y.linolenic.Acid", "X9.HODE", "X13.HODE",
                           "X9.OxoODE", "X13.OxoODE", "X9.10.EpOME", "X12.13.EpOME",
                           "X9.10.DiHOME", "X12.13.DiHOME"]),
    ("Ratios",            ["DHA/AA", "EPA/AA", "DPA/AA", "EPA/DHA", "DPA/EPA", "LXA5/EPA", "5-HEPE/EPA"]),
]
# Not shown: Linolenic acid, Stearidonic acid, Oleic acid, Palmitic acid

RBANS_GROUPS = [(None, ["Total scale", "Immediate memory", "Visuospatial",
                        "Language", "Attention", "Delayed memory"])]

MRI_GROUPS = [
    ("Hippocampal\n(volume)", ["Bilateral hippocampus", "Bilateral CA1", "Bilateral CA23DG",
                               "Bilateral subiculum", "Bilateral parahippocampal"]),
    ("Prefrontal\n(thickness)", ["Caudal anterior cingulate", "Rostral anterior cingulate",
                                 "Caudal middle frontal", "Rostral middle frontal", "Superior frontal",
                                 "Pars orbitalis", "Lateral orbitofrontal", "Medial orbitofrontal"]),
    ("Language\n(thickness)", ["Pars opercularis", "Pars triangularis", "Superior temporal",
                               "Banks of STS", "Middle temporal", "Temporal pole",
                               "Supramarginal", "Inferior parietal"]),
]

RED, BLUE = "#c62828", "#1565c0"
LW_MAX = 5.0   # width of the line with the largest |estimate|

def lipid_label(p):
    special = {"Linoleic.Acid": "LA", "Dihomo.y.linolenic.Acid": "DGLA", "Adrenic.acid": "Adrenic acid"}
    if p in special:
        return special[p]
    import re
    if p.startswith("X"):
        p = p[1:]
    p = re.sub(r"(\d)\.(\d)", r"\1,\2", p).replace(".", "-")
    return p.replace("Oxo", "oxo")

def outcome_label(o):
    o = o.replace("Bilateral ", "").replace("CA23DG", "CA2/3/DG")
    return o[0].upper() + o[1:]

def draw_panel(ax, d, title, groups, width_scale=None, unit_col=None):
    # ---- left: lipid families ----
    avail = set(d["predictor"])
    ys, boxes, y = {}, [], 0.0
    for fam, preds in FAMILIES:
        preds = [p for p in preds if p in avail]
        if not preds:
            continue
        y0 = y
        for p in preds:
            ys[p] = y
            y -= 1
        boxes.append((fam, y0, y + 1))
        y -= 0.9
    ymin = y + 0.9
    LX, RX = 0.0, 1.0
    for fam, a, b in boxes:
        ax.add_patch(FancyBboxPatch((LX - 0.035, b - 0.45), 0.035, a - b + 0.9,
                     boxstyle="round,pad=0,rounding_size=0.01", fc="#f3f3f3", ec="#555", lw=0.9))
        ax.text(LX - 0.56, (a + b) / 2, fam.replace(" + ", "\n+ "), ha="center", va="center",
                fontsize=9, fontweight="bold")
    for p, yy in ys.items():
        ax.text(LX - 0.045, yy, lipid_label(p), ha="right", va="center", fontsize=7.5)

    # ---- right: outcomes ----
    oy = {}
    single = len(groups) == 1 and groups[0][0] is None
    if single:  # RBANS: 6 separate boxes spread over the height
        outs = groups[0][1]
        for o, yy in zip(outs, np.linspace(0, ymin, len(outs) + 2)[1:-1]):
            oy[o] = yy
            ax.add_patch(FancyBboxPatch((RX, yy - 0.9), 0.035, 1.8,
                         boxstyle="round,pad=0,rounding_size=0.01", fc="#f3f3f3", ec="#555", lw=0.9))
            ax.text(RX + 0.05, yy, o, ha="left", va="center", fontsize=9, fontweight="bold")
    else:       # MRI: grouped boxes
        n = sum(len(r) for _, r in groups) + 0.9 * (len(groups) - 1)
        step = (-ymin) / (n - 1)
        yy = 0.0
        for g, regs in groups:
            y0 = yy
            for r in regs:
                oy[r] = yy
                yy -= step
            a, b = y0, yy + step
            ax.add_patch(FancyBboxPatch((RX, b - 0.45 * step), 0.035, a - b + 0.9 * step,
                         boxstyle="round,pad=0,rounding_size=0.01", fc="#f3f3f3", ec="#555", lw=0.9))
            ax.text(RX + 0.68, (a + b) / 2, g, ha="center", va="center", fontsize=9, fontweight="bold")
            yy -= 0.9 * step
        for o, yy in oy.items():
            ax.text(RX + 0.045, yy, outcome_label(o), ha="left", va="center", fontsize=7.5)

    # ---- lines (p < 0.1), weakest first so strongest is on top ----
    n_lines = 0
    for _, r in d.sort_values("p", ascending=False).iterrows():
        if r["p"] >= 0.1 or r["predictor"] not in ys or r["outcome"] not in oy:
            continue
        y1, y2 = ys[r["predictor"]], oy[r["outcome"]]
        path = Path([(LX, y1), (LX + 0.4, y1), (RX - 0.4, y2), (RX, y2)],
                    [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
        if width_scale is None:
            lw = 1.8 if r["p"] < 0.05 else 1.3
        else:
            u = r[unit_col] if unit_col else "all"
            lw = max(0.5, LW_MAX * abs(r["estimate"]) / width_scale[u])
        ax.add_patch(PathPatch(path, fc="none", ec=RED if r["estimate"] > 0 else BLUE, lw=lw,
                               ls="-" if r["p"] < 0.05 else (0, (3, 2)), alpha=0.9))
        n_lines += 1
    ax.set_xlim(-0.72, 1.8 if not single else 1.42)
    ax.set_ylim(ymin - 1, 1.2)
    ax.axis("off")
    ax.set_title(title, fontsize=12, fontweight="bold")
    return n_lines


def network_plot(df, groups, term, suptitle, outfile, width_by_estimate=False,
                 unit_col=None, unit_labels=None, footnote=""):
    sub = df[(df["model"] == MODEL) & (df["term"] == term)]
    width_scale = None
    if width_by_estimate:
        sig = sub[sub["p"] < 0.1].copy()
        sig["_u"] = sig[unit_col] if unit_col else "all"
        width_scale = sig.groupby("_u")["estimate"].apply(lambda x: x.abs().max()).to_dict()

    fig, axes = plt.subplots(1, 2, figsize=(16 if unit_col else 15, 12),
                             gridspec_kw=dict(wspace=0.55))
    for ax, mx in zip(axes, ["Plasma", "CSF"]):
        d = sub[sub["matrix"] == mx]
        n_subj = int(d["N_subjects"].max())
        k = draw_panel(ax, d, f"{mx} (N={n_subj})", groups, width_scale, unit_col)
        print(f"{mx}: {k} lines with p < 0.1")
    fig.suptitle(suptitle, fontsize=13, y=0.985)

    # sign / p legend
    h = [Line2D([], [], c=RED, lw=1.8), Line2D([], [], c=BLUE, lw=1.8),
         Line2D([], [], c="k", lw=1.6), Line2D([], [], c="k", lw=1.6, ls=(0, (3, 2)))]
    fig.legend(h, ["Positive estimate", "Negative estimate", "p < 0.05", "0.05 ≤ p < 0.1"],
               loc="lower center", ncol=4, frameon=False, fontsize=10)
    # width legend(s)
    if width_scale:
        keys = sorted(width_scale, key=lambda u: u != "mm3")
        x0 = 0.5 - 0.25 * (len(keys) - 1) / 2
        for i, u in enumerate(keys):
            mx_ = width_scale[u]
            vals = [float(f"{v:.2g}") for v in (mx_ / 4, mx_ / 2, mx_)]
            hh = [Line2D([], [], c="#555", lw=LW_MAX * v / mx_) for v in vals]
            name, unit = unit_labels[u]
            fig.legend(hh, [f"{v:g}" for v in vals], title=f"|Estimate|, {name} ({unit} per SD)",
                       loc="lower center", bbox_to_anchor=(x0 + 0.25 * i, 0.055), ncol=3,
                       frameon=False, fontsize=8.5, title_fontsize=8.5)
    fig.text(0.5, 0.035, "p from lmerTest (Satterthwaite); per-SD lipid, covariate-adjusted. "
             + footnote + "Lines drawn only for p < 0.1.", ha="center", fontsize=8.5, color="#444")
    fig.subplots_adjust(left=0.06, right=0.94, top=0.93, bottom=0.115 if width_scale else 0.07)
    fig.savefig(outfile, dpi=200)
    print("saved", outfile)
    plt.close(fig)

MRI_FOOT = ("Volumes also ICV-adjusted. Pars opercularis/triangularis shown "
            "once, under Language. ")


def load_mri(paths):
    mri = pd.concat([pd.read_csv(p) for p in paths.split(",")])
    mri["outcome"] = mri["region"]
    # pars opercularis / triangularis are in both the prefrontal and language
    # region sets (same fit): keep one copy
    return mri.drop_duplicates(["matrix", "predictor", "region", "model", "term"])


def check(name, d):
    preds = sorted(d["predictor"].unique())
    print(f"{name}: {len(d)} rows, {len(preds)} predictors")
    if "predictor_type" in d and (len(preds) <= 7 or
                                  "Individual lipid" not in set(d["predictor_type"])):
        print(f"  WARNING: {name} file looks like it only holds ratios ({preds}); "
              "point it at the full results file to get the individual lipids.")


def main():
    global MODEL
    ap = argparse.ArgumentParser(description="Lipid -> RBANS / MRI network plots")
    ap.add_argument("--rbans", help="lipid x RBANS LMEM results CSV")
    ap.add_argument("--mri", help="lipid x regional MRI LMEM results CSV(s), comma-separated")
    ap.add_argument("--outdir", default="network_plots")
    ap.add_argument("--model", default=MODEL)
    a = ap.parse_args()
    if not (a.rbans or a.mri):
        ap.error("give --rbans and/or --mri")
    MODEL = a.model
    os.makedirs(a.outdir, exist_ok=True)
    if a.rbans:
        rbans = pd.read_csv(a.rbans)
        check("RBANS", rbans)
        network_plot(rbans, RBANS_GROUPS, "L:Time_yr",
                     f"Baseline lipid \u00d7 Time \u2192 RBANS change ({MODEL}, L:Time)",
                     os.path.join(a.outdir, "Lipid_RBANS_network_slope_width.png"),
                     width_by_estimate=True, unit_labels={"all": ("RBANS", "points/yr")})
        network_plot(rbans, RBANS_GROUPS, "L",
                     f"Lipid \u2192 RBANS level ({MODEL}, L main effect)",
                     os.path.join(a.outdir, "Lipid_RBANS_network_baseline.png"))
    if a.mri:
        mri = load_mri(a.mri)
        check("MRI", mri)
        network_plot(mri, MRI_GROUPS, "L:Time_yr",
                     f"Baseline lipid \u00d7 Time \u2192 regional MRI change ({MODEL}, L:Time)",
                     os.path.join(a.outdir, "Lipid_MRI_network_slope_width.png"),
                     width_by_estimate=True, unit_col="unit",
                     unit_labels={"mm3": ("Hippocampal volume", "mm\u00b3/yr"),
                                  "mm": ("Cortical thickness", "mm/yr")},
                     footnote=MRI_FOOT)
        network_plot(mri, MRI_GROUPS, "L",
                     f"Lipid \u2192 regional MRI level ({MODEL}, L main effect)",
                     os.path.join(a.outdir, "Lipid_MRI_network_baseline.png"),
                     footnote=MRI_FOOT)


if __name__ == "__main__":
    main()
