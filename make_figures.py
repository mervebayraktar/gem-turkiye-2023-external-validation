"""Draw Figures 1-8 from the tables written by the analysis scripts.

Run after aci133_analysis.py, gm_uncertainty.py and esrm20_comparison.py.
Writes outputs/figures/Fig1.pdf ... Fig8.pdf.

Inputs (not redistributed; see README "Data access"):
  data/raw/event1_rupture.json, event2_rupture.json, event1..4_grid.xml  (USGS)
  data/raw/boundaries/geoBoundaries-TUR-ADM1_simplified.geojson,
  data/raw/boundaries/geoBoundaries-SYR-ADM0_simplified.geojson         (geoBoundaries)
  data/raw/gem_fragility/structural_fragility_params_SA(0.6).csv        (GEM)
  config/esrm20_fragility_rc.csv  (written by model_adapters.extract_esrm20_rc from ESRM20 v2.1)
Figures use Latin Modern Roman when the TeX Live OpenType files are installed, else a serif font.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager, transforms
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "data/raw"
TABLES = ROOT / "outputs/tables"            # archived copies of the aggregate tables
ENH = ROOT / "outputs/sensitivity"  # written by sensitivity_analyses.py and skill_scores.py
EXPL = ROOT / "outputs/aci133_exploratory"
GMU = ROOT / "outputs/gm_uncertainty"
ESRM = ROOT / "outputs/esrm20_comparison"
OUT = ROOT / "outputs/figures"

NAVY, NAVY_L, ORANGE, GREY = "#1B2F5B", "#8FA3C4", "#C2611A", "#7F7F7F"
DMG = {"N": "#1A9850", "L": "#A6D96A", "M": "#FEE08B", "S": "#E34A33", "C": "#000000"}
SEA, LAND, RUP = "#C9DCEA", "#F4F4F2", "#5A2D82"
GRID = dict(color="#E3E3E3", lw=0.5, zorder=0)


def style():
    family = "serif"
    for d in (Path("/usr/share/texmf/fonts/opentype/public/lm"), Path("/usr/share/texlive/texmf-dist/fonts/opentype/public/lm")):
        files = [d / f for f in ("lmroman10-regular.otf", "lmroman10-bold.otf", "lmroman10-italic.otf")]
        if all(f.exists() for f in files):
            for f in files:
                font_manager.fontManager.addfont(str(f))
            family = "Latin Modern Roman"
            break
    plt.rcParams.update({
        "font.family": family, "mathtext.fontset": "cm", "font.size": 9, "axes.labelsize": 9,
        "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
        "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42, "axes.titlelocation": "left"})


def tab(name):
    """Freshly computed table if the analysis was rerun, else the archived copy."""
    return ENH / name if (ENH / name).exists() else TABLES / name


def letter(ax, t, dx=0.0, dy=1.02):
    ax.text(dx, dy, t, transform=ax.transAxes, ha="left", va="bottom", fontsize=9)


def grid(ax, axis="both"):
    ax.grid(True, axis=axis, **GRID)
    ax.set_axisbelow(True)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.pdf")
    plt.close(fig)
    print("wrote", OUT / f"{name}.pdf")


# ---------------------------------------------------------------- Figure 1
def fig1_workflow():
    fig = plt.figure(figsize=(7.2, 2.25))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-0.5, 181.5); ax.set_ylim(10, 70); ax.axis("off")

    def box(x0, x1, y0, y1, text, ec="black", fc="white", tc="black", lw=0.7):
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec, lw=lw))
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, text, ha="center", va="center", fontsize=8, color=tc, linespacing=1.3)

    def arr(pts):
        xs, ys = zip(*pts)
        if len(pts) > 2:
            ax.plot(xs[:-1], ys[:-1], color="black", lw=0.7)
        ax.annotate("", xy=pts[-1], xytext=pts[-2],
                    arrowprops=dict(arrowstyle="-|>", lw=0.7, color="black", shrinkA=0, shrinkB=0, mutation_scale=7))

    X = [(2, 31), (39, 68), (76, 105), (113, 142), (150, 179)]
    for (a, b), t in zip(X, ["Data", "Building-level linkage", "Fragility models", "Prediction", "Evaluation"]):
        ax.text((a + b) / 2, 66, t, ha="center", va="center", fontsize=8.5, color="#333333")
    box(*X[0], 32, 62, "Damage surveys\nACI 133 (242)\nGaziantep (647)", fc="#F2F2F2")
    box(*X[0], 14, 26, "USGS ShakeMaps", fc="#F2F2F2")
    box(*X[1], 50, 62, "Observed\ndamage state"); box(*X[1], 32, 44, "Building class"); box(*X[1], 14, 26, "Site intensity")
    box(*X[2], 41, 53, "GEM v2026", ec=NAVY, fc="#E8EDF5", tc=NAVY, lw=1.0)
    box(*X[2], 23, 35, "ESRM20", ec=ORANGE, fc="#FBEDE3", tc="#8A3F0C", lw=1.0)
    box(*X[3], 23, 53, "Predicted\ndamage-state\nprobabilities\nand loss")
    box(*X[4], 23, 53, "Comparison\nwith observed\ndamage", lw=1.0)
    arr([(31, 56), (39, 56)]); arr([(31, 38), (39, 38)]); arr([(31, 20), (39, 20)])
    ax.plot([68, 72], [38, 38], color="black", lw=0.7); ax.plot([68, 72], [20, 20], color="black", lw=0.7)
    ax.plot([72, 72], [20, 47], color="black", lw=0.7)
    arr([(72, 47), (76, 47)]); arr([(72, 29), (76, 29)]); arr([(105, 47), (113, 47)]); arr([(105, 29), (113, 29)])
    arr([(142, 38), (150, 38)]); arr([(68, 57.5), (164.5, 57.5), (164.5, 53)])
    save(fig, "Fig1")


# ---------------------------------------------------------------- Figure 2
def _rings(g):
    c = g["coordinates"]
    return c if g["type"] == "Polygon" else [r for p in c for r in p] if g["type"] == "MultiPolygon" else []


def _lines(g):
    t, c = g["type"], g["coordinates"]
    if t == "LineString":
        return [c]
    if t in ("MultiLineString", "Polygon"):
        return c
    return [r for p in c for r in p] if t == "MultiPolygon" else []


def _grid_header(k):
    s = (RAW / f"event{k}_grid.xml").read_text(encoding="utf-8")[:3000]
    e = re.search(r'<event [^>]*magnitude="([\d.]+)"[^>]*lat="([-\d.]+)" lon="([-\d.]+)"', s)
    ext = re.search(r'lon_min="([-\d.]+)" lat_min="([-\d.]+)" lon_max="([-\d.]+)" lat_max="([-\d.]+)"', s)
    return float(e.group(1)), float(e.group(2)), float(e.group(3)), tuple(map(float, ext.groups()))


def fig2_study_area():
    b = pd.read_csv(ROOT / "data/processed/aci133_buildings.csv")
    bnd = RAW / "boundaries"
    tur = json.loads((bnd / "geoBoundaries-TUR-ADM1_simplified.geojson").read_text(encoding="utf-8"))
    syr = json.loads((bnd / "geoBoundaries-SYR-ADM0_simplified.geojson").read_text(encoding="utf-8"))
    code = b.structural_damage_code
    fig = plt.figure(figsize=(7.2, 4.0))
    axb = fig.add_axes([0.075, 0.45, 0.21, 0.45]); ax = fig.add_axes([0.385, 0.11, 0.6, 0.84])
    cnt = code.value_counts().reindex(list("NLMSC")).fillna(0).astype(int)
    axb.bar(range(5), cnt.values, width=0.65, color=[DMG[c] for c in "NLMSC"], ec="#333333", lw=0.6, zorder=2)
    for i, v in enumerate(cnt.values):
        axb.text(i, v + 3, str(v), ha="center", va="bottom", fontsize=7.5)
    axb.set_xticks(range(5)); axb.set_xticklabels(list("NLMSC"))
    axb.set_xlabel("ACI 133 damage code"); axb.set_ylabel("Number of buildings")
    axb.set_ylim(0, 175); grid(axb, "y"); letter(axb, "(a)", dx=-0.3)

    ax.set_facecolor(SEA)
    for gj in (syr, tur):
        for feat in gj["features"]:
            for r in _rings(feat["geometry"]):
                a = np.asarray(r)[:, :2]
                ax.fill(a[:, 0], a[:, 1], fc=LAND, ec="#9E9E9E", lw=0.35, zorder=0)
    mags = {}
    for k in (1, 2, 3, 4):
        m, la, lo, ext = _grid_header(k)
        mags[k] = m
        if k <= 2:
            ax.scatter(lo, la, marker="*", s=120, c=RUP, ec="white", lw=0.6, zorder=6)
        else:
            ax.scatter(lo, la, marker="^", s=40, facecolors="white", edgecolors=RUP, lw=1.1, zorder=6)
        if k == 4:
            x0, y0, x1, y1 = ext
            ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="#444444", lw=0.8, ls=(0, (1.5, 1.5)), zorder=1))
    for k, ls in [(1, "-"), (2, (0, (4, 2)))]:
        for feat in json.loads((RAW / f"event{k}_rupture.json").read_text(encoding="utf-8"))["features"]:
            for ln in _lines(feat["geometry"]):
                a = np.asarray(ln)[:, :2]
                ax.plot(a[:, 0], a[:, 1], color=RUP, lw=1.5, ls=ls, zorder=2)
    dup = b.duplicated(["longitude", "latitude"], keep=False)
    for c in DMG:
        z = b[(code == c) & ~dup]
        ax.scatter(z.longitude, z.latitude, s=20, c=DMG[c], ec="#333333", lw=0.4, zorder=4)
    for _, grp in b[dup].groupby(["longitude", "latitude"], sort=True):
        grp = grp.sort_values("building_id")
        for row, a in zip(grp.itertuples(), np.linspace(0, 2 * np.pi, len(grp), endpoint=False)):
            off = transforms.ScaledTranslation(5 * np.cos(a) / 72, 5 * np.sin(a) / 72, fig.dpi_scale_trans)
            ax.scatter([row.longitude], [row.latitude], s=20, c=DMG[row.structural_damage_code], ec="#333333",
                       lw=0.4, zorder=4, transform=ax.transData + off)
    cities = {"Kahramanmaraş": (36.93, 37.58, "right", -0.08, 0.06), "Gaziantep": (37.38, 37.07, "left", 0.07, -0.02),
              "Antakya": (36.16, 36.20, "left", 0.10, -0.06), "Adıyaman": (38.28, 37.76, "left", 0.06, 0.0),
              "Malatya": (38.31, 38.35, "left", 0.12, -0.10), "Osmaniye": (36.25, 37.07, "right", -0.06, 0.0)}
    for nm, (lo, la, ha, dx, dy) in cities.items():
        ax.plot(lo, la, "s", ms=3, mfc="black", mec="black", zorder=5)
        ax.text(lo + dx, la + dy, nm, ha=ha, va="center", fontsize=7.5, zorder=7)
    ax.text(38.6, 36.0, "SYRIA", fontsize=7.5, color="#555555", ha="center")
    ax.text(35.4, 36.62, "Mediterranean\nSea", fontsize=7.5, color="#3F5F7A", ha="center", style="italic")
    ax.text(37.9, 38.55, "TÜRKİYE", fontsize=7.5, color="#555555", ha="center")
    kmdeg = 111.32 * np.cos(np.deg2rad(37.2)); x0s, y0s = 38.3, 35.82
    ax.plot([x0s, x0s + 50 / kmdeg], [y0s, y0s], color="black", lw=2.2, solid_capstyle="butt", zorder=7)
    ax.text(x0s + 25 / kmdeg, y0s + 0.05, "50 km", ha="center", va="bottom", fontsize=7.5, zorder=7)
    ax.set(xlim=(34.9, 39.3), ylim=(35.7, 38.7)); ax.set_aspect(1 / np.cos(np.deg2rad(37.2)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:.0f}°E"))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:.0f}°N"))
    ax.set_xticks([35, 36, 37, 38, 39]); ax.set_yticks([36, 37, 38]); letter(ax, "(b)")
    h = [Line2D([], [], color=RUP, lw=1.5, label=f"Mw {mags[1]:.1f} rupture"),
         Line2D([], [], color=RUP, lw=1.5, ls=(0, (4, 2)), label=f"Mw {mags[2]:.1f} rupture"),
         Line2D([], [], marker="*", ls="", ms=9, mfc=RUP, mec="white", label="Main-shock epicentres"),
         Line2D([], [], marker="^", ls="", ms=6, mfc="white", mec=RUP, label=f"Mw {mags[3]:.1f} and {mags[4]:.1f} epicentres"),
         Line2D([], [], color="#444444", lw=0.8, ls=(0, (1.5, 1.5)), label="20 Feb ShakeMap extent"),
         Line2D([], [], marker="s", ls="", ms=3.5, mfc="black", mec="black", label="City centre")]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.04, 0.03), fontsize=7.5, ncol=1, handletextpad=0.4, labelspacing=0.35)
    axi = ax.inset_axes([0.008, 0.012, 0.22, 0.22])
    for feat in tur["features"]:
        for r in _rings(feat["geometry"]):
            a = np.asarray(r)[:, :2]
            axi.fill(a[:, 0], a[:, 1], fc="#D0D0D0", ec="none")
    axi.add_patch(Rectangle((34.9, 35.7), 4.4, 3.0, fill=False, ec="#B00000", lw=0.9))
    axi.set(xlim=(25.5, 45.2), ylim=(35.4, 42.4), xticks=[], yticks=[]); axi.set_facecolor("white")
    axi.set_aspect(1 / np.cos(np.deg2rad(39)))
    save(fig, "Fig2")


# ---------------------------------------------------------------- Figure 3
def fig3_calibration():
    c = pd.read_csv(tab("Table_fragility_calibration_primary.csv"), encoding="utf-8-sig")
    fig, ax = plt.subplots(figsize=(3.5, 3.4)); grid(ax)
    ax.fill_between([0, 1], [0, 1], [1, 1], color="#F1F4F9", zorder=0)
    ax.plot([0, 1], [0, 1], color="#555555", lw=0.9, zorder=1)
    ax.text(0.06, 0.93, "GEM under-predicts", fontsize=7.5, color="#555555", style="italic", va="top")
    ax.text(0.94, 0.07, "GEM over-predicts", fontsize=7.5, color="#555555", style="italic", ha="right")
    ax.errorbar(c.predicted_rate, c.observed_rate,
                xerr=[c.predicted_rate - c.pred_ci_low, c.pred_ci_high - c.predicted_rate],
                yerr=[c.observed_rate - c.obs_ci_low, c.obs_ci_high - c.observed_rate],
                fmt="none", ecolor=NAVY, elinewidth=0.9, capsize=2.5, zorder=3)
    ax.plot(c.predicted_rate, c.observed_rate, "o", ms=6.5, mfc=NAVY, mec="white", mew=0.8, zorder=4)
    offs = {"DS1+": (-0.08, 0.03, "right"), "DS2+": (0.07, 0.0, "left"), "DS3+": (0.07, -0.035, "left"), "DS4+": (0.07, 0.0, "left")}
    for r in c.itertuples():
        dx, dy, ha = offs[r.threshold]
        ax.text(r.predicted_rate + dx, r.observed_rate + dy, r.threshold, ha=ha, va="center", fontsize=8)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Predicted exceedance probability (GEM v2026)", ylabel="Observed exceedance frequency")
    ax.set_xticks(np.arange(0, 1.01, 0.2)); ax.set_yticks(np.arange(0, 1.01, 0.2)); ax.set_aspect("equal")
    save(fig, "Fig3")


# ---------------------------------------------------------------- Figure 4
def fig4_im_groups():
    g = pd.read_csv(tab("Table_im_bin_primary.csv"), encoding="utf-8-sig"); x = np.arange(len(g))
    labels = [f"G{i + 1}\n{m:.2f} g" for i, m in enumerate(g.mean_im_g)]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    spec = [("observed_loss", "obs_loss_low", "obs_loss_high", "predicted_loss", "pred_loss_low", "pred_loss_high", "Mean loss ratio"),
            ("observed_ds3plus", "obs_ds3_low", "obs_ds3_high", "predicted_ds3plus", "pred_ds3_low", "pred_ds3_high", "DS3+ frequency or probability")]
    for ax, (o, ol, oh, p, pl, ph, yl), let in zip(axs, spec, "ab"):
        grid(ax, "y")
        ax.bar(x, g[o], width=0.6, color="#D9D9D9", ec="#555555", lw=0.6, zorder=2)
        ax.errorbar(x, g[o], yerr=[g[o] - g[ol], g[oh] - g[o]], fmt="none", ecolor="#333333", elinewidth=0.8, capsize=2.5, zorder=3)
        ax.fill_between(x, g[pl], g[ph], color=NAVY_L, alpha=0.35, lw=0, zorder=3)
        ax.plot(x, g[p], "-o", color=NAVY, ms=5, mfc=NAVY, mec="white", mew=0.7, lw=1.2, zorder=4, clip_on=False)
        ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_xlim(-0.6, len(g) - 0.4)
        ax.set_ylim(-0.04, 1.0); ax.axhline(0, color="#555555", lw=0.6, zorder=2)
        ax.set_ylabel(yl); ax.set_xlabel("SA(0.6 s) group and group mean"); letter(ax, f"({let})")
    h = [Patch(fc="#D9D9D9", ec="#555555", lw=0.6, label="Observed (95% interval)"),
         Line2D([], [], color=NAVY, marker="o", mfc=NAVY, mec="white", lw=1.2, label="GEM v2026"),
         Patch(fc=NAVY_L, alpha=0.35, label="GEM 95% interval")]
    fig.legend(handles=h, loc="upper center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, 1.0), handletextpad=0.4, columnspacing=1.5)
    fig.subplots_adjust(wspace=0.3, top=0.86)
    save(fig, "Fig4")


# ---------------------------------------------------------------- Figure 5
def fig5_score_surfaces():
    s = pd.read_csv(tab("Table_theta_beta_surface.csv"), encoding="utf-8-sig")
    opt = pd.read_csv(tab("Table_theta_beta_optima.csv"), encoding="utf-8-sig").set_index("metric")
    bands = ["#9FB6D6", "#BACBE3", "#D3DEEE", "#E6EDF6", "#F4F7FB", "white"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for ax, (col, name), let in zip(axs, [("brier", "Multiclass Brier score"), ("ranked_probability_score", "Ranked probability score")], "ab"):
        piv = s.pivot(index="beta_scale", columns="theta_scale", values=col); mn, mx = piv.values.min(), piv.values.max()
        lv = np.round(mn + np.array([0.02, 0.06, 0.12, 0.2, 0.3]), 2)
        ax.contourf(piv.columns, piv.index, piv.values, levels=[mn - 1e-6, *lv, mx + 1e-6], colors=bands)
        cs = ax.contour(piv.columns, piv.index, piv.values, levels=lv, colors=NAVY, linewidths=0.6)
        ax.clabel(cs, fmt="%.2f", fontsize=7.5, inline_spacing=3)
        ax.plot(1, 1, "x", ms=7, mew=1.5, color="black", label="Published")
        ax.plot(opt.loc[col, "theta_scale"], opt.loc[col, "beta_scale"], "o", ms=5.5, mfc="white", mec="black", mew=1.2, label="Minimum")
        ax.set_title(f"({let}) {name}", fontsize=9); ax.set_xlabel(r"Multiplier on median, $a_\theta$")
    axs[0].set_ylabel(r"Multiplier on dispersion, $a_\beta$")
    axs[1].legend(loc="upper right", fontsize=7.5, frameon=True, fancybox=False, edgecolor="none", framealpha=0.85, handletextpad=0.3)
    fig.subplots_adjust(wspace=0.1)
    save(fig, "Fig5")


# ---------------------------------------------------------------- Figure 6
def fig6_esrm20_vs_gem():
    det = pd.read_csv(ESRM / "Table_esrm20_vs_gem_baseline.csv").set_index("model")
    mc = pd.read_csv(ESRM / "Table_esrm20_vs_gem_gm_uncertainty.csv")
    n = int(det.loc["GEM v2026", "n"]); ks = [1, 2, 3, 4]; z = 1.96
    obs = np.array([det.loc["GEM v2026", f"obs_DS{k}plus"] for k in ks])
    lo_o = (obs + z**2 / (2 * n) - z * np.sqrt(obs * (1 - obs) / n + z**2 / (4 * n**2))) / (1 + z**2 / n)   # Wilson
    hi_o = (obs + z**2 / (2 * n) + z * np.sqrt(obs * (1 - obs) / n + z**2 / (4 * n**2))) / (1 + z**2 / n)
    fig, ax = plt.subplots(figsize=(3.5, 2.9)); grid(ax, "y"); xs = np.arange(4)
    ax.errorbar(xs, obs, yerr=[obs - lo_o, hi_o - obs], fmt="o", ms=5.5, color="black", capsize=0, lw=1.0, zorder=4, label="Observed")
    for off, model, key, col, mk in [(-0.24, "GEM v2026", "gem", NAVY, "s"), (0.24, "ESRM20", "esrm20", ORANGE, "D")]:
        d = np.array([det.loc[model, f"pred_DS{k}plus"] for k in ks]); q = mc[mc.model == key].set_index("metric")
        lo = np.array([q.loc[f"pred_DS{k}plus", "q025"] for k in ks]); hi = np.array([q.loc[f"pred_DS{k}plus", "q975"] for k in ks])
        ax.vlines(xs + off, lo, hi, color=col, lw=2.6, alpha=0.45, zorder=2)
        ax.plot(xs + off, d, mk, ms=5.5, color=col, zorder=3, label=model)
    ax.set_xticks(xs); ax.set_xticklabels(["DS1+", "DS2+", "DS3+", "DS4+"]); ax.set_ylabel("Share of buildings")
    ax.set_ylim(0, 1.0); ax.set_xlim(-0.55, 3.55); ax.set_xlabel("Damage-state threshold")
    ax.legend(loc="upper right", fontsize=7.5, frameon=True, fancybox=False, edgecolor="none", framealpha=0.9, handletextpad=0.3, borderaxespad=0.3)
    save(fig, "Fig6")


# ---------------------------------------------------------------- Figure 7
def _max_im(s):
    return max(float(v) for v in re.findall(r"[\d.]+(?:e-?\d+)?", s.replace("np.float64", "")))


def fig7_fragility_curves():
    p = pd.read_csv(ESRM / "pairs_baseline.csv")
    p["gem_x"] = p.gem_im.apply(_max_im); p["esrm_x"] = p.esrm20_im.apply(_max_im)
    gem = pd.read_csv(RAW / "gem_fragility/structural_fragility_params_SA(0.6).csv").set_index("Taxonomy")
    esr = pd.read_csv(ROOT / "config/esrm20_fragility_rc.csv").set_index("Typology")
    classes = [("CR/LFINF/CDH+ERH/H:6/RES", "CR/LFINF/CDH+ERH/H:6", "CR_LFINF-CDH-20_H6", "high code"),
               ("CR/LFINF/CDM+ERM/H:6/RES", "CR/LFINF/CDM+ERM/H:6", "CR_LFINF-CDM-20_H6", "moderate code")]
    shades = {"gem": ["#B8C6DD", "#7F97BE", "#46679C", "#1B2F5B"], "esrm": ["#F3C9A9", "#E59A63", "#C2611A", "#7A3A0C"]}
    mk = ["o", "s", "^", "D"]
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4), sharey=True)
    for j, (gcls, gkey, ecls, title) in enumerate(classes):
        d0 = p[p.gem_class == gcls].copy()
        rows = [("gem_x", shades["gem"], gem.loc[gkey, [f"Median_DS{k}" for k in range(1, 5)]].to_numpy(float),
                 gem.loc[gkey, [f"Beta_DS{k}" for k in range(1, 5)]].to_numpy(float), "SA(0.6 s) (g)", 4.0, "GEM v2026"),
                ("esrm_x", shades["esrm"], esr.loc[ecls, [f"Median_DS{k}" for k in range(1, 5)]].to_numpy(float),
                 np.full(4, float(esr.loc[ecls, "Beta"])), "SA(1.0 s) (g)", 2.5, "ESRM20")]
        for i, (xcol, sh, med, beta, xlab, xmax, mname) in enumerate(rows):
            ax = axs[i, j]; grid(ax)
            xx = np.linspace(0.005, xmax, 400)
            for k in range(4):
                ax.plot(xx, norm.cdf(np.log(xx / med[k]) / beta[k]), color=sh[k], lw=1.6, zorder=2)
            d = d0.sort_values(xcol)
            for gi in np.array_split(np.arange(len(d)), 3):        # three equal-count IM groups
                sub = d.iloc[gi]; xm = sub[xcol].median()
                for k in range(4):
                    ax.plot(xm + (k - 1.5) * 0.025 * xmax, (sub.observed_ds >= k + 1).mean(), mk[k], ms=6,
                            mfc=sh[k], mec="black", mew=0.6, zorder=4)
            ax.plot(d[xcol], np.full(len(d), -0.035), "|", color="#555555", ms=5, mew=0.6, clip_on=False, zorder=3)
            ax.set_xlim(0, xmax); ax.set_ylim(-0.06, 1.02); ax.set_xlabel(xlab)
            if j == 0:
                ax.set_ylabel("Probability of exceedance")
            ax.set_title(f"({'abcd'[2 * i + j]}) {mname}, {title} (n = {len(d)})", fontsize=8.5)
    h = [Line2D([], [], color="#7F7F7F", lw=1.6, label="Model fragility curve"),
         *[Line2D([], [], marker=mk[k], ls="", ms=6, mfc="#BDBDBD", mec="black", mew=0.6, label=f"Observed DS{k + 1}+") for k in range(4)],
         Line2D([], [], marker="|", ls="", color="#555555", ms=6, label="Building IM")]
    fig.legend(handles=h, loc="upper center", ncol=6, fontsize=7.5, bbox_to_anchor=(0.5, 1.0), handletextpad=0.3, columnspacing=1.2)
    fig.subplots_adjust(hspace=0.42, wspace=0.08, top=0.9)
    save(fig, "Fig7")


# ---------------------------------------------------------------- Figure 8
def fig8_uncertainty_sources():
    gm = pd.read_csv(GMU / "Table_gm_uncertainty_summary.csv"); gm = gm[gm.metric == "B"]
    def gmrow(case, variant):
        r = gm[(gm.case == case) & (gm.variant == variant)].iloc[0]
        return (r.q025, r.mc_median, r.q975)
    tax = pd.read_csv(tab("Table_common_sample_taxonomy.csv"), encoding="utf-8-sig")
    tax = tax[tax.comparison == "nearest_all_taxonomies"].set_index("scenario").bias_pred_obs
    boot = pd.read_csv(tab("Table_bootstrap_sensitivity.csv"), encoding="utf-8-sig").set_index("bootstrap_scheme")
    met = pd.read_csv(EXPL / "metrics.csv", encoding="utf-8-sig")
    met = met[(met.scenario == "lfinf__baseline__exact") & (met.event_scope == "two_main_events") & (met.method == "vulnerability_max")]
    b_c4 = float(met[met.damage_mapping == "code_C_as_DS4"].bias_pred_obs.iloc[0])
    b_c3 = float(met[met.damage_mapping == "code_C_as_DS3"].bias_pred_obs.iloc[0])
    def bs(scheme):
        r = boot.loc[scheme]
        return (1 / r.ci_high, 1 / r.observed_over_predicted, 1 / r.ci_low)
    groups = [("Ground\nmotion", [("int", gmrow("primary_109", v)) for v in ("spatial", "independent", "shared")]),
              ("Building\nclass", [("cls", None), ("int", gmrow("common91__lfinf__baseline__nearest", "spatial"))]),
              ("Sampling", [("int", bs("building")), ("int", bs("0.1_degree_spatial_block"))]),
              ("Damage\ncode C", [("two", (b_c4, b_c3))])]
    cls_pts = [(s, d, float(tax[f"{s.lower()}__{d}__nearest"])) for s in ("LFINF", "LFM", "LWAL") for d in ("lower", "baseline")]
    mk = {"LFINF": "o", "LFM": "s", "LWAL": "^"}
    fig, ax = plt.subplots(figsize=(7.2, 3.0)); y = 0.0; seps = []
    ax.grid(True, axis="x", **GRID); ax.set_axisbelow(True)
    for gi, (name, items) in enumerate(groups):
        ys = []
        for kind, d in items:
            if kind == "int":
                lo, mid, hi = d
                ax.plot([lo, hi], [y, y], color=NAVY_L, lw=3.0, solid_capstyle="butt", zorder=2)
                ax.plot(mid, y, "o", ms=5, mfc="white", mec=NAVY, mew=1.2, zorder=3)
            elif kind == "cls":
                vals = [v for *_, v in cls_pts]
                ax.plot([min(vals), max(vals)], [y, y], color=NAVY, lw=0.6, zorder=2)
                for sysn, des, v in cls_pts:   # baseline and upper coincide on this set
                    ax.plot(v, y, mk[sysn], ms=5.5, mfc=NAVY if des == "lower" else "white", mec=NAVY, mew=1.1, zorder=3)
            else:
                ax.plot([d[0]], [y], "D", ms=5, mfc=NAVY, mec=NAVY, zorder=3)
                ax.plot([d[1]], [y], "D", ms=5, mfc="white", mec=NAVY, mew=1.1, zorder=3)
            ys.append(y); y -= 0.8
        ax.text(-0.015, np.mean(ys), name, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.5)
        if gi < len(groups) - 1:
            seps.append(y + 0.8 - 0.65)
        y -= 0.5
    ylast = y + 0.5 + 0.8
    for sp in seps:
        ax.axhline(sp, color="#BDBDBD", lw=0.5, zorder=1)
    ax.axvline(1.0, color="black", lw=0.8, zorder=1); ax.axvline(b_c4, color=GREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.set_xscale("log"); ax.set_xlim(0.03, 1.25); ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1.0])
    ax.set_xticklabels(["0.05", "0.1", "0.2", "0.5", "1"]); ax.minorticks_off()
    ax.set_ylim(ylast - 0.6, 0.6); ax.set_yticks([])
    ax.set_xlabel(r"Predicted-to-observed loss ratio $B$ (log scale)")
    h = [Line2D([], [], color=NAVY_L, lw=3.0, label="95% range"),
         Line2D([], [], marker="o", ls="", ms=5, mfc="white", mec=NAVY, label="Median"),
         Line2D([], [], marker="o", ls="", ms=5, mfc=NAVY, mec=NAVY, label="LFINF"),
         Line2D([], [], marker="s", ls="", ms=5, mfc=NAVY, mec=NAVY, label="LFM"),
         Line2D([], [], marker="^", ls="", ms=5, mfc=NAVY, mec=NAVY, label="LWAL")]
    fig.legend(handles=h, loc="lower center", ncol=5, fontsize=7.5, bbox_to_anchor=(0.55, 0.0), handletextpad=0.4, columnspacing=1.6)
    fig.subplots_adjust(left=0.13, right=0.97, top=0.97, bottom=0.25)
    save(fig, "Fig8")


def main():
    style()
    for f in (fig1_workflow, fig2_study_area, fig3_calibration, fig4_im_groups, fig5_score_surfaces,
              fig6_esrm20_vs_gem, fig7_fragility_curves, fig8_uncertainty_sources):
        f()


if __name__ == "__main__":
    main()
