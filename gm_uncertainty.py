"""Propagate USGS ShakeMap ground-motion uncertainty into the GEM v2026 comparison.

For each analysed building and each main shock, ShakeMap gives the conditional
median ln(IM) (grid.xml) and its conditional standard deviation (uncertainty.xml).
Realisations are drawn as

    ln IM_ie = ln IM_ie(median) + sigma_ie * eps_ie

and, as in the deterministic analysis, the maximum over the two main shocks is
used for each building.  The building-to-building correlation of eps within one
event follows Jayaram and Baker (2009), rho(h) = exp(-3 h / b).  Because the
analysed classes use different IMs (78% SA(0.6 s)), one field per event is drawn
with the SA(0.6 s) range b = 8.5 + 17.2*0.6 km and applied to every IM; this
assumes full cross-IM correlation at a site.

Three dependence variants bracket the unknown correlation structure:
  spatial      - spatially correlated within event, independent between events (main case)
  independent  - no spatial correlation (narrowest aggregate spread)
  shared       - spatially correlated and identical eps for both events (widest)

Run after aci133_analysis.py, which writes outputs/aci133_exploratory/building_results.csv.
Outputs go to outputs/gm_uncertainty/.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

from aci133_analysis import DLR, IM_FIELDS, load_fragilities
from fragility_tools import score_states, state_probabilities
from pipeline import read_grid, read_model, sample_grid

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "data/raw"
RESULTS = ROOT / "outputs/aci133_exploratory/building_results.csv"
BUILDINGS = ROOT / "data/processed/aci133_buildings.csv"
OUT = ROOT / "outputs/gm_uncertainty"

MAIN_EVENTS = ["event1", "event2"]
N_REAL = 2000
SEED = 20230929
JB_RANGE_KM = 8.5 + 17.2 * 0.6          # Jayaram & Baker (2009), case 1, T = 0.6 s
STD_FIELDS = {"PGA": "STDPGA", "SA(0.3)": "STDPSA03", "SA(0.6)": "STDPSA06", "SA(1.0)": "STDPSA10"}


def haversine_km(lat, lon):
    lat, lon = np.radians(lat), np.radians(lon)
    dlat = lat[:, None] - lat[None, :]
    dlon = lon[:, None] - lon[None, :]
    a = np.sin(dlat / 2) ** 2 + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin(dlon / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def correlation_factor(lat, lon, range_km):
    """Matrix square root of the spatial correlation matrix.

    Buildings at identical coordinates give a singular matrix, so an eigen
    decomposition with negative round-off eigenvalues set to zero is used.
    """
    corr = np.exp(-3.0 * haversine_km(lat, lon) / range_km)
    w, v = np.linalg.eigh(corr)
    return v * np.sqrt(np.clip(w, 0, None))


def site_sigma(buildings: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for event in MAIN_EVENTS:
        grid, units, _ = read_grid(RAW / f"{event}_uncertainty.xml")
        for imt, field in STD_FIELDS.items():
            if units.get(field) != "ln(g)":
                raise ValueError(f"{event}: unexpected units for {field}: {units.get(field)}")
            rows.append(pd.DataFrame({"building_id": buildings.building_id.astype(str),
                                      "event_key": event, "imt": imt,
                                      "sigma_ln": sample_grid(grid, field, buildings.latitude,
                                                              buildings.longitude)}))
    return pd.concat(rows, ignore_index=True)


def setup(sample: pd.DataFrame, sigma: pd.DataFrame, ims: pd.DataFrame):
    """Arrays for the analysed buildings: median IM and sigma per event, functions."""
    model = read_model(RAW / "gem_vulnerability_structural.xml")
    fragility = load_fragilities()
    med = np.zeros((len(sample), len(MAIN_EVENTS)))
    sig = np.zeros_like(med)
    im_lookup = ims.set_index(["building_id", "event_key", "imt"]).im_g
    sig_lookup = sigma.set_index(["building_id", "event_key", "imt"]).sigma_ln
    funcs, frags = [], []
    for i, b in enumerate(sample.itertuples()):
        for j, e in enumerate(MAIN_EVENTS):
            med[i, j] = im_lookup.loc[(str(b.building_id), e, b.imt)]
            sig[i, j] = sig_lookup.loc[(str(b.building_id), e, b.imt)]
        funcs.append(model[b.taxonomy])
        frags.append(fragility[(b.taxonomy.rsplit("/", 1)[0], b.imt)])
    if not (np.isfinite(med).all() and np.isfinite(sig).all()):
        raise ValueError("Missing median IM or sigma for an analysed building")
    return med, sig, funcs, frags


def evaluate_realisation(x, funcs, frags, y):
    """Metrics for one vector of maximum IMs (one value per building)."""
    n = len(x)
    pred = np.empty(n)
    clamped = 0
    exc = np.empty((n, 4))
    for i in range(n):
        f = funcs[i]
        if x[i] < f["x"][0] or x[i] > f["x"][-1]:
            clamped += 1
        pred[i] = np.interp(x[i], f["x"], f["mean"])     # clamp at the XML domain edges
        exc[i] = norm.cdf((np.log(x[i]) - np.log(frags[i]["median"])) / frags[i]["beta"])
    exc = np.minimum.accumulate(exc, axis=1)
    p = state_probabilities(exc)
    yloss = np.vectorize(DLR.get)(y).astype(float)
    s = score_states(p, y)
    out = {"B": pred.sum() / yloss.sum(),
           "rmse": float(np.sqrt(np.mean((pred - yloss) ** 2))),
           "spearman": float(spearmanr(yloss, pred).statistic),
           "brier": s["brier"], "rps": s["ranked_probability_score"],
           "clamped_fraction": clamped / n}
    for k in range(1, 5):
        out[f"pred_DS{k}plus"] = float(exc[:, k - 1].mean())
    return out


def simulate(sample, med, sig, funcs, frags, variant, rng, lat, lon):
    y = sample.observed_ds.to_numpy(int)
    n = len(sample)
    root = correlation_factor(lat, lon, JB_RANGE_KM) if variant != "independent" else None
    rows = []
    for r in range(N_REAL):
        if variant == "independent":
            eps = rng.standard_normal((n, len(MAIN_EVENTS)))
        elif variant == "spatial":
            eps = root @ rng.standard_normal((n, len(MAIN_EVENTS)))
        elif variant == "shared":
            z = root @ rng.standard_normal(n)
            eps = np.repeat(z[:, None], len(MAIN_EVENTS), axis=1)
        else:
            raise ValueError(variant)
        x = np.exp(np.log(med) + sig * eps).max(axis=1)
        rows.append({"realisation": r, **evaluate_realisation(x, funcs, frags, y)})
    return pd.DataFrame(rows)


def summarise(sims: pd.DataFrame, deterministic: dict, label: str) -> pd.DataFrame:
    rows = []
    for col in ["B", "rmse", "spearman", "brier", "rps",
                "pred_DS1plus", "pred_DS2plus", "pred_DS3plus", "pred_DS4plus", "clamped_fraction"]:
        v = sims[col].to_numpy()
        rows.append({"case": label, "metric": col, "deterministic": deterministic.get(col, np.nan),
                     "mc_median": np.median(v), "mc_mean": v.mean(),
                     "q025": np.quantile(v, 0.025), "q975": np.quantile(v, 0.975)})
    return pd.DataFrame(rows)


def run_case(label, sample, buildings, ims, sigma, rng):
    sample = sample.merge(buildings[["building_id", "latitude", "longitude"]], on="building_id")
    med, sig, funcs, frags = setup(sample, sigma, ims)
    y = sample.observed_ds.to_numpy(int)
    deterministic = evaluate_realisation(med.max(axis=1), funcs, frags, y)
    lat, lon = sample.latitude.to_numpy(), sample.longitude.to_numpy()
    tables, sims_all = [], []
    for variant in ["spatial", "independent", "shared"]:
        sims = simulate(sample, med, sig, funcs, frags, variant, rng, lat, lon)
        sims["variant"] = variant
        sims["case"] = label
        sims_all.append(sims)
        t = summarise(sims, deterministic, label)
        t["variant"] = variant
        tables.append(t)
    sig_summary = {"case": label, "n": len(sample),
                   "sigma_median": float(np.median(sig)), "sigma_min": float(sig.min()),
                   "sigma_max": float(sig.max())}
    return pd.concat(tables), pd.concat(sims_all), sig_summary


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    results = pd.read_csv(RESULTS, dtype={"building_id": str})
    buildings = pd.read_csv(BUILDINGS, dtype={"building_id": str})
    ims = pd.read_csv(ROOT / "data/processed/aci133_im_assignments.csv", dtype={"building_id": str})
    sigma = site_sigma(buildings)
    sigma.to_csv(OUT / "site_sigma.csv", index=False)

    two = results[(results.event_scope == "two_main_events") & (results.status == "eligible")]
    cases = {"primary_109": two[two.scenario == "lfinf__baseline__exact"]}
    nearest = two[two.height_policy == "nearest"]
    common = set.intersection(*[set(nearest[nearest.scenario == s].building_id)
                                for s in nearest.scenario.unique()])
    for scenario in sorted(nearest.scenario.unique()):
        cases[f"common91__{scenario}"] = nearest[(nearest.scenario == scenario) &
                                                  nearest.building_id.isin(common)]

    tables, sims, sigmas = [], [], []
    for label, sample in cases.items():
        t, s, g = run_case(label, sample.copy(), buildings, ims, sigma, rng)
        tables.append(t); sims.append(s); sigmas.append(g)
        print(label, len(sample), "done")
    pd.concat(tables).to_csv(OUT / "Table_gm_uncertainty_summary.csv", index=False)
    pd.concat(sims).to_csv(OUT / "gm_realisations.csv.gz", index=False)
    pd.DataFrame(sigmas).to_csv(OUT / "Table_site_sigma_summary.csv", index=False)


if __name__ == "__main__":
    main()
