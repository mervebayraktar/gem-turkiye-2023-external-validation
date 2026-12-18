"""Compare GEM v2026 and ESRM20 fragility functions on the same ACI 133 buildings.

Run after aci133_analysis.py (which writes outputs/aci133_exploratory/building_results.csv).
For every building that has a class in both models, both are evaluated with the same
ShakeMap maximum IM of the two main shocks, the same observed damage states and the
same scores (fragility_tools.score_states). Ground-motion uncertainty is propagated
with the same random fields for both models, so their difference is paired.

Outputs: outputs/esrm20_comparison/
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

from aci133_analysis import load_fragilities
from fragility_tools import score_states, state_probabilities
from gm_uncertainty import JB_RANGE_KM, MAIN_EVENTS, correlation_factor, site_sigma
from model_adapters import ESRM20Adapter, extract_esrm20_rc

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "outputs/aci133_exploratory/building_results.csv"
BUILDINGS = ROOT / "data/processed/aci133_buildings.csv"
IMS = ROOT / "data/processed/aci133_im_assignments.csv"
OUT = ROOT / "outputs/esrm20_comparison"
SEED = 20230929
N_BOOT = 5000
N_REAL = 2000
SYSTEMS = {"lfinf": "LFINF", "lfm": "LFM", "lwal": "LWAL"}


def exceedance(med, beta, x):
    """P(DS>=k | x) for arrays med, beta (n, 4) and x (..., n); monotone across k."""
    z = (np.log(x)[..., None] - np.log(med)) / beta
    return np.minimum.accumulate(norm.cdf(z), axis=-1)


def metrics(exc, y):
    p = state_probabilities(exc)
    s = score_states(p, y)
    expected_ds = p @ np.arange(5)
    out = {"n": len(y), "brier": s["brier"], "rps": s["ranked_probability_score"],
           "log_score": s["negative_log_score"],
           "spearman_expected_ds": float(spearmanr(y, expected_ds).statistic),
           "accuracy": float(np.mean(p.argmax(axis=1) == y))}
    for k in range(1, 5):
        out[f"pred_DS{k}plus"] = float(exc[:, k - 1].mean())
        out[f"obs_DS{k}plus"] = float(np.mean(y >= k))
    return out


def scores_many(exc, y):
    """Brier, RPS and mean exceedance for R realisations: exc (R, n, 4)."""
    p = np.concatenate([1 - exc[..., :1], -np.diff(exc, axis=-1), exc[..., -1:]], axis=-1)
    obs = np.eye(5)[y]
    brier = ((p - obs) ** 2).sum(-1).mean(-1)
    rps = ((np.cumsum(p, -1)[..., :4] - np.cumsum(obs, -1)[:, :4]) ** 2).sum(-1).mean(-1)
    rho = np.array([spearmanr(y, pr @ np.arange(5)).statistic for pr in p])
    out = {"brier": brier, "rps": rps, "spearman_expected_ds": rho}
    for k in range(1, 5):
        out[f"pred_DS{k}plus"] = exc[..., k - 1].mean(-1)
    return out


def build_pairs(results, buildings, ims, esrm, gem_frag, system, design, gem_height="exact",
                esrm_height="exact"):
    """One row per building that has a class in both models under this scenario."""
    g = results[(results.scenario == f"{system}__{design}__{gem_height}") &
                (results.event_scope == "two_main_events") & (results.status == "eligible")]
    b = buildings.set_index("building_id")
    im = ims[ims.event_key.isin(MAIN_EVENTS)].pivot_table(index="building_id", columns=["event_key", "imt"],
                                                         values="im_g", aggfunc="first")
    rows = []
    for r in g.itertuples():
        cls, status = esrm.classify(SYSTEMS[system], design, b.loc[r.building_id, "code_era_proxy"],
                                    float(r.storeys_reported), esrm_height)
        if status != "eligible":
            continue
        ef = esrm.fragility(cls)
        gf = gem_frag[(r.taxonomy.rsplit("/", 1)[0], r.imt)]
        rows.append({"building_id": r.building_id, "observed_ds": int(r.observed_ds),
                     "storeys": r.storeys_reported, "gem_class": r.taxonomy, "gem_imt": r.imt,
                     "esrm20_class": cls, "esrm20_imt": ef["imt"],
                     "gem_im": [im.loc[r.building_id, (e, r.imt)] for e in MAIN_EVENTS],
                     "esrm20_im": [im.loc[r.building_id, (e, ef["imt"])] for e in MAIN_EVENTS],
                     "gem_med": gf["median"], "gem_beta": gf["beta"],
                     "esrm20_med": ef["median"], "esrm20_beta": ef["beta"],
                     "lat": b.loc[r.building_id, "latitude"], "lon": b.loc[r.building_id, "longitude"]})
    return pd.DataFrame(rows)


def deterministic(pairs, model):
    x = np.array(pairs[f"{model}_im"].tolist()).max(axis=1)
    med = np.stack(pairs[f"{model}_med"]); beta = np.stack(pairs[f"{model}_beta"])
    return exceedance(med, beta, x)


def paired_bootstrap(pairs, exc_gem, exc_esrm, rng):
    """Building bootstrap of each model's scores and of their difference (ESRM20 - GEM)."""
    y = pairs.observed_ds.to_numpy(int)
    n = len(y)
    stats = {"brier": [], "rps": [], "DS2plus": [], "DS3plus": []}
    out = []
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        mg, me = metrics(exc_gem[i], y[i]), metrics(exc_esrm[i], y[i])
        out.append({"gem_brier": mg["brier"], "esrm20_brier": me["brier"],
                    "gem_rps": mg["rps"], "esrm20_rps": me["rps"],
                    "gem_DS3plus": mg["pred_DS3plus"], "esrm20_DS3plus": me["pred_DS3plus"],
                    "obs_DS3plus": mg["obs_DS3plus"]})
    return pd.DataFrame(out)


def gm_paired(pairs, sigma, rng):
    """Same spatially correlated ShakeMap residuals for both models."""
    y = pairs.observed_ds.to_numpy(int)
    n = len(pairs)
    root = correlation_factor(pairs.lat.to_numpy(), pairs.lon.to_numpy(), JB_RANGE_KM)
    sig = {}
    lookup = sigma.set_index(["building_id", "event_key", "imt"]).sigma_ln
    for model in ("gem", "esrm20"):
        sig[model] = np.array([[lookup.loc[(bid, e, imt)] for e in MAIN_EVENTS]
                               for bid, imt in zip(pairs.building_id, pairs[f"{model}_imt"])])
    eps = np.einsum("ij,rjm->rim", root, rng.standard_normal((N_REAL, n, len(MAIN_EVENTS))))
    res = {}
    for model in ("gem", "esrm20"):
        med_im = np.array(pairs[f"{model}_im"].tolist())
        x = np.exp(np.log(med_im)[None] + sig[model][None] * eps).max(axis=2)
        exc = exceedance(np.stack(pairs[f"{model}_med"]), np.stack(pairs[f"{model}_beta"]), x)
        res[model] = scores_many(exc, y)
    return res


def summarise_mc(res):
    rows = []
    for key in res["gem"]:
        for model in ("gem", "esrm20"):
            v = res[model][key]
            rows.append({"metric": key, "model": model, "median": np.median(v),
                         "q025": np.quantile(v, 0.025), "q975": np.quantile(v, 0.975)})
        d = res["esrm20"][key] - res["gem"][key]
        rows.append({"metric": key, "model": "esrm20_minus_gem", "median": np.median(d),
                     "q025": np.quantile(d, 0.025), "q975": np.quantile(d, 0.975),
                     "share_below_zero": float(np.mean(d < 0))})
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    extract_esrm20_rc()
    esrm = ESRM20Adapter()
    gem_frag = load_fragilities()
    results = pd.read_csv(RESULTS, dtype={"building_id": str})
    buildings = pd.read_csv(BUILDINGS, dtype={"building_id": str})
    ims = pd.read_csv(IMS, dtype={"building_id": str})
    sigma = site_sigma(buildings)

    # 1. Baseline class, exact heights: deterministic scores, bootstrap, ground-motion uncertainty
    pairs = build_pairs(results, buildings, ims, esrm, gem_frag, "lfinf", "baseline")
    y = pairs.observed_ds.to_numpy(int)
    exc_g, exc_e = deterministic(pairs, "gem"), deterministic(pairs, "esrm20")
    det = pd.DataFrame([{"model": "GEM v2026", **metrics(exc_g, y)},
                        {"model": "ESRM20", **metrics(exc_e, y)}])
    clim = np.bincount(y, minlength=5) / len(y)
    clim_s = score_states(np.tile(clim, (len(y), 1)), y)
    det["brier_skill"] = 1 - det.brier / clim_s["brier"]
    det["rps_skill"] = 1 - det.rps / clim_s["ranked_probability_score"]
    det.to_csv(OUT / "Table_esrm20_vs_gem_baseline.csv", index=False)
    pairs.drop(columns=["gem_med", "gem_beta", "esrm20_med", "esrm20_beta"]).to_csv(
        OUT / "pairs_baseline.csv", index=False)

    boot = paired_bootstrap(pairs, exc_g, exc_e, rng)
    bs = []
    for col in boot.columns:
        bs.append({"quantity": col, "q025": boot[col].quantile(0.025), "q975": boot[col].quantile(0.975)})
    for m in ("brier", "rps"):
        d = boot[f"esrm20_{m}"] - boot[f"gem_{m}"]
        bs.append({"quantity": f"{m}_esrm20_minus_gem", "q025": d.quantile(0.025), "q975": d.quantile(0.975)})
    pd.DataFrame(bs).to_csv(OUT / "Table_esrm20_vs_gem_bootstrap.csv", index=False)

    mc = summarise_mc(gm_paired(pairs, sigma, rng))
    mc.to_csv(OUT / "Table_esrm20_vs_gem_gm_uncertainty.csv", index=False)

    # 2. All nine system-design combinations, exact heights. Each combination is evaluated on
    #    its own paired buildings (under the exact-height rule only three buildings have a
    #    class in all nine, so a common set is not used).
    rows = []
    for s in SYSTEMS:
        for d in ("lower", "baseline", "upper"):
            p = build_pairs(results, buildings, ims, esrm, gem_frag, s, d)
            yy = p.observed_ds.to_numpy(int)
            for model, label in (("gem", "GEM v2026"), ("esrm20", "ESRM20")):
                rows.append({"system": s, "design": d, "model": label, **metrics(deterministic(p, model), yy)})
    pd.DataFrame(rows).to_csv(OUT / "Table_esrm20_vs_gem_class_scenarios.csv", index=False)

    # 2b. DS3 and DS4 merged into one state (the reconnaissance surveys under-sample collapse)
    y4 = np.minimum(y, 3)
    obs4 = np.eye(4)[y4]
    clim4 = obs4.mean(0)
    def four_state(p5):
        return np.column_stack([p5[:, 0], p5[:, 1], p5[:, 2], p5[:, 3] + p5[:, 4]])
    def b_r(p4):
        return (((p4 - obs4) ** 2).sum(1).mean(),
                ((np.cumsum(p4, 1)[:, :3] - np.cumsum(obs4, 1)[:, :3]) ** 2).sum(1).mean())
    bc, rc = b_r(np.tile(clim4, (len(y4), 1)))
    merged = []
    for label, exc in (("GEM v2026", exc_g), ("ESRM20", exc_e)):
        b4, r4 = b_r(four_state(state_probabilities(exc)))
        merged.append({"model": label, "brier_4state": b4, "rps_4state": r4,
                       "brier_skill_4state": 1 - b4 / bc, "rps_skill_4state": 1 - r4 / rc})
    pd.DataFrame(merged).to_csv(OUT / "Table_esrm20_vs_gem_DS3DS4_merged.csv", index=False)

    # 3. Sensitivity: taller buildings held at ESRM20's highest class (all 109 primary buildings)
    capped = build_pairs(results, buildings, ims, esrm, gem_frag, "lfinf", "baseline", esrm_height="cap")
    yc = capped.observed_ds.to_numpy(int)
    pd.DataFrame([{"model": "GEM v2026", **metrics(deterministic(capped, "gem"), yc)},
                  {"model": "ESRM20 (H6 cap above 6 storeys)", **metrics(deterministic(capped, "esrm20"), yc)}]
                 ).to_csv(OUT / "Table_esrm20_vs_gem_height_cap.csv", index=False)

    print("baseline pairs:", len(pairs), "| height-cap sample:", len(capped))


if __name__ == "__main__":
    main()
