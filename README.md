# GEM v2026 and ESRM20 fragility functions and 2023 Kahramanmaraş building damage

Analysis code, configuration tables and aggregate outputs of a test of the GEM v2026 and ESRM20 fragility functions
against reinforced-concrete building damage from the 2023 Türkiye earthquakes (M. Bayraktar).

The workflow links the open ACI 133 reconnaissance database of reinforced-concrete buildings to versioned USGS
ShakeMaps and evaluates two published fragility models on the same buildings: the GEM v2026 fragility and
vulnerability functions for Türkiye and the ESRM20 v2.1 fragility functions. It measures agreement under a documented
baseline building-class assignment and quantifies how much the result moves with building-class assumptions,
ShakeMap uncertainty (spatially correlated Monte Carlo), event coverage, the interpretation of damage code C,
sampling (bootstrap) and survey selection. A separate Gaziantep dataset is used only for aggregate replication,
because its licence does not allow transformed building-level records to be redistributed.

## What is new in version 1.1.0

- `gm_uncertainty.py`: propagates the ShakeMap uncertainty grids into every measure (2,000 realisations;
  spatially correlated, independent and event-shared residuals).
- `model_adapters.py`, `esrm20_comparison.py`, `config/esrm20_taxonomy_scenarios.csv`: ESRM20 v2.1 building
  classes and fragility functions, and the paired GEM v2026 / ESRM20 comparison (deterministic, building bootstrap,
  shared ground-motion realisations, all nine system-design combinations, DS3 and DS4 merged, height cap).
- `make_figures.py`: draws Figures 1–8 (`outputs/figures/`) from the tables below.
- `sensitivity_analyses.py` and `skill_scores.py` were renamed from v1.0.0; their analyses are unchanged apart from output paths and comments.

## Reproducing the results

Python 3.11 or later:

```bash
python -m venv .venv
python -m pip install -r requirements.txt
python run_all.py
```

`run_all.py` runs the steps below in order. Third-party inputs are not redistributed; `acquire.py` and
`fetch_damage.py` download the public ones, and the two files under "Manual downloads" must be placed by hand.

| Step | Script | Writes | Used for |
| --- | --- | --- | --- |
| 1 | `acquire.py`, `fetch_damage.py` | `data/raw/` | GEM, USGS, geoBoundaries and Gaziantep inputs |
| 2 | `aci133_analysis.py` | `data/processed/`, `outputs/aci133_exploratory/` | Samples, baseline metrics, class and event sensitivities, damage code C |
| 3 | `sensitivity_analyses.py` | `outputs/sensitivity/` | Calibration, IM groups, class sensitivity on a common sample, bootstrap, Gaziantep replication |
| 4 | `skill_scores.py` | `outputs/sensitivity/` | Score surfaces (Fig. 5), climatology skill, Spearman bootstrap |
| 5 | `gm_uncertainty.py` | `outputs/gm_uncertainty/` | Ground-motion uncertainty (Table of GM results, Fig. 8) |
| 6 | `esrm20_comparison.py` | `config/esrm20_fragility_rc.csv`, `outputs/esrm20_comparison/` | ESRM20 comparison (Sect. 3.6, Figs. 6-7) |
| 7 | `make_figures.py` | `outputs/figures/Fig1.pdf` ... `Fig8.pdf` | All figures |

`outputs/tables/` holds archived copies of the aggregate result tables; steps 3 and 4 write the same
tables to `outputs/sensitivity/`, and `make_figures.py` uses those when present. Step 3 needs the Gaziantep
workbook; without it, steps 5-7 still run from the archived tables.
Random seeds are fixed (20230929).

## Data access

- ACI 133 building database: Zenodo [10.5281/zenodo.13386343](https://doi.org/10.5281/zenodo.13386343), CC BY 4.0.
- Gaziantep damage data: Harvard Dataverse [10.7910/DVN/OQCPWF](https://doi.org/10.7910/DVN/OQCPWF), CC BY-NC-ND 4.0.
  No source or transformed building-level Gaziantep records are included here.
- GEM global vulnerability model: [gem/global_vulnerability_model](https://github.com/gem/global_vulnerability_model),
  commit `5974372ac3f4a99f25d0649eb030fbe596f23b36`, CC BY-NC-SA 4.0.
- USGS ShakeMaps (grid and uncertainty files) and finite-fault ruptures: events `us6000jllz`, `us6000jlqa`,
  `us6000jlm1`, `us6000jqcn`, versions pinned in `acquire.py`.
- Administrative boundaries (map only): geoBoundaries gbOpen, Türkiye ADM1 and Syria ADM0 (simplified).

Manual downloads:

- GEM fragility parameter tables from the [OpenQuake vulnerability documentation](https://docs.openquake.org/vulnerability/fragility_models.html)
  (`world_v4/GEM/summaries`), saved as `data/raw/gem_fragility/structural_fragility_params_{PGA,SA(0.3),SA(0.6),SA(1.0)}.csv`.
- ESRM20 European Building Vulnerability Database v2.1, Zenodo [10.5281/zenodo.4062410](https://doi.org/10.5281/zenodo.4062410), CC BY 4.0:
  save `esrm20_fragility_various_IM_lognormal.xlsx` as `data/raw/esrm20/esrm20_fragility_various_IM_lognormal.xlsx`.

See `metadata/DATA_PROVENANCE.md` for versions, checksums and interpretation.

## Interpretation

All results are conditional on the surveyed samples, the building-class mappings and the maximum-IM event
representation. They are not national correction factors.

## Licence

Code: MIT License. Tables and documentation written for this study: CC BY 4.0 unless a file states otherwise.
Third-party inputs keep their own licences and are referenced, not redistributed.

## Citation

Cite this release; metadata are in `CITATION.cff`. Version 1.0.0:
[10.5281/zenodo.23287448](https://doi.org/10.5281/zenodo.23287448).
