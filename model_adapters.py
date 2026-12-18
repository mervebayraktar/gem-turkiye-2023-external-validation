"""Building-class adapters for the two fragility models compared on the ACI 133 buildings.

Each adapter answers the same three questions for one building and one scenario:
which class it is, which intensity measure (IM) that class uses, and which
lognormal fragility parameters (four medians, four dispersions) belong to it.
Scoring, event handling and resampling live elsewhere and are model-independent.

GEM v2026  : classes and IMs as in aci133_analysis.py (vulnerability XML + OpenQuake
             fragility tables); this adapter reads them back from that module.
ESRM20 v2.1: 'Final' sheet of esrm20_fragility_various_IM_lognormal.xlsx
             (European Building Vulnerability Database v2.1, Zenodo 10.5281/zenodo.4062410).
             One IM per class, one dispersion for all damage states; like GEM, the
             dispersion already includes a building-to-building component of 0.30.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ESRM20_XLSX = ROOT / "data/raw/esrm20/esrm20_fragility_various_IM_lognormal.xlsx"
ESRM20_CONFIG = ROOT / "config/esrm20_taxonomy_scenarios.csv"
ESRM20_PARAMS = ROOT / "config/esrm20_fragility_rc.csv"

# ESRM20 IM names -> the IM names used in data/processed/aci133_im_assignments.csv
IM_NAMES = {"PGA": "PGA", "SA(0.3)": "SA(0.3)", "SA(0.6)": "SA(0.6)", "SA(1.0)": "SA(1.0)"}
ESRM20_MAX_STOREYS = {"LFINF": 6, "LFM": 6, "LWAL": 12}


def extract_esrm20_rc(xlsx: Path = ESRM20_XLSX, out: Path = ESRM20_PARAMS) -> pd.DataFrame:
    """Write the reinforced-concrete rows of the ESRM20 'Final' sheet, unchanged."""
    final = pd.read_excel(xlsx, sheet_name="Final")
    expected = ["Typology", "IMT", "Median_DS1", "Median_DS2", "Median_DS3", "Median_DS4", "Beta"]
    if list(final.columns) != expected:
        raise ValueError(f"Unexpected ESRM20 'Final' sheet columns: {list(final.columns)}")
    rc = final[final.Typology.str.match(r"^CR_(LFINF|LFM|LWAL)-")].copy()
    unknown = set(rc.IMT) - set(IM_NAMES)
    if unknown:
        raise ValueError(f"Unexpected ESRM20 IM names: {unknown}")
    rc = rc.sort_values("Typology").reset_index(drop=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    rc.to_csv(out, index=False)
    return rc


class ESRM20Adapter:
    """ESRM20 class string, IM and parameters for a building under a scenario.

    Frames:  CR_<LFINF|LFM>-<CDN|CDL|CDM|CDH>-<design coefficient, % g>_H<storeys>, H1-H6
    Walls:   CR_LWAL-<DUL|DUM|DUH>_H<storeys>, H1-H12
    The design entry for each construction period comes from ESRM20_CONFIG.
    """

    name = "ESRM20"

    def __init__(self, params: Path = ESRM20_PARAMS, config: Path = ESRM20_CONFIG):
        p = pd.read_csv(params)
        self.params = {r.Typology: {"imt": IM_NAMES[r.IMT],
                                    "median": np.array([r.Median_DS1, r.Median_DS2, r.Median_DS3, r.Median_DS4], float),
                                    "beta": np.full(4, float(r.Beta))}
                       for r in p.itertuples()}
        c = pd.read_csv(config)
        self.design = {(r.system, r.design_scenario, r.code_era): r.esrm20_design for r in c.itertuples()}

    def classify(self, system: str, design_scenario: str, code_era: str, storeys: float,
                 height_policy: str = "exact"):
        """Return (class string, status). Status is 'eligible' or the reason it is not."""
        design = self.design.get((system, design_scenario, code_era))
        if design is None:
            return None, "design_unmapped"
        hmax = ESRM20_MAX_STOREYS[system]
        if not np.isfinite(storeys):
            return None, "height_unmapped"
        if height_policy == "exact":
            if not float(storeys).is_integer() or not 1 <= int(storeys) <= hmax:
                return None, "height_unmapped"
            h = int(storeys)
        elif height_policy == "cap":        # sensitivity: taller buildings held at the highest class
            h = int(min(max(round(storeys), 1), hmax))
        else:
            raise ValueError(height_policy)
        cls = f"CR_{system}-{design}_H{h}"
        if cls not in self.params:
            return None, "class_absent"
        return cls, "eligible"

    def fragility(self, cls: str) -> dict:
        return self.params[cls]
