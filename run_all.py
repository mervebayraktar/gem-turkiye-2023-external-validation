"""Reproduce every result and figure; see README for inputs placed by hand."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = [
    "acquire.py",                       # GEM, USGS and geoBoundaries inputs (network)
    "fetch_damage.py",                  # Gaziantep workbook (network)
    "aci133_analysis.py",               # samples, baseline metrics, class/event/code-C sensitivities
    "sensitivity_analyses.py",   # calibration, IM groups, bootstrap, Gaziantep replication
    "skill_scores.py",         # score surfaces, climatology skill
    "gm_uncertainty.py",                # ShakeMap uncertainty propagation
    "esrm20_comparison.py",             # GEM v2026 versus ESRM20 on the same buildings
    "make_figures.py",                  # Figures 1-8
]


def main():
    for script in STEPS:
        print(f"== {script}", flush=True)
        subprocess.run([sys.executable, script], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
