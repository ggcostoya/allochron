"""Hypothetical species: climate x development rules, from a single cohort.

Every run starts from one founding brood born in year 1 (odd), so an
even-year cohort can only arise from individuals that switch cohort. We vary
the mean climate (a shift added to the seasonal cycle) and the development
rules that control how often individuals switch:

  baseline     microhabitat offsets redrawn every year, breeding allowed
               after 1 winter, no late-season cut-off (as in model v0.1)
  lifetime     microhabitat offset drawn at birth and kept for life
  two_winters  at least 2 winters before breeding (obligate 2-year minimum)
  cutoff       no breeding after week 30; late maturers wait a year
  canalised    all three of the above

Writes, to data/:
  hypothetical_sims.csv.gz     one row per run and year
  hypothetical_summary.csv     one row per run

Usage (from the repository root):
  python scripts/run-hypothetical-sims.py [--quick] [--workers N]
"""

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from allochron.batch import run_grid  # noqa: E402

SCENARIOS = {
    "baseline": {},
    "lifetime": {"micro_mode": "lifetime"},
    "two_winters": {"min_winters": 2},
    "cutoff": {"maturation_cutoff": 30},
    "canalised": {"micro_mode": "lifetime", "min_winters": 2, "maturation_cutoff": 30},
}
FACTORS = {"climate_shift": [float(x) for x in np.arange(-6, 0.01, 0.5)]}
FIXED = {"init_mode": "single_cohort", "n_years": 500}
N_REPLICATES = 10
BASE_SEED = 20260218


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="tiny grid, few years")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "data")
    args = parser.parse_args()

    scenarios, factors, fixed, n_reps, prefix = SCENARIOS, FACTORS, FIXED, N_REPLICATES, "hypothetical"
    if args.quick:
        scenarios = {k: SCENARIOS[k] for k in ("baseline", "canalised")}
        factors = {"climate_shift": [-4.0, -2.0]}
        fixed, n_reps, prefix = {**FIXED, "n_years": 40}, 2, "quick_hypothetical"

    sims, summary = run_grid(factors, scenarios=scenarios, fixed=fixed, n_replicates=n_reps,
                             base_seed=BASE_SEED, workers=args.workers)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sims.round(6).to_csv(args.out_dir / f"{prefix}_sims.csv.gz", index=False)
    summary.round(6).to_csv(args.out_dir / f"{prefix}_summary.csv", index=False)
    print(f"Saved {len(sims)} rows and {len(summary)} runs to {args.out_dir}")


if __name__ == "__main__":
    main()
