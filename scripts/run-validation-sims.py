"""Control simulations: G_ST under a known cohort-switching rate.

Development is "fixed": every newborn breeds exactly 2 years after birth,
except that with probability `fixed_switch_rate` it breeds 1 or 3 years after
birth (switching cohort). Runs start from two founding broods (odd and even
years), so both cohorts exist from the start. This checks the genome and
G_ST code against the island-model expectation 1 / (1 + 16 N m).

Writes, to data/:
  validation_sims.csv.gz     one row per run and year
  validation_summary.csv     one row per run

Usage (from the repository root):
  python scripts/run-validation-sims.py [--quick] [--workers N]
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from allochron.batch import run_grid  # noqa: E402

FACTORS = {"fixed_switch_rate": [0, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5]}
FIXED = {"development": "fixed", "init_mode": "mixed", "n_years": 500}
N_REPLICATES = 5
BASE_SEED = 20261218


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="tiny grid, few years")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "data")
    args = parser.parse_args()

    factors, fixed, n_reps, prefix = FACTORS, FIXED, N_REPLICATES, "validation"
    if args.quick:
        factors = {"fixed_switch_rate": [0, 0.5]}
        fixed, n_reps, prefix = {**FIXED, "n_years": 40}, 2, "quick_validation"

    sims, summary = run_grid(factors, fixed=fixed, n_replicates=n_reps,
                             base_seed=BASE_SEED, workers=args.workers)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sims.round(6).to_csv(args.out_dir / f"{prefix}_sims.csv.gz", index=False)
    summary.round(6).to_csv(args.out_dir / f"{prefix}_summary.csv", index=False)
    print(f"Saved {len(sims)} rows and {len(summary)} runs to {args.out_dir}")


if __name__ == "__main__":
    main()
