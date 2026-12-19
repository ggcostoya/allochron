"""Run grids of simulations in parallel and summarise them."""

import itertools
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from .metrics import summarise_run
from .model import allochron_simulation


def _run_one(job):
    labels, params, seed, last_n_years = job
    sim = allochron_simulation(params, seed=seed)
    summary = {**labels, **summarise_run(sim, last_n_years=last_n_years)}
    return sim.assign(**labels), summary


def run_grid(factors, scenarios=None, fixed=None, n_replicates=5, base_seed=1,
             last_n_years=50, workers=None):
    """Run every combination of `factors` x `scenarios` x replicates.

    factors      dict: parameter name -> list of values (each one a column)
    scenarios    dict: scenario name -> dict of parameter overrides
                 (recorded in a `scenario` column); None for no scenarios
    fixed        dict of parameters shared by every run
    Each run gets an independent seed derived from `base_seed`.

    Returns (sims, summary): one row per run and year, one row per run.
    """
    scenarios = scenarios or {"default": {}}
    fixed = fixed or {}
    cells = list(itertools.product(scenarios.items(), *factors.values(), range(n_replicates)))
    seeds = np.random.SeedSequence(base_seed).generate_state(len(cells))

    jobs = []
    for ((scen_name, scen_params), *values, rep), seed in zip(cells, seeds):
        factor_values = dict(zip(factors, values))
        labels = {"scenario": scen_name, **factor_values, "replicate": rep}
        params = {**fixed, **scen_params, **factor_values}
        jobs.append((labels, params, int(seed), last_n_years))

    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(_run_one, jobs, chunksize=1))

    sims = pd.concat([r[0] for r in results], ignore_index=True)
    summary = pd.DataFrame([r[1] for r in results])
    return sims, summary
