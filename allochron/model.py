"""Individual-based model of yearly allochrony.

Every year a single weather series is drawn and each individual experiences
it plus its own microhabitat offset. Individuals exit and re-enter diapause
depending on temperature, and grow while active. An individual breeds once
(and dies) when it is large enough and allowed to by the development rules
(minimum number of winters, late-season cut-off). Otherwise it carries its
size over to the next year. Offspring are born when the later of their parents
breeds, and grow for the rest of that year.

Individuals that need two years to develop breed in the same parity of year
as their parents. Those that take one or three years switch to the other
cohort. Odd- and even-year breeders can therefore become partially
isolated, and the realized switching rate is recorded every year.

Each individual carries a diploid genome of unlinked, biallelic **neutral**
loci with Mendelian inheritance and rare mutations. The genome has no effect
on development or survival, so differentiation between odd- and even-year
breeders (Nei's G_ST, as in Halsch et al. 2026, Evolution 80:1102) can
only arise from temporal isolation and drift.

All stochastic functions take a `numpy.random.Generator` (`rng`), so a run
is fully reproducible from its seed. See CHANGELOG.md for how the model
changed between versions.
"""

import math

import numpy as np
import pandas as pd

from .metrics import heterozygosity, rolling_gst
from .params import DEFAULT_PARAMS

# ---------------------------------------------------------------------------
# Climate
# ---------------------------------------------------------------------------


def simulate_macroclimate(n_timesteps, min_temp, max_temp, timestep_min_temp,
                          macro_noise, rng):
    """One year of weather: a sinusoidal seasonal cycle plus weekly noise.

    Returns a 1-D array of length `n_timesteps`, shared by every individual
    alive that year.
    """
    mean_temp = (max_temp + min_temp) / 2
    amplitude = (max_temp - min_temp) / 2
    omega = 2 * math.pi / n_timesteps
    phi = n_timesteps * (90 / 365)
    seasonal = mean_temp + amplitude * np.sin(
        omega * (np.arange(n_timesteps) - timestep_min_temp - phi)
    )
    return seasonal + rng.normal(0, macro_noise, n_timesteps)


def draw_micro_offsets(n, micro_noise, rng):
    """Microhabitat temperature offsets for `n` individuals."""
    if micro_noise > 0:
        return rng.normal(0, micro_noise, n)
    return np.zeros(n)


def individual_temperatures(macro_temps, offsets):
    """Temperatures experienced by each individual, shape (n, n_timesteps)."""
    return np.asarray(macro_temps)[np.newaxis, :] + np.asarray(offsets, dtype=float)[:, np.newaxis]


# ---------------------------------------------------------------------------
# Diapause and growth
# ---------------------------------------------------------------------------


def diapause_exit_probability(temps, tmin, tlike, tmax):
    """Probability of switching diapause state at each temperature.

    Quadratic rise from 0 at `tmin` to 1 at `tlike`, then a Gaussian
    decline towards `tmax`.
    """
    temps = np.asarray(temps, dtype=float)
    prob = np.zeros_like(temps)
    ps = -((tlike - tmax) / 4)
    lt = temps < tlike
    prob[lt] = 1 - ((temps[lt] - tlike) / (tlike - tmin)) ** 2
    prob[~lt] = np.exp(-(((temps[~lt] - tlike) / (2 * ps)) ** 2))
    return np.clip(prob, 0, 1)


def simulate_diapause(temps, tmin, tlike, tmax, rng):
    """Return a 0/1 activity matrix (1 = active, out of diapause).

    The first switch in the first half of the year is the diapause exit and
    the first switch in the second half is the diapause entry. Individuals
    that never exit stay in diapause all year.
    """
    switches = rng.random(temps.shape) < diapause_exit_probability(temps, tmin, tlike, tmax)
    n_t = temps.shape[1]
    half = n_t // 2
    first_half, second_half = switches[:, :half], switches[:, half:]
    has_exit = first_half.any(axis=1)
    exit_idx = np.argmax(first_half, axis=1)
    entry_idx = np.where(second_half.any(axis=1), half + np.argmax(second_half, axis=1), n_t)
    t = np.arange(n_t)
    active = (t >= exit_idx[:, None]) & (t < entry_idx[:, None]) & has_exit[:, None]
    return active.astype(float)


def growth_rate(temps, ctmin, topt, ctmax):
    """Thermal performance curve for growth (per timestep, max 1 at `topt`).

    Gaussian rise up to `topt`, quadratic decline to 0 at `ctmax`.
    """
    temps = np.asarray(temps, dtype=float)
    rate = np.zeros_like(temps)
    ps = -((ctmin - topt) / 4)
    lt = temps < topt
    rate[lt] = np.exp(-(((temps[lt] - topt) / (2 * ps)) ** 2))
    rate[~lt] = 1 - ((temps[~lt] - topt) / (ctmax - topt)) ** 2
    return np.clip(rate, 0, None)


def simulate_growth(initial_sizes, active, temps, ctmin, topt, ctmax):
    """Size trajectories (n, n_timesteps); growth happens only while active."""
    rates = growth_rate(temps, ctmin, topt, ctmax) * active
    return np.asarray(initial_sizes, dtype=float)[:, None] + np.cumsum(rates, axis=1)


# ---------------------------------------------------------------------------
# Development rules: who breeds this year, and when
# ---------------------------------------------------------------------------


def find_breeders(sizes, active, eligible, size_threshold, maturation_cutoff=None):
    """Return (breeder mask, breeding timestep) for one year.

    An individual breeds at the first timestep at which it is active, has
    reached `size_threshold`, is `eligible` (development rules) and the
    timestep is not later than `maturation_cutoff`. Individuals that mature
    after the cut-off carry over and breed at their first active timestep of
    the next year.
    """
    n_t = sizes.shape[1]
    cutoff = n_t - 1 if maturation_cutoff is None else maturation_cutoff
    window = np.arange(n_t) <= cutoff
    ready = (sizes >= size_threshold) & (active > 0) & window[None, :] & eligible[:, None]
    return ready.any(axis=1), np.argmax(ready, axis=1)


def assign_generation_times(n, fixed_generation_time, fixed_switch_rate, rng):
    """Control ("fixed") mode: generation time of each newborn, in years.

    With probability `fixed_switch_rate` a newborn breeds one year earlier
    or later (half each) than `fixed_generation_time`, i.e. it switches cohort.
    """
    gen = np.full(n, fixed_generation_time, dtype=int)
    switch = rng.random(n) < fixed_switch_rate
    gen[switch] += rng.choice([-1, 1], switch.sum())
    return np.maximum(gen, 1)


# ---------------------------------------------------------------------------
# Neutral genome
# ---------------------------------------------------------------------------


def initial_genomes(n, allele_freqs, rng):
    """Diploid genomes (n, n_loci, 2) of 0/1 alleles drawn at `allele_freqs`."""
    allele_freqs = np.asarray(allele_freqs)
    return (rng.random((n, len(allele_freqs), 2)) < allele_freqs[None, :, None]).astype(np.int8)


def inherit_genomes(genomes, mothers, fathers, mu_locus, rng):
    """Offspring genomes by Mendelian inheritance of unlinked loci.

    Each offspring receives one randomly chosen allele per locus from each
    parent (`mothers`, `fathers` index into `genomes`). Each allele then
    mutates (flips 0 <-> 1) with probability `mu_locus`.
    """
    n_off, n_loci = len(mothers), genomes.shape[1]
    loci = np.arange(n_loci)[None, :]
    from_mother = genomes[np.asarray(mothers)[:, None], loci, rng.integers(0, 2, (n_off, n_loci))]
    from_father = genomes[np.asarray(fathers)[:, None], loci, rng.integers(0, 2, (n_off, n_loci))]
    offspring = np.stack([from_mother, from_father], axis=2).astype(np.int8)
    if mu_locus > 0:
        offspring ^= (rng.random(offspring.shape) < mu_locus).astype(np.int8)
    return offspring


def pair_breeders(n_breeders, K, rng):
    """Random mating pairs: min(K, n_breeders // 2) pairs of distinct parents.

    Individuals can take part in more than one mating.
    """
    n_matings = min(K, n_breeders // 2)
    if n_matings == 0:
        return np.array([], dtype=int), np.array([], dtype=int)
    mothers = rng.integers(0, n_breeders, n_matings)
    fathers = rng.integers(0, n_breeders - 1, n_matings)
    fathers += fathers >= mothers  # never the same individual
    return mothers, fathers


# ---------------------------------------------------------------------------
# Population state
# ---------------------------------------------------------------------------


def _empty_population(n_loci):
    return {
        "genome": np.zeros((0, n_loci, 2), dtype=np.int8),
        "size": np.zeros(0),
        "birth_year": np.zeros(0, dtype=int),
        "birth_time": np.zeros(0, dtype=int),
        "offset": np.zeros(0),
        "gen_time": np.zeros(0, dtype=int),
    }


def _subset(pop, idx):
    return {k: v[idx] for k, v in pop.items()}


def _concat(a, b):
    return {k: np.concatenate((a[k], b[k])) for k in a}


def _founders(n, year, p, allele_freqs, rng):
    return {
        "genome": initial_genomes(n, allele_freqs, rng),
        "size": np.zeros(n),
        "birth_year": np.full(n, year, dtype=int),
        "birth_time": np.full(n, p["init_birth_time"], dtype=int),
        "offset": draw_micro_offsets(n, p["micro_noise"], rng),
        "gen_time": assign_generation_times(n, p["fixed_generation_time"], p["fixed_switch_rate"], rng),
    }


# ---------------------------------------------------------------------------
# Full simulation
# ---------------------------------------------------------------------------

YEAR_COLUMNS = [
    "year", "population_size", "n_breeders", "n_offspring", "switch_rate",
    "generation_time", "breeding_time", "size_breeders", "heterozygosity", "gst",
]


def resolve_params(params=None, **overrides):
    """DEFAULT_PARAMS updated with `params` and keyword overrides (checked)."""
    p = {**DEFAULT_PARAMS, **(params or {}), **overrides}
    unknown = set(p) - set(DEFAULT_PARAMS)
    if unknown:
        raise ValueError(f"Unknown parameter(s): {sorted(unknown)}")
    return p


def allochron_simulation(params=None, seed=None, return_freqs=False, **overrides):
    """Run one simulation; return one row per year as a DataFrame.

    Parameters are `DEFAULT_PARAMS` updated with `params` (a dict) and any
    keyword `overrides`, e.g. `allochron_simulation(seed=1, climate_shift=-4)`.

    Columns: year, population_size (after selection), n_breeders,
    n_offspring, switch_rate (share of breeders whose generation time is odd,
    i.e. that breed in the other parity than their parents), generation_time
    (mean years from birth to breeding), breeding_time (mean timestep),
    size_breeders, heterozygosity (mean expected heterozygosity of breeders),
    gst (Nei's G_ST between odd- and even-year breeders, pooled over the last
    `gst_window` years). After extinction the population size is 0.

    With `return_freqs=True` also returns the (n_years, n_loci) array of
    breeder allele frequencies (NaN in years without breeders).
    """
    p = resolve_params(params, **overrides)
    rng = np.random.default_rng(seed)

    n_loci, n_t = p["n_loci"], p["n_timesteps"]
    thermal = p["development"] == "thermal"
    if p["development"] not in ("thermal", "fixed"):
        raise ValueError("development must be 'thermal' or 'fixed'")
    lifetime_offsets = p["micro_mode"] == "lifetime"
    if p["micro_mode"] not in ("annual", "lifetime"):
        raise ValueError("micro_mode must be 'annual' or 'lifetime'")
    climate = (n_t, p["min_temp"] + p["climate_shift"], p["max_temp"] + p["climate_shift"],
               p["timestep_min_temp"], p["macro_noise"])
    curves = dict(tmin=p["tmin"], tlike=p["tlike"], tmax=p["tmax"])
    tpc = dict(ctmin=p["ctmin"], topt=p["topt"], ctmax=p["ctmax"])

    # founding broods, injected as newborns in their birth year
    allele_freqs = rng.uniform(p["init_freq_min"], p["init_freq_max"], n_loci)
    if p["init_mode"] == "single_cohort":
        broods = {1: p["n_ind"]}
    elif p["init_mode"] == "mixed":
        broods = {1: p["n_ind"] // 2, 2: p["n_ind"] - p["n_ind"] // 2}
    else:
        raise ValueError("init_mode must be 'single_cohort' or 'mixed'")

    pop = _empty_population(n_loci)
    rows = []
    freqs = np.full((p["n_years"], n_loci), np.nan)
    n_breeders_by_year = np.zeros(p["n_years"], dtype=int)

    for yi, year in enumerate(range(1, p["n_years"] + 1)):
        newborns = _founders(broods[year], year, p, allele_freqs, rng) if year in broods else None

        if len(pop["size"]) == 0 and newborns is None:  # extinct
            rows.append({"year": year, "population_size": 0, "n_breeders": 0, "n_offspring": 0})
            continue

        macro = simulate_macroclimate(*climate, rng)
        if not lifetime_offsets:  # annual mode: new microhabitat every year
            pop["offset"] = draw_micro_offsets(len(pop["size"]), p["micro_noise"], rng)

        # --- individuals alive at the start of the year: grow, then maybe breed
        temps = individual_temperatures(macro, pop["offset"])
        active = simulate_diapause(temps, **curves, rng=rng)
        traj = simulate_growth(pop["size"], active, temps, **tpc)
        age = year - pop["birth_year"]
        if thermal:
            eligible = age >= p["min_winters"]
            breeders, b_time = find_breeders(traj, active, eligible, p["size_threshold"],
                                             p["maturation_cutoff"])
        else:
            eligible = age >= pop["gen_time"]
            breeders, b_time = find_breeders(traj, active, eligible, -np.inf, p["maturation_cutoff"])

        # --- reproduction
        b_idx = np.flatnonzero(breeders)
        b_genome, b_time = pop["genome"][b_idx], b_time[b_idx]
        mothers, fathers = pair_breeders(len(b_idx), p["K"], rng)
        mothers = np.repeat(mothers, p["fecundity"])
        fathers = np.repeat(fathers, p["fecundity"])
        n_off = len(mothers)
        offspring = {
            "genome": inherit_genomes(b_genome, mothers, fathers, p["mu_locus"], rng)
            if n_off else np.zeros((0, n_loci, 2), dtype=np.int8),
            "size": np.zeros(n_off),
            "birth_year": np.full(n_off, year, dtype=int),
            "birth_time": np.maximum(b_time[mothers], b_time[fathers]) if n_off else np.zeros(0, dtype=int),
            "offset": draw_micro_offsets(n_off, p["micro_noise"], rng),
            "gen_time": assign_generation_times(n_off, p["fixed_generation_time"],
                                                p["fixed_switch_rate"], rng),
        }
        newborns = offspring if newborns is None else _concat(newborns, offspring)

        # --- newborns: same weather, grow from their birth timestep to the end of the year
        if len(newborns["size"]):
            nb_temps = individual_temperatures(macro, newborns["offset"])
            nb_active = simulate_diapause(nb_temps, **curves, rng=rng)
            nb_active[np.arange(n_t)[None, :] < newborns["birth_time"][:, None]] = 0
            newborns["size"] = simulate_growth(newborns["size"], nb_active, nb_temps, **tpc)[:, -1]

        # --- record this year's breeders
        n_b = len(b_idx)
        row = {"year": year, "n_breeders": n_b, "n_offspring": n_off}
        if n_b:
            gen = age[b_idx]
            f = b_genome.mean(axis=(0, 2))
            freqs[yi], n_breeders_by_year[yi] = f, n_b
            row.update(
                switch_rate=np.mean(gen % 2 == 1),
                generation_time=gen.mean(),
                breeding_time=b_time.mean(),
                size_breeders=traj[b_idx].max(axis=1).mean(),
                heterozygosity=heterozygosity(f).mean(),
            )

        # --- breeders die; survivors and newborns compete for n_ind places
        survivors = _subset(pop, ~breeders)
        survivors["size"] = traj[~breeders, -1]
        pool = _concat(survivors, newborns)
        n_pool = len(pool["size"])
        if n_pool > p["n_ind"]:
            prob = np.full(n_pool, 1 / n_pool)
            if pool["size"].sum() > 0:
                prob = (prob + pool["size"] / pool["size"].sum()) / 2
            pool = _subset(pool, rng.choice(n_pool, p["n_ind"], replace=False, p=prob))
        pop = pool
        row["population_size"] = len(pop["size"])
        rows.append(row)

    out = pd.DataFrame(rows).reindex(columns=YEAR_COLUMNS)
    out["gst"] = rolling_gst(out["year"].to_numpy(), freqs, n_breeders_by_year, p["gst_window"])
    return (out, freqs) if return_freqs else out
