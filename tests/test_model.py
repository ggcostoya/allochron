"""Unit tests for the allochron model. Run with: .venv/bin/python -m pytest tests"""

import numpy as np
import pytest

from allochron import (
    DEFAULT_PARAMS,
    allochron_simulation,
    diapause_exit_probability,
    expected_gst,
    find_breeders,
    growth_rate,
    inherit_genomes,
    initial_genomes,
    nei_gst,
    pair_breeders,
    rolling_gst,
)

SHORT = {"n_years": 30, "n_ind": 200, "n_loci": 50}


def test_runs_are_reproducible():
    a = allochron_simulation(seed=3, **SHORT)
    b = allochron_simulation(seed=3, **SHORT)
    assert a.equals(b)


def test_unknown_parameter_is_rejected():
    with pytest.raises(ValueError):
        allochron_simulation(seed=1, not_a_parameter=1)


def test_thermal_curves_peak_where_named():
    p = DEFAULT_PARAMS
    assert diapause_exit_probability([p["tlike"]], p["tmin"], p["tlike"], p["tmax"])[0] == pytest.approx(1)
    assert diapause_exit_probability([p["tmin"]], p["tmin"], p["tlike"], p["tmax"])[0] == pytest.approx(0)
    assert growth_rate([p["topt"]], p["ctmin"], p["topt"], p["ctmax"])[0] == pytest.approx(1)
    assert growth_rate([p["ctmax"]], p["ctmin"], p["topt"], p["ctmax"])[0] == pytest.approx(0)


def test_mendelian_inheritance_takes_one_allele_from_each_parent():
    rng = np.random.default_rng(1)
    g = np.array([[[0, 0]] * 10, [[1, 1]] * 10], dtype=np.int8)  # homozygous 0 x homozygous 1
    off = inherit_genomes(g, np.zeros(100, int), np.ones(100, int), 0, rng)
    assert (off[:, :, 0] == 0).all() and (off[:, :, 1] == 1).all()


def test_inheritance_preserves_allele_frequencies_in_expectation():
    rng = np.random.default_rng(2)
    g = initial_genomes(400, np.full(100, 0.3), rng)
    mothers, fathers = pair_breeders(400, 10_000, rng)
    off = inherit_genomes(g, np.repeat(mothers, 50), np.repeat(fathers, 50), 0, rng)
    assert off.mean() == pytest.approx(g.mean(), abs=0.01)


def test_mutation_rate():
    rng = np.random.default_rng(3)
    g = np.zeros((1, 500, 2), dtype=np.int8)
    off = inherit_genomes(g, np.zeros(2000, int), np.zeros(2000, int), 0.01, rng)
    assert off.mean() == pytest.approx(0.01, rel=0.05)


def test_pairs_have_distinct_parents():
    m, f = pair_breeders(3, 1000, np.random.default_rng(4))
    assert len(m) == 1 and m[0] != f[0]
    m, f = pair_breeders(50, 1000, np.random.default_rng(4))
    assert len(m) == 25 and (m != f).all()
    assert len(pair_breeders(1, 10, np.random.default_rng(4))[0]) == 0


def test_find_breeders_respects_cutoff_and_eligibility():
    sizes = np.tile(np.arange(10.0), (3, 1))  # reach size 5 at timestep 5
    active = np.ones_like(sizes)
    mask, t = find_breeders(sizes, active, np.array([True, True, False]), 5, None)
    assert mask.tolist() == [True, True, False] and t[0] == 5
    mask, _ = find_breeders(sizes, active, np.ones(3, bool), 5, 4)
    assert not mask.any()


def test_gst():
    assert nei_gst([0.2, 0.7], [0.2, 0.7]) == pytest.approx(0)
    assert nei_gst([0.0, 1.0], [1.0, 0.0]) == pytest.approx(1)
    assert np.isnan(nei_gst([0, 1], [0, 1]))
    assert expected_gst(100, 0.01) == pytest.approx(1 / 17)


def test_rolling_gst_needs_both_parities():
    years = np.array([1, 3, 5])
    freqs = np.full((3, 4), 0.5)
    assert np.isnan(rolling_gst(years, freqs, np.array([10, 10, 10]), 4)).all()


def test_single_cohort_without_switching_never_produces_even_year_breeders():
    sim = allochron_simulation(seed=5, development="fixed", fixed_switch_rate=0, **SHORT)
    assert sim.loc[sim["year"] % 2 == 0, "n_breeders"].fillna(0).eq(0).all()
    assert sim["switch_rate"].dropna().eq(0).all()


def test_min_winters_sets_minimum_generation_time():
    sim = allochron_simulation(seed=6, climate_shift=0, min_winters=2, **SHORT)
    assert sim["generation_time"].dropna().min() >= 2


def test_no_switching_with_both_cohorts_builds_differentiation():
    sim = allochron_simulation(seed=7, development="fixed", fixed_switch_rate=0,
                               init_mode="mixed", n_years=200, n_ind=100, n_loci=100)
    assert sim["gst"].iloc[-1] > 0.2
