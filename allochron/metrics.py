"""Population-genetic and cohort summaries.

`nei_gst()` follows Halsch et al. (2026): G_ST = (mean H_T - mean H_S) /
mean H_T, averaging expected heterozygosities across loci before taking the
ratio.
"""

import numpy as np
import pandas as pd


def heterozygosity(freqs):
    """Expected heterozygosity 2p(1 - p) of biallelic loci."""
    freqs = np.asarray(freqs, dtype=float)
    return 2 * freqs * (1 - freqs)


def nei_gst(p1, p2):
    """Nei's G_ST between two populations from per-locus allele frequencies.

    H_S is the mean of the two populations' expected heterozygosities, H_T
    is the heterozygosity of the pooled frequencies. Both are averaged over
    loci before the ratio. Returns NaN if the loci are all fixed.
    """
    p1, p2 = np.asarray(p1, dtype=float), np.asarray(p2, dtype=float)
    hs = (heterozygosity(p1) + heterozygosity(p2)) / 2
    ht = heterozygosity((p1 + p2) / 2)
    mean_ht = ht.mean()
    return (mean_ht - hs.mean()) / mean_ht if mean_ht > 0 else np.nan


def expected_gst(n_per_cohort, switch_rate, n_demes=2):
    """Equilibrium differentiation under the finite island model.

    F_ST = 1 / (1 + 4 N m (d / (d - 1))^2), with N breeders per cohort, m the
    share of breeders that switch cohort per generation and d = 2 cohorts
    (odd and even years), i.e. F_ST = 1 / (1 + 16 N m).
    """
    n = np.asarray(n_per_cohort, dtype=float)
    m = np.asarray(switch_rate, dtype=float)
    return 1 / (1 + 4 * n * m * (n_demes / (n_demes - 1)) ** 2)


def rolling_gst(years, freqs, n_breeders, window):
    """G_ST between odd- and even-year breeders in a sliding window of years.

    For each year, allele frequencies of the breeders of the last `window`
    years are pooled by parity (weighted by the number of breeders), and
    G_ST is computed between the odd and even pools. NaN where either
    parity had no breeders in the window.
    """
    years = np.asarray(years)
    n = np.asarray(n_breeders, dtype=float)
    counts = np.nan_to_num(np.asarray(freqs, dtype=float)) * n[:, None]
    out = np.full(len(years), np.nan)
    odd = years % 2 == 1
    # cumulative allele counts and breeder numbers per parity -> O(1) windows
    cum = {}
    for name, mask in (("odd", odd), ("even", ~odd)):
        c = np.vstack([np.zeros(counts.shape[1]), np.cumsum(counts * mask[:, None], axis=0)])
        w = np.concatenate([[0], np.cumsum(n * mask)])
        cum[name] = (c, w)
    for i in range(len(years)):
        lo = max(0, i - window + 1)
        pools = []
        for name in ("odd", "even"):
            c, w = cum[name]
            weight = w[i + 1] - w[lo]
            if weight == 0:
                break
            pools.append((c[i + 1] - c[lo]) / weight)
        if len(pools) == 2:
            out[i] = nei_gst(*pools)
    return out


def off_year_establishment(years, n_breeders, threshold=0.2, window=10):
    """First year at which the even-year (off-year) cohort is established.

    Established = over the last `window` years, mean even-year breeders >=
    `threshold` x mean odd-year breeders. NaN if never.
    """
    df = pd.DataFrame({"year": years, "n": n_breeders}).fillna(0)
    odd = df["n"].where(df["year"] % 2 == 1, 0).rolling(window).sum() / (window / 2)
    even = df["n"].where(df["year"] % 2 == 0, 0).rolling(window).sum() / (window / 2)
    ok = (odd > 0) & (even >= threshold * odd)
    return df.loc[ok, "year"].iloc[0] if ok.any() else np.nan


def summarise_run(sim, last_n_years=50):
    """One-row summary (a dict) of a single simulation run.

    Over the last `last_n_years` years: final rolling G_ST, mean G_ST,
    breeder-weighted switching rate, cohort balance (smaller / larger mean
    number of breeders of the odd and even cohorts), mean generation time,
    breeders per cohort, mean heterozygosity; plus extinction and the year of
    off-year cohort establishment.
    """
    last = sim[sim["year"] > sim["year"].max() - last_n_years]
    n = last["n_breeders"].fillna(0)
    odd_mean = n[last["year"] % 2 == 1].mean()
    even_mean = n[last["year"] % 2 == 0].mean()
    big = max(odd_mean, even_mean)
    return {
        "gst_final": sim["gst"].iloc[-1],
        "gst_mean": last["gst"].mean(),
        "switch_rate": np.average(last["switch_rate"].fillna(0), weights=n) if n.sum() else np.nan,
        "cohort_balance": min(odd_mean, even_mean) / big if big > 0 else np.nan,
        "breeders_odd": odd_mean,
        "breeders_even": even_mean,
        "generation_time": np.average(last["generation_time"].fillna(0), weights=n) if n.sum() else np.nan,
        "heterozygosity": last["heterozygosity"].mean(),
        "extinct": bool(sim["population_size"].iloc[-1] == 0),
        "establishment_year": off_year_establishment(sim["year"], sim["n_breeders"]),
    }
