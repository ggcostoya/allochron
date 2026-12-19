# Changelog

All changes to the allochron model and project, newest first. The website's
[Model structure](model-structure.qmd) page documents the current model in full.

## Website: explanations, diagrams and Sierra Nevada style (2026-12-18)

No change to the model or the data; documentation and presentation only.

- **Model structure** rewritten for non-specialists. Each step is explained in
  words, then as equations, then with a figure. New material:
  - a notation table;
  - "The key idea" (cohorts, parity and switching), with a timeline diagram;
  - a figure that follows one individual through a year;
  - "Where switching comes from": generation-time distributions of 2,000
    newborns under the baseline and two-winter rules;
  - a Mendelian inheritance diagram;
  - the meaning of G_ST, including the identity H_T − H_S = (p_odd − p_even)²/2;
  - a short derivation of the two-cohort island model 1/(1 + 16Nm), with a
    table of the switching rates and time scales that give Castle Peak's G_ST;
  - Mermaid flowcharts of the annual loop, diapause states and the island
    model.
- **Hypothetical simulations**: new diagram of the causal chain, a
  "How the runs are summarised" section with each summary's formula, a note on
  reading log axes, a schematic of the three regimes, and the batch scripts
  folded into collapsible boxes.
- **Castle Peak**: schematic of the odd/even abundance pattern.
- **Style**: Sierra Nevada palette (pine, alpine lake, glacier, granite,
  meadow, alpenglow, manzanita, on a warm "snow" background) in `theme.scss`,
  `styles.css` and `R/plot-theme.R`. Serif type (Source Serif 4 on the site;
  PT Serif in the figures). Python figures now scale to the text column
  instead of overflowing it.

## v0.2: cohort switching, neutral genome and single-cohort starts (2026-12-18)

The goal of this version is a model that can produce odd/even differentiation
comparable to Castle Peak (G_ST ≈ 0.05), and measure why it does or doesn't.
Version 0.1 gave odd/even differentiation of about 1e-4 because (i) individuals
switched cohort very often, (ii) the scalar "genotype" lost its variance within
about 20 years, (iii) runs were too short for drift, and (iv) runs started with
both cohorts already present.

### 1. Neutral multi-locus genome (replaces the scalar genotype)
- Each individual carries a diploid genome of `n_loci` (default 200) unlinked
  biallelic neutral loci, stored as an int8 array (n, n_loci, 2).
- **Mendelian inheritance** (`inherit_genomes()`): each offspring gets one
  random allele per locus from each parent. Each allele mutates (flips)
  with probability `mu_locus` (default 1e-4).
- Founder allele frequencies are drawn from Uniform(`init_freq_min`,
  `init_freq_max`) = U(0.1, 0.9).
- **Nei's G_ST** between odd- and even-year breeders (`nei_gst()`), computed
  as in Halsch et al. 2026: (mean H_T − mean H_S) / mean H_T across loci. It is
  reported every year over a sliding window of `gst_window` (20) years
  (`rolling_gst()`), together with the breeders' mean expected heterozygosity.
- Removed: the scalar `genotype`, its mid-parent inheritance, and the
  parameters `mu` and `mu_sd`. Removed the metrics `odd_even_genotype_diff()` and
  `odd_even_differentiation()`.

### 2. Realized cohort switching is measured
- Every individual records its birth year (and birth timestep).
- Each year the model outputs `switch_rate`: the share of breeders whose
  generation time (breeding year − birth year) is odd, i.e. who breed in the
  other parity of year than their parents. Also `generation_time`,
  `breeding_time` and `n_offspring`.
- `expected_gst()` gives the finite-island equilibrium for two cohorts,
  F_ST = 1 / (1 + 16 N m), to compare with simulated G_ST.
- New control mode `development = "fixed"`: each newborn gets a generation time
  of `fixed_generation_time` (2) years, ±1 year with probability
  `fixed_switch_rate`. This imposes a known switching rate and is used to
  validate the genome and G_ST code (`scripts/run-validation-sims.py`).

### 3. Development can be canalised (new, optional mechanisms)
All default to the v0.1 behaviour so their effects can be compared:
- `micro_mode = "lifetime"`: the microhabitat offset is drawn once at birth and
  kept for life (default `"annual"`: redrawn every year, as before).
- `min_winters`: number of winters an individual must survive before it can
  breed (default 1 = not in its birth year, as before; 2 = obligate
  two-year minimum, like *Oeneis* larvae overwintering twice).
- `maturation_cutoff`: last timestep at which breeding is possible. Individuals
  that reach the size threshold later wait and breed at their first active
  timestep of the next year (default `None` = no cut-off).
- Breeding now requires the individual to be **active** (out of diapause). Before,
  this was implicit because size only increases while active. It matters now
  that individuals can carry an above-threshold size into a new year.

### 4. Longer runs
- Default `n_years` is now 500 (was 50), about 250 generations at a 2-year
  cycle. Summaries use the last 50 years (was 10).
- The model is faster: mating is vectorized (`pair_breeders()` draws all pairs at once
  and guarantees two distinct parents), diapause is vectorized, and per-run
  grids are run in parallel by `allochron/batch.py::run_grid()`.

### 6. Single-cohort start (founder scenario)
- `init_mode = "single_cohort"` (new default): the population is founded by one
  brood of `n_ind` newborns born in year 1 at timestep `init_birth_time` (20).
  Years are now numbered from 1, so the founding cohort breeds in **odd** years
  and an even-year cohort can only arise from switchers. This matches the
  inferred history at Castle Peak, where the even-year population is derived
  from the odd-year one.
- `init_mode = "mixed"`: two founding broods of `n_ind / 2`, born in years 1
  and 2 (both cohorts present from the start; used in the validation runs).
- `off_year_establishment()` returns the first year in which, over a 10-year
  window, even-year breeders number at least 20% of odd-year breeders.
- Removed: `size_mean`, `size_sd` and `generate_initial_population()`. Founders
  are now newborns (size 0), not adults with a size distribution.

### Results with v0.2
- Control runs reproduce the island-model relationship between switching rate and G_ST
  (within a factor of about 2). Castle Peak's G_ST of 0.048 corresponds to about 1.5% of
  breeders switching cohort per generation.
- Starting from a single cohort, the **two-winter minimum** is the mechanism that
  matters. A lifetime microhabitat or a late-season cut-off alone leave switching at
  45–99% and G_ST at about 1e-4.
- With a two-winter minimum, there are three climate regimes: a single cohort
  (warm, no switching); an established, differentiated off-year cohort (intermediate,
  G_ST 0.01–0.4, Castle-Peak-like near a −3 °C shift); and panmictic cohorts (cold,
  frequent switching).
- In the model, off-year cohorts arise where development is *extended* to three
  years (the cold edge of the two-year regime), not by *compression* to one year as
  Halsch et al. suggest for long-season Castle Peak. This is an open question for v0.3.
- Run time: the full climate × scenario grid (650 runs × 500 years) takes about 23 min
  on 16 cores.

### Other changes
- **Weather is shared within a year.** v0.1 drew independent weather series for
  adults and for newborns in the same year. Now one series is drawn per year
  (`simulate_macroclimate()`) and each individual adds its microhabitat
  offset (`individual_temperatures()`). This replaces `simulate_temperature()`.
- `allochron_simulation(params=None, seed=None, **overrides)` now takes
  parameters as a dict and/or keyword overrides of `DEFAULT_PARAMS` (unknown
  names raise an error), instead of 21 positional arguments. New parameter
  `climate_shift` is added to `min_temp` and `max_temp`.
- Output columns: `year, population_size, n_breeders, n_offspring, switch_rate,
  generation_time, breeding_time, size_breeders, heterozygosity, gst`. The
  `age_reproducers` column is replaced by `generation_time` (= old age + 1).
- Unit tests in `tests/test_model.py` (pytest).
- New experiments: `scripts/run-validation-sims.py` (G_ST vs a known switching
  rate) and `scripts/run-hypothetical-sims.py`, rewritten as climate shift
  (−6 to 0 °C) × five development scenarios, starting from a single cohort.

## v0.1: tidy-up and site restructure (2026-12-18)

- Restructured the repository to follow the paper Quarto website template:
  a `Start Here` index, one page per step, a navbar, an announcement banner, the
  cosmo + `theme.scss` + `styles.css` styling, `R/plot-theme.R`, and rendering to
  `docs/` with `freeze: auto`.
- Moved the Python code into the `allochron/` package (`model.py`,
  `params.py`, `metrics.py`). Batch scripts went into `scripts/`, outputs into `data/`.
- **Bug fixes:**
  - Both thermal curves had their quadratic branches inverted. Growth was 0
    at `topt` and maximal at and above `ctmax`. The diapause switch
    probability was 1 at `tmin` and about 0 just below `tlike`.
  - The old results page kept only the last replicate of each combination.
  - Runs had no seeds. All randomness now goes through one
    `numpy.random.Generator` per run.
  - The number of matings jumped at `K`. It is now `min(K, n // 2)`.
  - Temperatures had the wrong array shape with one individual or zero micro-noise.
  - Extinction, and a pool where every size is 0, were not handled.
- Results with v0.1: generation time went from 1 year (warm) to more than 7
  years (cold), odd and even cohorts were always about equally large, and
  odd/even differentiation was about 1e-4.
