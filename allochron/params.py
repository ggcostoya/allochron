"""Default parameters of the allochron simulation.

This is the single source of parameter values. `allochron_simulation()`
starts from `DEFAULT_PARAMS` and the batch scripts and website pages override
only what they vary. Temperatures are in degrees C, time is in timesteps
(52 timesteps = 1 year, i.e. weekly resolution), size is in arbitrary units.

The defaults reproduce the development rules of the first version of the
model (annual microhabitat offsets, no minimum number of winters, no
late-season cut-off), so the effect of each new mechanism (see CHANGELOG.md)
can be measured by switching it on.
"""

DEFAULT_PARAMS = {
    # --- run length, population and founders ---
    "n_years": 500,            # number of simulated years (years are numbered 1..n_years)
    "n_ind": 500,              # carrying capacity: individuals kept at the end of each year
    "init_mode": "single_cohort",  # "single_cohort": one founding brood born in year 1 (odd);
                               # "mixed": two founding broods of n_ind/2, born in years 1 and 2
    "init_birth_time": 20,     # timestep at which founding broods are born

    # --- climate ---
    "n_timesteps": 52,         # timesteps per year
    "min_temp": -10,           # minimum of the seasonal cycle (before climate_shift)
    "max_temp": 20,            # maximum of the seasonal cycle (before climate_shift)
    "climate_shift": 0,        # added to min_temp and max_temp (warmer > 0, colder < 0)
    "timestep_min_temp": 2,    # timestep at which the minimum temperature occurs
    "macro_noise": 1,          # SD of weekly weather noise, shared by all individuals in a year
    "micro_noise": 1,          # SD of individual microhabitat temperature offsets
    "micro_mode": "annual",    # "annual": offsets redrawn every year;
                               # "lifetime": drawn once at birth and kept for life

    # --- diapause (activity) thermal curve ---
    "tmin": -6,                # below this temperature diapause switches never happen
    "tlike": 0.6,              # temperature at which a diapause switch is most likely
    "tmax": 31,                # upper limit of the diapause switch curve

    # --- growth thermal performance curve ---
    "ctmin": 2,                # critical thermal minimum for growth
    "topt": 30,                # optimal temperature for growth (1 size unit per week)
    "ctmax": 37,               # critical thermal maximum for growth

    # --- development rules ---
    "development": "thermal",  # "thermal": breed when size >= size_threshold (subject to the
                               # rules below); "fixed": control mode, breed exactly at the
                               # generation time assigned at birth (see fixed_* below)
    "size_threshold": 5,       # size at which an individual can breed (then it dies)
    "min_winters": 1,          # winters an individual must survive before it can breed
                               # (1 = not in its birth year; 2 = obligate two-winter cycle)
    "maturation_cutoff": None, # last timestep of the year at which breeding is possible;
                               # individuals maturing later wait until next year (None = no cut-off)
    "fixed_generation_time": 2,  # "fixed" mode: generation time (years) of non-switchers
    "fixed_switch_rate": 0.0,  # "fixed" mode: probability that a newborn breeds one year
                               # earlier or later (half each) than fixed_generation_time

    # --- reproduction ---
    "K": 200,                  # maximum number of matings per year
    "fecundity": 20,           # offspring per mating

    # --- neutral genome ---
    "n_loci": 200,             # unlinked, diploid, biallelic neutral loci
    "mu_locus": 1e-4,          # per-allele, per-offspring mutation (allele flip) probability
    "init_freq_min": 0.1,      # founder allele frequencies are drawn from
    "init_freq_max": 0.9,      #   Uniform(init_freq_min, init_freq_max)

    # --- outputs ---
    "gst_window": 20,          # years pooled to compute the rolling odd/even G_ST
}
