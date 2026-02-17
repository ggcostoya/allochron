# load libraries
import matplotlib.pyplot as plt
import pandas as pd

# import custom functions
from simulation_functions import (
    generate_initial_population,
    simulate_temperature,
    simulate_diapause,
    simulate_growth,
    simulate_reproduction,
    allochron_simulation
)

# define range of values for macro and micro noise
macro_noise_values = [0.5, 1, 2]
micro_noise_values = [0.5, 1, 2]
climate = range(-10, 10, 1)

# define number of simulation replicates for each combination
n_replicates = 10

# define empty df to store simulation results
simulation_results = pd.DataFrame(columns=['replicate', 'climate', 'macro_noise', 'micro_noise', 'year', 'genotype_reproducers','size_reproducers', 'population_size'])

# loop through all combinations of macro and micro noise values and run simulations
for macro_noise in macro_noise_values:
    for micro_noise in micro_noise_values:
        for climate_value in climate:
            for replicate in range(n_replicates):

                # print message to track progress
                print(f"Running simulation with macro noise = {macro_noise} and micro noise = {micro_noise}, climate = {climate_value}, replicate = {replicate}")

                # run simulation i
                sim_i = allochron_simulation(
                    n_years = 50,
                    n_ind = 500,
                    size_mean = 5,
                    size_sd = 1,
                    n_timesteps = 52,
                    min_temp = -10 + climate_value,
                    max_temp = 20 + climate_value,
                    timestep_min_temp = 2,
                    macro_noise = macro_noise,
                    micro_noise = micro_noise,
                    tmin = -6,
                    tlike = 0.6,
                    tmax = 31,
                    ctmin = 2,
                    topt = 30,
                    ctmax = 37,
                    size_threshold = 5,
                    K = 200,
                    fecundity = 20,
                    mu = 0.001,
                    mu_sd = 0.01
                )

                # bind simulation results to df
                sim_i['macro_noise'] = macro_noise
                sim_i['micro_noise'] = micro_noise
                sim_i['climate'] = climate_value
                sim_i['replicate'] = replicate
                simulation_results = pd.concat([simulation_results, sim_i], ignore_index=True)

# filter simulation results to get only the last 10 years of the simulation
last_10_years = simulation_results['year'].max() - 10
simulation_results_last_10_years = simulation_results[simulation_results['year'] > last_10_years]

# get average genotype differences between reproducers of even and odd years in the last 10 years of the simulation for every simulation run
avg_genotype_diff = simulation_results_last_10_years.groupby(['macro_noise', 'micro_noise', 'climate', 'replicate']).apply(
    lambda x: abs(x[x['year'] % 2 == 0]['genotype_reproducers'].mean() - x[x['year'] % 2 == 1]['genotype_reproducers'].mean())
).reset_index(name='avg_genotype_diff')

# save avg_genotype_diff to csv
avg_genotype_diff.to_csv('avg_genotype_diff.csv')