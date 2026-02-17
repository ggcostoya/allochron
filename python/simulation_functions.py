## Libraries ----

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import math
import random

## Functions ----

# generate initial population
def generate_initial_population(n_ind, size_mean, size_sd):
    
    # generate initial gentoypes sizes and ages
    genotypes = np.random.normal(0, 1, n_ind)
    sizes = np.random.normal(size_mean, size_sd, n_ind)
    sizes = np.where(sizes < 0, 0, sizes)  # set negative sizes to 0
    ages = np.zeros(n_ind)

    return genotypes, sizes, ages

# simulate temperature series
def simulate_temperature(
    n_timesteps, min_temp, max_temp, timestep_min_temp, macro_noise,
    n_ind, micro_noise
    ):

    # define general parameters
    mean_temp = (max_temp + min_temp) / 2
    amplitude = (max_temp - min_temp) / 2
    omega = 2 * math.pi / n_timesteps
    phi = n_timesteps * (90/365)

    # define temperatures
    temps = np.zeros((n_ind, n_timesteps))

    # generate individual-specific temperature offsets each year
    if n_ind > 1 and micro_noise > 0:
        individual_offsets = np.random.normal(0, micro_noise, (n_ind, 1))
    else:
        individual_offsets = 0

    # calculate macro temperature
    mult = np.sin(omega * (np.arange(n_timesteps) - timestep_min_temp - phi))
    base_temps = mean_temp + amplitude * mult
    macro_noise_values = np.random.normal(0, macro_noise, n_timesteps)
    macro_temps = base_temps + macro_noise_values

    # add microclimatic variation
    temps = macro_temps + individual_offsets
    
    return temps

# simulate diapause states
def simulate_diapause(year_temps, tmin, tlike, tmax):

    # initialize diapause states and diapause transition probs objects
    diap_states = np.zeros_like(year_temps)
    diap_trans_prob = np.zeros_like(year_temps)

    # calculate scaling factor
    ps = - ((tlike - tmax) / 4)

    # estimate transition probabilities
    mask_lt = year_temps < tlike
    diap_trans_prob[mask_lt] = 1 - ((year_temps[mask_lt] - tmin) / (tlike - tmin)) ** 2
    mask_ge = year_temps >= tlike
    diap_trans_prob[mask_ge] = np.exp(- ((year_temps[mask_ge] - tlike) / (2 * ps)) ** 2)
    diap_trans_prob = np.where(diap_trans_prob < 0, 0, diap_trans_prob)

    # simulate diapause transitions
    diap_transitions = np.random.binomial(1, diap_trans_prob)

    # find midpoint of time series
    half_point = diap_transitions.shape[1] // 2

    # simulate diapause states
    for i in range(diap_transitions.shape[0]):

        # find diapause exit and entry indices
        ind_diap_transitions = diap_transitions[i]
        # find diapause exit index
        if np.any(ind_diap_transitions[:half_point] == 1):
            diap_exit_index = np.argmax(ind_diap_transitions[:half_point] == 1)
        else:
            diap_exit_index = -1
        # find diapause entry index
        if np.any(ind_diap_transitions[half_point:] == 1):
            diap_entry_index = half_point + np.argmax(ind_diap_transitions[half_point:] == 1)
        else:
            diap_entry_index = -1

        # set diapause states
        if diap_exit_index != -1 and diap_entry_index != -1:
            diap_states[i, diap_exit_index:diap_entry_index] = 1
        elif diap_exit_index != -1 and diap_entry_index == -1:
            diap_states[i, diap_exit_index:] = 1

    return diap_states

# simulate growth
def simulate_growth(initial_sizes, diapause_states, year_temps, ctmin, topt, ctmax):

    # initialize sizes and growth rates arrays
    sizes = np.zeros_like(year_temps)
    sizes[:, 0] = initial_sizes
    growth_rates = np.zeros_like(year_temps)

    # calculate scaling factor
    ps = - ((ctmin - topt) / 4)

    # simulate growth
    mask_lt = year_temps < topt
    growth_rates[mask_lt] = np.exp(- ((year_temps[mask_lt] - topt) / (2 * ps)) ** 2)
    mask_ge = year_temps >= topt
    growth_rates[mask_ge] = 1 - ((year_temps[mask_ge] - ctmax) / (topt - ctmax)) ** 2
    growth_rates = np.where(growth_rates < 0, 0, growth_rates)
    growth_rates = growth_rates * diapause_states
    cummulative_growth = np.cumsum(growth_rates, axis=1)
    sizes += cummulative_growth
    
    return sizes

# simulate reproduction
def simulate_reproduction(sizes, genotypes, size_threshold, K, fecundity, mu, mu_sd):

    # identify reproducers by checking all individuals that reached size threshold
    reproducers_idxs = np.max(sizes, axis=1) >= size_threshold
    reproducers_mask = reproducers_idxs

    # get reproducer genotypes
    reproducer_genotypes = genotypes[reproducers_mask]

    # if some individuals reproduced
    if np.sum(reproducers_mask) > 1:

        # determine reproducer times
        reproducer_times = np.argmax(sizes[reproducers_mask, :] >= size_threshold, axis=1)

        # check how many matings can occur based on K
        if len(reproducer_genotypes) > K:
            n_matings = K
        else:
            n_matings = len(reproducer_genotypes)/2
        
        # initialize offspring birth times and genotypes
        offspring_birth_times = []
        offspring_genotypes = []

        # simulate matings
        for i in range(int(n_matings)):

            # determin offspring birth times
            parent1_idx, parent2_idx = random.sample(range(len(reproducer_genotypes)), 2)
            mating_birth_times = np.max([reproducer_times[parent1_idx], reproducer_times[parent2_idx]])
            offspring_birth_times.append(np.repeat(mating_birth_times, fecundity))

            # determine offspring genotypes
            mean_parent_genotype = np.mean([reproducer_genotypes[parent1_idx], reproducer_genotypes[parent2_idx]])
            offspring_mutations = np.random.binomial(1, mu, fecundity) * np.random.normal(0, mu_sd, fecundity)
            offspring_genotypes.append(mean_parent_genotype + offspring_mutations)
        
        # collapse birth times and genotypes lists
        offspring_birth_times = np.concatenate(offspring_birth_times)
        offspring_genotypes = np.concatenate(offspring_genotypes)
        
        return offspring_birth_times, offspring_genotypes, reproducer_genotypes, reproducers_mask
    
    else:

        # return empty lists if no reproduction occured
        return [], [], [], []

# full simulation function
def allochron_simulation(n_years, n_ind, size_mean, size_sd, n_timesteps, min_temp, max_temp, timestep_min_temp, macro_noise, micro_noise, tmin, tlike, tmax, ctmin, topt, ctmax, size_threshold, K, fecundity, mu, mu_sd):
    """
    Simulates the allochronistic population dynamics of a species over a given number of years.
    """
    # generate initial population
    population = generate_initial_population(n_ind, size_mean, size_sd)

    # create an empty list to store simulation results
    results_list = []

    # loop over years
    for year in range(n_years):
        
        # simulate temperature for the year
        year_temps = simulate_temperature(
            n_timesteps, min_temp, max_temp, timestep_min_temp,
            macro_noise, n_ind, micro_noise
        )

        # simulate diapause states
        diapause_states = simulate_diapause(year_temps, tmin, tlike, tmax)

        # simulate growth
        adult_sizes = simulate_growth(initial_sizes = population[1], 
                                      diapause_states = diapause_states,
                                      year_temps = year_temps,
                                      ctmin = ctmin, topt = topt, ctmax = ctmax
        )

        # simulate reproduction
        offspring_birth_times, offspring_genotypes, reproducer_genotypes, reproducers_idxs = simulate_reproduction(
            adult_sizes, population[0], size_threshold, K, fecundity, mu, mu_sd
        )

        # simulate offspring temperatures, diapause and growth
        if len(offspring_birth_times) > 0:

            # initialize offspring sizes and ages
            offspring_sizes = np.zeros(len(offspring_genotypes))
            offspring_ages = np.zeros(len(offspring_genotypes))

            # simulate temperatures for offspring
            offspring_temps = simulate_temperature(
                n_timesteps, min_temp, max_temp, timestep_min_temp,
                macro_noise, len(offspring_genotypes), micro_noise
            )

            # simulate offspring diapause states
            offspring_diapause_states = simulate_diapause(offspring_temps, tmin, tlike, tmax)

            # set all offspring diapause states to zero before their birth time
            for i in range(len(offspring_birth_times)):
                birth_time = offspring_birth_times[i]
                offspring_diapause_states[i, :int(birth_time)] = 0

            # simulate offspring growth
            offspring_sizes = simulate_growth(
                offspring_sizes, offspring_diapause_states, offspring_temps, ctmin, topt, ctmax
            )

        else:

            offspring_sizes = np.array([])
            offspring_ages = np.array([])

        # get number of reproducers, average age and average genenotype of reproducers for a given year
        n_reproducers_year = np.sum(reproducers_idxs)

        if n_reproducers_year > 0:
            age_reproducers_year = np.mean(population[2][reproducers_idxs])
            genotype_reproducers_year = np.mean(reproducer_genotypes)
            size_reproducers_year = np.mean(np.max(adult_sizes[reproducers_idxs, :], axis=1))
            non_reproducers_idxs = np.where(reproducers_idxs == False)[0]
        else:
            age_reproducers_year = np.nan
            genotype_reproducers_year = np.nan
            size_reproducers_year = np.nan
            non_reproducers_idxs = np.arange(len(population[0]))

        # get the maximum size reached by each adult and offspring individual that year and combine them
        surviving_adult_sizes = adult_sizes[non_reproducers_idxs, :]
        max_surviving_adult_sizes = surviving_adult_sizes[:, -1]
        max_offspring_sizes = offspring_sizes[:, -1] if len(offspring_sizes) > 0 else np.array([])
        max_population_sizes = np.concatenate((max_surviving_adult_sizes, max_offspring_sizes))

        # combine genotypes
        combined_genotypes = np.concatenate((population[0][non_reproducers_idxs], offspring_genotypes))

        # update adult ages and combine with offspring ages
        updated_adult_ages = population[2][non_reproducers_idxs] + 1
        combined_ages = np.concatenate((updated_adult_ages, offspring_ages))

        # sample n_ind individuals for the next year based on size, if less 
        # than n_ind individuals are alive, take all. 
        if len(combined_genotypes) > n_ind:

            # probabilities base for each individual as 1/number of individuals
            base_probabilities = np.ones(len(combined_genotypes)) / len(combined_genotypes)
            size_probabilities = max_population_sizes / np.sum(max_population_sizes)
            combined_probabilities = (base_probabilities + size_probabilities) / 2
            
            # sample individuals based on combined probabilities
            selected_indices = np.random.choice(
                len(combined_genotypes), n_ind, replace=False, p=combined_probabilities
            )
            
            next_year_genotypes = combined_genotypes[selected_indices]
            next_year_sizes = max_population_sizes[selected_indices]
            next_year_ages = combined_ages[selected_indices]
        else:
            next_year_genotypes = combined_genotypes
            next_year_sizes = max_population_sizes
            next_year_ages = combined_ages
        
        # update population for the next year
        population = (next_year_genotypes, next_year_sizes, next_year_ages)

        # append results to list
        results_list.append({
            'year': year,
            'population_size': len(population[0]),
            'genotype_reproducers': genotype_reproducers_year,
            'size_reproducers': size_reproducers_year
        })

    # create DataFrame from list of results
    sim_results = pd.DataFrame(results_list)
    
    return sim_results