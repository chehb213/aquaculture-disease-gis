"""
network_model.py — Method 2: dynamic outbreak spread across the farm
network, using an exact event-driven (Gillespie) stochastic simulation —
the same algorithm used for the exact method in the earlier Monte Carlo
radioactive-decay project, here applied to farm-to-farm disease
transmission instead of nucleus-to-nucleus decay.

Model
-----
Each farm is a node with an SIR state: Susceptible, Infected, Recovered.
Two event types can fire, each with its own rate:

  1. Recovery:    I_i -> R_i           at rate  gamma * I_i
  2. Transmission: S_j -> I_j (from i) at rate  beta_ij * S_j * I_i

Transmission rate beta_ij follows a gravity-model form standard in spatial
epidemiology: it decays with distance between farms and is amplified by
each farm's local environmental risk score (from risk_map.py), so a
high-risk, nearby farm is a much stronger source of transmission than a
low-risk, distant one:

    beta_ij = beta0 * risk_i * risk_j * exp(-distance_ij / length_scale)

At each step, the waiting time to the *next* event (of any kind, at any
farm) is drawn from an Exponential distribution with rate equal to the sum
of all current event rates - this is exact, not a fixed-dt approximation,
exactly mirroring the Gillespie method from the decay project.
"""

from dataclasses import dataclass, field

import numpy as np

from environment import Region, sample_at
from risk_map import RiskMap


@dataclass
class OutbreakResult:
    times: list
    S: np.ndarray   # (n_events, n_farms)
    I: np.ndarray
    R: np.ndarray
    farm_names: list
    distance_km: np.ndarray


def _pairwise_distance_km(region: Region) -> np.ndarray:
    coords = region.farm_km_coords()
    diff = coords[:, None, :] - coords[None, :, :]
    return np.sqrt((diff ** 2).sum(axis=-1))


def simulate_outbreak(
    region: Region,
    risk_map: RiskMap,
    initial_infected_farms,
    beta0: float = 0.9,
    gamma: float = 0.15,
    length_scale_km: float = 4.0,
    t_max: float = 60.0,
    seed: int = 7,
    farm_population: int = 5000,
) -> OutbreakResult:
    rng = np.random.default_rng(seed)
    n = len(region.farm_names)

    farm_risk = sample_at(risk_map.composite, region.farm_xy)
    distance_km = _pairwise_distance_km(region)

    # Precompute pairwise transmission coefficients (excluding self-pairs)
    beta_ij = beta0 * np.outer(farm_risk, farm_risk) * np.exp(-distance_km / length_scale_km)
    np.fill_diagonal(beta_ij, 0.0)

    S = np.full(n, farm_population, dtype=float)
    I = np.zeros(n, dtype=float)
    R = np.zeros(n, dtype=float)
    for idx in initial_infected_farms:
        S[idx] -= 1
        I[idx] += 1

    t = 0.0
    times = [t]
    S_hist, I_hist, R_hist = [S.copy()], [I.copy()], [R.copy()]

    # Normalize population scale so rates stay numerically sane regardless
    # of farm_population magnitude (rates below are per-fraction, not raw counts).
    while t < t_max and I.sum() > 0:
        # Frequency-dependent force of infection: for each target farm j,
        # the rate of new infections is S_j * sum_i beta_ij * (I_i / N_i).
        # beta_ij is symmetric, so orientation of the matrix-vector product
        # doesn't matter here.
        i_frac = I / farm_population
        force_of_infection = beta_ij @ i_frac        # length n, indexed by target farm j
        infection_pressure = S * force_of_infection   # length n

        recovery_rates = gamma * I                    # per farm

        total_recovery = recovery_rates.sum()
        total_infection = infection_pressure.sum()
        total_rate = total_recovery + total_infection

        if total_rate <= 0:
            break

        dt = rng.exponential(1.0 / total_rate)
        t += dt
        if t > t_max:
            break

        # Choose which event fires
        if rng.uniform(0, total_rate) < total_recovery:
            # a recovery event, choose which farm proportional to its recovery rate
            probs = recovery_rates / total_recovery
            farm_idx = rng.choice(n, p=probs)
            I[farm_idx] -= 1
            R[farm_idx] += 1
        else:
            probs = infection_pressure / total_infection
            farm_idx = rng.choice(n, p=probs)
            if S[farm_idx] > 0:
                S[farm_idx] -= 1
                I[farm_idx] += 1

        times.append(t)
        S_hist.append(S.copy())
        I_hist.append(I.copy())
        R_hist.append(R.copy())

    return OutbreakResult(
        times=times,
        S=np.array(S_hist),
        I=np.array(I_hist),
        R=np.array(R_hist),
        farm_names=region.farm_names,
        distance_km=distance_km,
    )
