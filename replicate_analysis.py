"""replicate_analysis.py — N-replicate ensemble statistics for the
aquaculture-disease-gis pipeline.

Runs the exact event-driven (Gillespie) outbreak simulation N times per
beta0 value with independent random seeds, and reports the probability of
a major outbreak (Wilson 95% CI), the median and range of the final attack
rate among major outbreaks, and the median, interquartile range and full
range over all runs.

Rationale: the process is stochastic, so a single realisation can mislead.
Outbreaks seeded from a single index case sometimes fade out on their own
(stochastic extinction), and attack rates vary substantially across seeds.
Reporting the distribution makes the threshold comparison between
parameter values robust.

Usage (from the repository root):
    python replicate_analysis.py                     # defaults: beta0 0.35 & 0.55, N=100, t_max=1000
    python replicate_analysis.py --betas 0.30 0.40 0.50 --n-replicates 200
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

import numpy as np

from environment import generate_region, sample_at
from risk_map import compute_risk_map
from network_model import simulate_outbreak


def run_ensemble(betas, n_replicates, region_seed, gamma,
                 length_scale_km, t_max, farm_population,
                 establishment_threshold_pct=10.0):
    """For each beta0, report P(major outbreak) and the median attack rate
    conditional on establishment. The attack-rate distribution is bimodal
    (fade-out vs establishment), so these statistics are more informative
    than the unconditional median."""
    region = generate_region(grid_size=60, extent_km=30.0, n_farms=18,
                             seed=region_seed)
    risk_map = compute_risk_map(region)
    farm_risk = sample_at(risk_map.composite, region.farm_xy)
    seed_farm = int(np.argmax(farm_risk))
    print(f"Seeding at highest-risk farm: {region.farm_names[seed_farm]} "
          f"(risk score={farm_risk[seed_farm]:.3f})")

    header = (f"{'beta0':>6} {'P(major)':>9} {'median|est %':>13} "
              f"{'range|est %':>15} {'n_est':>7}")
    print(header)
    print("-" * len(header))
    summaries = []
    for beta0 in betas:
        attack_rates = []
        still_active = 0
        for rep in range(n_replicates):
            # Independent seed per replicate; region seed kept separate so
            # the environment (and hence the risk map) stays fixed.
            sim_seed = 10_000 + rep
            result = simulate_outbreak(
                region, risk_map, [seed_farm],
                beta0=beta0, gamma=gamma,
                length_scale_km=length_scale_km,
                t_max=t_max, seed=sim_seed,
                farm_population=farm_population,
            )
            ever_infected = (result.I[-1] + result.R[-1]).sum()
            still_active += int(result.I[-1].sum() > 0)
            total_pop = len(region.farm_names) * farm_population
            attack_rates.append(100.0 * ever_infected / total_pop)
        a = np.array(attack_rates)
        q1, med, q3 = np.percentile(a, [25, 50, 75])
        n_below = int((a <= establishment_threshold_pct).sum())
        summaries.append(
            f"beta0={beta0:.2f}: all runs median {med:.2f}% "
            f"(IQR {q1:.2f}-{q3:.2f}, range {a.min():.3f}-{a.max():.2f}); "
            f"at or below threshold: {n_below}/{n_replicates}; "
            f"still active at t_max: {still_active}/{n_replicates}")
        established = a > establishment_threshold_pct
        k = int(established.sum()); p_hat = k / n_replicates; z = 1.96
        den = 1 + z * z / n_replicates
        ctr = (p_hat + z * z / (2 * n_replicates)) / den
        hw = z * np.sqrt(p_hat * (1 - p_hat) / n_replicates
                         + z * z / (4 * n_replicates ** 2)) / den
        summaries.append(f"beta0={beta0:.2f}: P(major) = {100*p_hat:.1f}% "
                         f"(Wilson 95% CI {100*(ctr-hw):.1f}-{100*(ctr+hw):.1f}); "
                         f"runs between 1% and threshold: "
                         f"{int(((a > 1) & (a <= establishment_threshold_pct)).sum())}")
        if established.any():
            e = a[established]
            print(f"{beta0:>6.2f} {established.mean():>9.2f} "
                  f"{np.median(e):>13.2f} {e.min():>7.2f}-{e.max():<7.2f} "
                  f"{int(established.sum()):>7}/{n_replicates}")
        else:
            print(f"{beta0:>6.2f} {0.0:>9.2f} {float('nan'):>13.2f} "
                  f"{'-':>15} {0:>7}/{n_replicates}")
    print()
    print("\n".join(summaries))
    print(f"\nN = {n_replicates} replicates per value, independent seeds; "
          f"environment seed = {region_seed} (fixed); "
          f"establishment threshold = {establishment_threshold_pct}% attack rate.")


def main():
    p = argparse.ArgumentParser(description="Replicate ensemble statistics")
    p.add_argument("--betas", type=float, nargs="+", default=[0.35, 0.55])
    p.add_argument("--n-replicates", type=int, default=100)
    p.add_argument("--region-seed", type=int, default=42)
    p.add_argument("--gamma", type=float, default=0.15)
    p.add_argument("--length-scale-km", type=float, default=4.0)
    p.add_argument("--t-max", type=float, default=1000.0)
    p.add_argument("--farm-population", type=int, default=5000)
    p.add_argument("--establishment-threshold", type=float, default=10.0,
                   help="attack rate (%%) above which a run counts as an "
                        "established outbreak")
    args = p.parse_args()
    run_ensemble(args.betas, args.n_replicates, args.region_seed, args.gamma,
                 args.length_scale_km, args.t_max, args.farm_population,
                 args.establishment_threshold)


if __name__ == "__main__":
    main()
