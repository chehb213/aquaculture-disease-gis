"""
main.py — Run the full pipeline: generate a synthetic region -> compute the
static disease-risk map -> simulate a network outbreak seeded at the
highest-risk farm -> save all plots to outputs/.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

import numpy as np

from environment import generate_region, sample_at
from risk_map import compute_risk_map
from network_model import simulate_outbreak
from visualize import plot_risk_map, plot_outbreak_curves, plot_farm_network


def main(args):
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    region = generate_region(
        grid_size=args.grid_size, extent_km=args.extent_km,
        n_farms=args.n_farms, seed=args.seed,
    )
    risk_map = compute_risk_map(region)
    plot_risk_map(region, risk_map, out_dir / "risk_map.png")

    farm_risk = sample_at(risk_map.composite, region.farm_xy)
    seed_farm = int(np.argmax(farm_risk))
    print(f"Seeding outbreak at highest-risk farm: {region.farm_names[seed_farm]} "
          f"(risk score={farm_risk[seed_farm]:.3f})")

    result = simulate_outbreak(
        region, risk_map,
        initial_infected_farms=[seed_farm],
        beta0=args.beta0, gamma=args.gamma,
        length_scale_km=args.length_scale_km,
        t_max=args.t_max, seed=args.seed,
        farm_population=args.farm_population,
    )
    plot_outbreak_curves(result, out_dir / "outbreak_curves.png")
    plot_farm_network(region, result, out_dir / "farm_network.png")

    n_events = len(result.times)
    final_infected_or_recovered = (result.I[-1] + result.R[-1]).sum()
    total_pop = args.n_farms * args.farm_population
    print(f"Simulation finished: {n_events} events over {result.times[-1]:.1f} days.")
    print(f"Region-wide attack rate: {final_infected_or_recovered / total_pop:.2%}")


def parse_args():
    p = argparse.ArgumentParser(description="Aquaculture disease-risk GIS pipeline")
    p.add_argument("--grid-size", type=int, default=60)
    p.add_argument("--extent-km", type=float, default=30.0)
    p.add_argument("--n-farms", type=int, default=18)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--beta0", type=float, default=0.40)
    p.add_argument("--gamma", type=float, default=0.15)
    p.add_argument("--length-scale-km", type=float, default=4.0)
    p.add_argument("--t-max", type=float, default=60.0)
    p.add_argument("--farm-population", type=int, default=5000)
    p.add_argument("--out-dir", type=str, default="outputs")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args)
