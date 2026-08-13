"""
environment.py — Synthetic spatial environment for a coastal/lake
aquaculture region.

Since no real GIS shapefiles/satellite rasters are attached to this project,
we generate spatially-correlated synthetic raster layers (temperature,
dissolved oxygen, pH, ammonia) using smoothed noise fields, plus a set of
farm point locations scattered across the region. This keeps the full
pipeline runnable and testable without any external data, while the raster
generation is swappable for real remote-sensing rasters later (see README).

Optimal/reference ranges below are taken directly from the experimental
water-quality conditions used in the underlying MSc research (Crucian carp /
Aeromonas hydrophila challenge trials): water temperature 28-30 degC, pH
7.2-7.9, ammonia nitrogen < 0.05 mg/L, dissolved oxygen ~6.5 mg/L average.
"""

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter

# Reference/optimal ranges from the wet-lab experimental water-quality setup
OPTIMAL = {
    "temperature": (28.0, 30.0),   # degC
    "dissolved_oxygen": 6.5,       # mg/L, higher is better (no upper bound)
    "ph": (7.2, 7.9),
    "ammonia": 0.05,               # mg/L, lower is better (toxicity threshold)
}


@dataclass
class Region:
    grid_size: int
    extent_km: float          # physical size of the square region, in km
    temperature: np.ndarray
    dissolved_oxygen: np.ndarray
    ph: np.ndarray
    ammonia: np.ndarray
    farm_xy: np.ndarray        # (n_farms, 2) grid coordinates
    farm_names: list

    def cell_km(self):
        return self.extent_km / self.grid_size

    def farm_km_coords(self):
        return self.farm_xy * self.cell_km()


def _smooth_field(grid_size, rng, low, high, smoothness=8.0):
    """Gaussian-blurred white noise, rescaled to [low, high]. Produces a
    spatially auto-correlated field, which is a much more realistic stand-in
    for temperature/water-quality rasters than independent per-cell noise."""
    noise = rng.normal(size=(grid_size, grid_size))
    field = gaussian_filter(noise, sigma=smoothness)
    field = (field - field.min()) / (field.max() - field.min() + 1e-8)
    return low + field * (high - low)


def generate_region(
    grid_size: int = 60,
    extent_km: float = 30.0,
    n_farms: int = 18,
    seed: int = 42,
) -> Region:
    rng = np.random.default_rng(seed)

    temperature = _smooth_field(grid_size, rng, 24.0, 33.0, smoothness=10.0)
    dissolved_oxygen = _smooth_field(grid_size, rng, 3.5, 8.0, smoothness=9.0)
    ph = _smooth_field(grid_size, rng, 6.4, 8.6, smoothness=12.0)
    ammonia = _smooth_field(grid_size, rng, 0.0, 0.25, smoothness=7.0)

    # Scatter farms with a mild clustering tendency (farms tend to cluster
    # near favorable historical sites) rather than pure uniform placement.
    n_clusters = max(2, n_farms // 6)
    cluster_centers = rng.uniform(grid_size * 0.15, grid_size * 0.85, size=(n_clusters, 2))
    farms = []
    for i in range(n_farms):
        c = cluster_centers[rng.integers(0, n_clusters)]
        xy = c + rng.normal(scale=grid_size * 0.06, size=2)
        xy = np.clip(xy, 0, grid_size - 1)
        farms.append(xy)
    farm_xy = np.array(farms)
    farm_names = [f"Farm_{i+1:02d}" for i in range(n_farms)]

    return Region(
        grid_size=grid_size,
        extent_km=extent_km,
        temperature=temperature,
        dissolved_oxygen=dissolved_oxygen,
        ph=ph,
        ammonia=ammonia,
        farm_xy=farm_xy,
        farm_names=farm_names,
    )


def sample_at(raster: np.ndarray, xy: np.ndarray) -> np.ndarray:
    """Nearest-cell sampling of a raster at floating-point grid coordinates."""
    ix = np.clip(np.round(xy[:, 0]).astype(int), 0, raster.shape[1] - 1)
    iy = np.clip(np.round(xy[:, 1]).astype(int), 0, raster.shape[0] - 1)
    return raster[iy, ix]
