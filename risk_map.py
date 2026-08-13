"""
risk_map.py — Method 1: static spatial risk mapping via multi-criteria
weighted overlay (a standard GIS technique, closely related to AHP-based
suitability analysis).

Each environmental layer is converted to a per-cell "risk score" in [0, 1]
using a biologically-motivated transfer function (not just distance-from-
optimal for every variable — see comments), then combined into a single
composite risk raster via a weighted sum. Weights are configurable and
default to a simple AHP-style pairwise-derived set.
"""

from dataclasses import dataclass

import numpy as np

from environment import Region, OPTIMAL


def temperature_risk(temp: np.ndarray) -> np.ndarray:
    """A. hydrophila is a warm-water pathogen: risk increases with
    temperature rather than simply deviating from the "optimal" farming
    range, since warmer water directly favors bacterial proliferation.
    Modeled as a logistic ramp centered at 29 degC (upper end of the
    optimal husbandry range noted in the reference trial conditions)."""
    return 1.0 / (1.0 + np.exp(-(temp - 29.0) / 1.5))


def oxygen_risk(do: np.ndarray) -> np.ndarray:
    """Low dissolved oxygen stresses fish and suppresses immune function,
    increasing disease susceptibility. Risk rises as DO falls below the
    ~6.5 mg/L reference average."""
    target = OPTIMAL["dissolved_oxygen"]
    deficit = np.clip(target - do, 0, None)
    return 1.0 - np.exp(-deficit / 2.0)


def ph_risk(ph: np.ndarray) -> np.ndarray:
    """Risk increases with deviation (in either direction) from the
    reference optimal pH band."""
    low, high = OPTIMAL["ph"]
    mid = (low + high) / 2
    half_width = (high - low) / 2
    deviation = np.clip(np.abs(ph - mid) - half_width, 0, None)
    return 1.0 - np.exp(-deviation / 0.6)


def ammonia_risk(ammonia: np.ndarray) -> np.ndarray:
    """Ammonia is toxic above the reference threshold; risk rises sharply
    once it's exceeded."""
    threshold = OPTIMAL["ammonia"]
    excess = np.clip(ammonia - threshold, 0, None)
    return 1.0 - np.exp(-excess / 0.08)


def farm_density_risk(region: Region, bandwidth_km: float = 3.0) -> np.ndarray:
    """Higher local farm density increases transmission opportunity
    (more potential contact/water-sharing between operations). Estimated
    as a kernel density surface over farm locations."""
    gs = region.grid_size
    yy, xx = np.mgrid[0:gs, 0:gs]
    cell_km = region.cell_km()
    density = np.zeros((gs, gs))
    bw_cells = bandwidth_km / cell_km
    for (fx, fy) in region.farm_xy:
        d2 = (xx - fx) ** 2 + (yy - fy) ** 2
        density += np.exp(-d2 / (2 * bw_cells ** 2))
    if density.max() > 0:
        density = density / density.max()
    return density


DEFAULT_WEIGHTS = {
    "temperature": 0.35,
    "dissolved_oxygen": 0.25,
    "ph": 0.15,
    "ammonia": 0.15,
    "farm_density": 0.10,
}


@dataclass
class RiskMap:
    layers: dict           # name -> risk raster in [0,1]
    composite: np.ndarray   # weighted-sum composite risk raster in [0,1]
    weights: dict


def compute_risk_map(region: Region, weights: dict = None) -> RiskMap:
    weights = weights or DEFAULT_WEIGHTS
    assert abs(sum(weights.values()) - 1.0) < 1e-6, "weights must sum to 1"

    layers = {
        "temperature": temperature_risk(region.temperature),
        "dissolved_oxygen": oxygen_risk(region.dissolved_oxygen),
        "ph": ph_risk(region.ph),
        "ammonia": ammonia_risk(region.ammonia),
        "farm_density": farm_density_risk(region),
    }

    composite = np.zeros_like(region.temperature)
    for name, w in weights.items():
        composite += w * layers[name]

    return RiskMap(layers=layers, composite=composite, weights=weights)
