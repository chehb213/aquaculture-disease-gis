# Aquaculture Disease-Risk Mapping (GIS + Network Epidemiology)

A small, self-contained project applying spatial informatics (GIS-style
multi-criteria risk mapping) and network epidemiology to bacterial disease
risk in aquaculture — a step from wet-lab, single-farm disease-resistance
research toward region-scale spatial risk assessment.

## Author

**Mohamed Semri** — Beni Mellal, Morocco
Email: socrates.master.2222@gmail.com
GitHub: [@chehb213](https://github.com/chehb213)

Independent modelling project.

## One-page summary

[`portfolio.pdf`](portfolio.pdf) — composite risk map, farm network, and
stochastic SIR trajectories on a single A4 page.

Holding the network, recovery rate (`gamma = 0.15`) and seeded farm
(Farm_15, risk score 0.450) fixed, and changing only the base transmission
coefficient:

| `beta0` | P(major outbreak) [95% CI] | Median final attack rate (major outbreaks) | Range (major outbreaks) |
|---------|----------------------------|--------------------------------------------|-------------------------|
| 0.35    | 50.1% [47.0–53.2]          | 65.2%                                      | 64.1–66.1%              |
| 0.55    | 69.7% [66.8–72.5]          | 80.7%                                      | 80.2–81.2%              |

1,000 runs per value (`replicate_analysis.py --n-replicates 1000`),
independent random seeds, `t_max = 1000` days, so that no run was still
active at the end. Attack rate is the fraction of all fish (not farms) ever
infected. A major outbreak is an attack rate above 10%; no run ended between
1% and 10%, so the threshold separates two clearly distinct outcomes. The
difference in outbreak probability is 19.6 percentage points (95% CI
15.4–23.8). Intervals are Wilson (single proportions) and normal
approximation (difference). Chance decides whether an outbreak takes hold;
the final size is almost fixed by `beta0`. The environment and farm
locations are synthetic and the parameters are illustrative, not calibrated
against outbreak data.

Default weights in the composite risk overlay: temperature 0.35,
dissolved oxygen 0.25, pH 0.15, ammonia 0.15, farm density 0.10.

## Motivation

The underlying research background here is aquatic animal disease research
on motile *Aeromonas* infection in freshwater carp species, which
established reference water-quality conditions for fish rearing
(temperature 28–30 °C, pH 7.2–7.9, dissolved oxygen ~6.5 mg/L, ammonia
nitrogen < 0.05 mg/L) and measured disease outcomes — mortality, immune
response, antioxidant status — under a controlled, single-tank bacterial
challenge.

That work asks: *given these water conditions, how does one fish population
respond to infection?* This project asks the geographically complementary
question: *given a whole region of farms with varying water conditions and
proximity to each other, where is disease risk concentrated, and how would
an outbreak actually spread across the region once it starts?* The same
biological knowledge (what stresses a fish, what favors the pathogen) is
reused here as the input to a spatial/network model instead of a single
tank experiment.

## Two methods implemented

Following a "static analysis, then dynamic simulation" structure, common
in applied spatial-epidemiology work:

1. **Static risk mapping — multi-criteria weighted overlay** (`risk_map.py`)
   Each environmental raster layer (temperature, dissolved oxygen, pH,
   ammonia, local farm density) is converted into a per-cell risk score
   using a biologically-motivated transfer function — not simply "distance
   from optimal" for every variable. For example, temperature risk
   *increases with temperature* rather than only deviating from a target
   band, because *A. hydrophila* is a warm-water pathogen and warmer water
   directly favors bacterial proliferation, independent of fish husbandry
   preferences. The five layers are then combined into one composite risk
   raster via a weighted sum (an MCDA/AHP-style overlay), with configurable
   weights.

2. **Dynamic spread simulation — exact event-driven (Gillespie) SIR over a
   farm network** (`network_model.py`)
   Farms are nodes with Susceptible/Infected/Recovered counts. Transmission
   between farms follows a gravity-model form: the rate from farm *i* to
   farm *j* decays with the distance between them and scales with both
   farms' local environmental risk scores. The waiting time to the *next*
   event (anywhere in the network) is drawn exactly from an exponential
   distribution with rate equal to the sum of all current event rates —
   the same exact, no-discretization-error Gillespie algorithm used in
   stochastic chemical/epidemic kinetics, here applied to farm-to-farm
   epidemic spread instead of a chemical reaction network.

## Why not just report a risk score and stop there

A static risk map alone doesn't tell you whether an infection at a
high-risk farm will die out or spread regionally. That depends on network
structure (which farms are close enough to transmit), on the balance of
transmission and recovery, and on chance. In the ensembles above, raising
`beta0` from 0.35 to 0.55 increases both the probability of a major
outbreak and its final size.

## Replicate ensembles

Because the simulation is stochastic, a single realisation can mislead.
`replicate_analysis.py` runs the outbreak N times (default 100; 1,000 used for the table above) for each
parameter value and reports the probability of a major outbreak, the median
and range conditional on it, and the statistics for all runs.

## Synthetic data, by design

No real GIS shapefiles or remote-sensing rasters are attached to this
project. `environment.py` procedurally generates spatially-correlated
raster layers (smoothed noise fields) and scatters synthetic farm locations
with mild geographic clustering, so the full pipeline is runnable and
testable with zero external data. To use real data instead, replace the
arrays returned by `generate_region()` with real rasters (e.g. loaded via
`rasterio`/`xarray` from satellite-derived sea-surface-temperature or water
quality products) and real farm coordinates (e.g. loaded via `geopandas`
from a farm registry shapefile) — nothing else in `risk_map.py` or
`network_model.py` needs to change, since both operate on plain NumPy
arrays.

## Project structure

```
aquaculture-disease-gis/
├── src/
│   ├── environment.py      # Synthetic raster layers + farm locations
│   ├── risk_map.py         # Per-layer risk scoring + weighted overlay
│   ├── network_model.py    # Gravity-model Gillespie SIR over farm network
│   └── visualize.py        # Risk map, epidemic curves, farm network plots
├── main.py                 # Runs the full pipeline end-to-end
├── replicate_analysis.py   # N-replicate ensembles: outbreak probability and attack rate
├── portfolio.pdf           # One-page visual summary
├── requirements.txt
└── README.md
```

## Usage

```
pip install -r requirements.txt
python main.py
```

This will:

1. Generate a synthetic 30 km × 30 km region with 18 farms.
2. Compute and save the composite disease-risk map (`outputs/risk_map.png`).
3. Seed a stochastic outbreak at the single highest-risk farm and simulate
   its spread across the farm network (`outputs/outbreak_curves.png`,
   `outputs/farm_network.png`).
4. Print the region-wide attack rate (fraction of all fish across all farms
   ever infected).

For the ensemble statistics reported above:

```
python replicate_analysis.py
```

Key arguments of `main.py` (defaults shown):

| Argument            | Meaning                                        | Default |
|---------------------|------------------------------------------------|---------|
| `--grid-size`       | Raster resolution (cells per side)             | `60`    |
| `--extent-km`       | Physical size of the region, km per side       | `30.0`  |
| `--n-farms`         | Number of farms scattered in the region        | `18`    |
| `--beta0`           | Base transmission coefficient (gravity model)  | `0.40`  |
| `--gamma`           | Recovery rate (1/gamma = mean days infectious) | `0.15`  |
| `--length-scale-km` | Distance decay scale for inter-farm transmission | `4.0` |
| `--t-max`           | Maximum simulated time, days                   | `60.0`  |
| `--farm-population` | Fish stocked per farm                          | `5000`  |

`replicate_analysis.py` has its own options and defaults: `--betas 0.35 0.55`,
`--n-replicates 100`, `--t-max 1000`, `--establishment-threshold 10` (attack
rate, %, above which a run counts as a major outbreak), `--region-seed 42`
(fixed, so the risk map is identical across runs), plus `--gamma`,
`--length-scale-km` and `--farm-population`. It always uses the default
region (60-cell grid, 30 km, 18 farms).

Note: `main.py` stops at 60 days by default, so an outbreak may still be
growing when it ends. Use `--t-max 1000` to see its final size.

Try, for example:

```
python main.py --beta0 0.35   # one illustrative run
python main.py --beta0 0.55   # one illustrative run
python main.py --n-farms 30 --extent-km 50   # larger, sparser region
```

## Possible extensions (next steps)

- **Real remote-sensing input** — replace synthetic temperature/water-quality
  rasters with actual satellite-derived sea-surface-temperature or
  chlorophyll products (e.g. via `rasterio`), and real farm registries
  (via `geopandas`).
- **Seasonal forcing** — vary the temperature raster over simulated time to
  capture how warm-season windows raise regional outbreak risk, rather than
  treating the environment as static during an outbreak.
- **Intervention modeling** — add a "biosecurity" action (e.g. culling or
  quarantining a farm once its infection count crosses a threshold) and
  measure how much it reduces the region-wide attack rate.
- **Calibrate against real case/outbreak data**, once available, to fit
  `beta0`, `gamma`, and `length_scale_km` instead of using illustrative
  defaults.
