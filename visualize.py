"""
visualize.py — Plotting helpers for the risk raster (with farm overlay) and
the network outbreak simulation (epidemic curves + farm network graph
colored by peak infection).
"""

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

from environment import Region
from risk_map import RiskMap
from network_model import OutbreakResult


def plot_risk_map(region: Region, risk_map: RiskMap, out_path: str):
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    layer_order = ["temperature", "dissolved_oxygen", "ph", "ammonia", "farm_density"]

    for ax, name in zip(axes.flat[:5], layer_order):
        im = ax.imshow(risk_map.layers[name], origin="lower", cmap="YlOrRd", vmin=0, vmax=1)
        ax.scatter(region.farm_xy[:, 0], region.farm_xy[:, 1], c="cyan", s=15, edgecolors="black", linewidths=0.5)
        ax.set_title(f"{name} risk (w={risk_map.weights[name]:.2f})")
        ax.axis("off")

    ax = axes.flat[5]
    im = ax.imshow(risk_map.composite, origin="lower", cmap="YlOrRd", vmin=0, vmax=1)
    ax.scatter(region.farm_xy[:, 0], region.farm_xy[:, 1], c="cyan", s=20, edgecolors="black", linewidths=0.6)
    for i, name in enumerate(region.farm_names):
        ax.annotate(name.replace("Farm_", ""), region.farm_xy[i], fontsize=6, color="black")
    ax.set_title("Composite risk (weighted overlay)")
    ax.axis("off")

    fig.colorbar(im, ax=axes.flat[5], fraction=0.046, pad=0.04, label="risk score")
    fig.suptitle("Aquaculture disease-risk mapping (synthetic region)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"Saved risk map to {out_path}")


def plot_outbreak_curves(result: OutbreakResult, out_path: str):
    total_S = result.S.sum(axis=1)
    total_I = result.I.sum(axis=1)
    total_R = result.R.sum(axis=1)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    axes[0].plot(result.times, total_S, label="Susceptible", color="tab:blue")
    axes[0].plot(result.times, total_I, label="Infected", color="tab:red")
    axes[0].plot(result.times, total_R, label="Recovered", color="tab:green")
    axes[0].set_xlabel("Time (days)")
    axes[0].set_ylabel("Fish (aggregated across all farms)")
    axes[0].set_title("Region-wide outbreak trajectory")
    axes[0].legend()

    peak_infected_frac = result.I.max(axis=0) / (result.S[0] + result.I[0] + 1e-8)
    order = np.argsort(-peak_infected_frac)
    axes[1].barh(
        [result.farm_names[i] for i in order],
        peak_infected_frac[order],
        color="tab:red",
    )
    axes[1].set_xlabel("Peak infected fraction")
    axes[1].set_title("Per-farm outbreak severity")
    axes[1].invert_yaxis()

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"Saved outbreak curves to {out_path}")


def plot_farm_network(region: Region, result: OutbreakResult, out_path: str, distance_threshold_km: float = 6.0):
    """Draw the farm network (edges = plausible transmission links within a
    distance threshold), sized/colored by each farm's peak infection."""
    n = len(region.farm_names)
    G = nx.Graph()
    for i, name in enumerate(region.farm_names):
        G.add_node(name, pos=region.farm_km_coords()[i])

    for i in range(n):
        for j in range(i + 1, n):
            if result.distance_km[i, j] <= distance_threshold_km:
                G.add_edge(region.farm_names[i], region.farm_names[j], weight=1 / (result.distance_km[i, j] + 0.1))

    pos = nx.get_node_attributes(G, "pos")
    peak_infected_frac = result.I.max(axis=0) / (result.S[0] + result.I[0] + 1e-8)
    node_colors = peak_infected_frac
    node_sizes = 200 + 1500 * peak_infected_frac

    fig, ax = plt.subplots(figsize=(8, 8))
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.3)
    nodes = nx.draw_networkx_nodes(
        G, pos, ax=ax, node_color=node_colors, node_size=node_sizes,
        cmap="YlOrRd", vmin=0, vmax=max(node_colors.max(), 1e-6),
    )
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    fig.colorbar(nodes, ax=ax, label="peak infected fraction")
    ax.set_title("Farm network — node size/color = outbreak severity")
    ax.set_xlabel("km")
    ax.set_ylabel("km")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"Saved farm network plot to {out_path}")
