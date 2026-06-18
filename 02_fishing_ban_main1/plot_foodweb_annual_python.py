#!/usr/bin/env python3
"""
Draw annual food-web snapshots from pre-ban to 10 years after the ban.

This script reuses the dynamic trophic-level and carbon-flux calculations
from plot_foodweb_0_5_10_python.py, but arranges all annual snapshots in a
multi-panel overview figure.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np

import plot_foodweb_0_5_10_python as fw
import matplotlib.pyplot as plt

OUTPUT_DIR = fw.SCRIPT_DIR / "output_foodweb_annual"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot annual food-web snapshots from pre-ban to N years after the ban."
    )
    parser.add_argument("--sim", type=int, default=2, help="1-based simulation index.")
    parser.add_argument("--start-year", type=int, default=0)
    parser.add_argument("--end-year", type=int, default=10)
    parser.add_argument("--ban-start-day", type=float, default=365.0)
    parser.add_argument("--days-per-year", type=float, default=365.0)
    parser.add_argument("--edge-min-frac", type=float, default=0.025)
    parser.add_argument("--edge-top-per-predator", type=int, default=1)
    parser.add_argument("--columns", type=int, default=4)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()
    args.years = list(range(args.start_year, args.end_year + 1))
    return args


def draw_annual_foodweb(snapshots: list[dict], args: argparse.Namespace) -> Path:
    keep = fw.dominant_edge_mask(snapshots, args.edge_min_frac, args.edge_top_per_predator)
    kept_values = np.concatenate([s["flux"][keep] for s in snapshots])
    kept_values = kept_values[kept_values > 0]
    flux_min = float(np.min(kept_values)) if kept_values.size else 1e-9
    flux_max = float(np.max(kept_values)) if kept_values.size else 1.0
    node_sizes = fw.scale_node_sizes(snapshots)

    columns = max(1, int(args.columns))
    rows = math.ceil(len(snapshots) / columns)
    fig_width = 4.9 * columns
    fig_height = 3.9 * rows + 1.7
    fig, axes_grid = plt.subplots(rows, columns, figsize=(fig_width, fig_height))
    axes = np.asarray(axes_grid).reshape(-1)

    for snap_idx, ax in enumerate(axes):
        if snap_idx >= len(snapshots):
            ax.axis("off")
            continue

        snap = snapshots[snap_idx]
        sizes = node_sizes[snap_idx]
        flux = snap["flux"]
        prev_flux = snapshots[snap_idx - 1]["flux"] if snap_idx > 0 else None
        y_actual = np.asarray(snap["trophic_level"], dtype=float)
        y_pos = y_actual + fw.Y_JITTER
        y_pos[18:21] = 1.0

        edge_indices = np.argwhere(keep & (flux > 0))
        edge_indices = sorted(edge_indices, key=lambda ij: flux[ij[0], ij[1]])
        for src, tgt in edge_indices:
            width = fw.flux_width(float(flux[src, tgt]), flux_min, flux_max)
            alpha = 0.10 + min(width / 4.5, 1.0) * 0.32
            edge_color, _ = fw.edge_change_style(
                float(flux[src, tgt]),
                None if prev_flux is None else float(prev_flux[src, tgt]),
            )
            fw.add_edge(ax, int(src), int(tgt), width, alpha, y_pos, edge_color)

        ax.scatter(
            fw.X_POS, y_pos, s=sizes, c=fw.NODE_COLORS,
            edgecolors="#202A33", linewidths=0.75, zorder=4, alpha=0.98
        )
        for i, code in enumerate(fw.NODE_CODES):
            ax.text(
                fw.X_POS[i], y_pos[i], code, ha="center", va="center",
                fontsize=8.8, color="#111111", zorder=5, fontweight="bold"
            )

        ax.set_title(fw.format_panel_title(snap["year"]), fontsize=12.5, pad=6)
        ax.set_xlim(0.25, 14.35)
        ymax = max(3.85, float(np.nanmax(y_pos)) + 0.25)
        ax.set_ylim(0.75, ymax)
        ax.grid(axis="y", color="#d8dee4", linewidth=0.7, alpha=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
        ax.tick_params(axis="y", labelleft=True, labelsize=10.5, width=1.2, length=4)
        ax.set_yticks([1, 2, 3, 4])
        ax.set_ylabel("Trophic level", fontsize=11.5)
        for spine in ["top", "right", "bottom"]:
            ax.spines[spine].set_visible(False)
        ax.spines["left"].set_visible(True)
        ax.spines["left"].set_linewidth(1.2)

    legend_ax = fig.add_axes([0.035, 0.025, 0.78, 0.13])
    legend_ax.axis("off")
    legend_ax.set_xlim(0, 1)
    legend_ax.set_ylim(0, 1)
    columns_legend = 3
    rows_legend = math.ceil(len(fw.NODE_CODES) / columns_legend)
    column_x = [0.012, 0.355, 0.700]
    for idx, (code, name, abbr, color) in enumerate(
        zip(fw.NODE_CODES, fw.NODE_NAMES, fw.NODE_ABBREVIATIONS, fw.NODE_COLORS)
    ):
        col = idx // rows_legend
        row = idx % rows_legend
        x = column_x[col]
        y = 0.90 - row * 0.13
        legend_ax.scatter([x], [y], s=45, c=[color], edgecolors="#202A33", linewidths=0.55)
        legend_ax.text(x + 0.012, y, f"{code}: {name} ({abbr})", fontsize=10.5, va="center")

    edge_legend_ax = fig.add_axes([0.83, 0.055, 0.14, 0.085])
    edge_legend_ax.axis("off")
    edge_legend_ax.set_xlim(0, 1)
    edge_legend_ax.set_ylim(0, 1)
    edge_legend_ax.text(0.02, 0.98, "Edge color", fontsize=10.5, va="top")
    edge_legend_items = [
        (fw.EDGE_COLOR_INCREASE, "increased"),
        (fw.EDGE_COLOR_DECREASE, "decreased"),
        (fw.EDGE_COLOR_BASELINE, "baseline/stable"),
    ]
    for idx, (color, label) in enumerate(edge_legend_items):
        y = 0.68 - idx * 0.29
        edge_legend_ax.plot([0.02, 0.30], [y, y], color=color, linewidth=3.0, solid_capstyle="round")
        edge_legend_ax.text(0.36, y, label, fontsize=10.5, va="center")

    fig.subplots_adjust(left=0.055, right=0.985, top=0.95, bottom=0.19, wspace=0.24, hspace=0.35)
    args.output_dir.mkdir(exist_ok=True)
    png_path = args.output_dir / f"Foodweb_annual_{args.start_year}_to_{args.end_year}_years_python.png"
    fig.savefig(png_path, dpi=320, bbox_inches="tight")
    plt.close(fig)
    return png_path


def main() -> None:
    args = parse_args()
    snapshots = fw.snapshot_data(args)
    png_path = draw_annual_foodweb(snapshots, args)
    fw.export_tables(snapshots, args)

    print(f"Saved annual figure: {png_path}")
    print(f"Saved annual tables to: {args.output_dir}")
    for snap in snapshots:
        print(
            f"{fw.format_year(snap['year'])}: target day {snap['target_day']:.0f}, "
            f"actual day {snap['actual_day']:.0f}, total biomass {np.sum(snap['biomass']):.4f}, "
            f"total flux {np.sum(snap['flux']):.4f}"
        )


if __name__ == "__main__":
    main()
