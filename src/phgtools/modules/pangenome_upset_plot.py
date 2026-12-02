#!/usr/bin/env python3
"""
UpSet plot generator for PHG pangenome hapIDranges.tsv files.

Provides a `main(argv)` entry so it can be called from the `phgtools` CLI.
"""
import sys
import os
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
import pandas as pd

READ_CHUNK_SIZE = 100_000


def parse_arguments(argv=None):
    parser = argparse.ArgumentParser(
        description="Generate an UpSet plot from a Pangenome Haplotype Hash table."
    )
    parser.add_argument(
        "input_file",
        help="Path to the input TSV file (e.g., hapIDranges.tsv)"
    )
    parser.add_argument(
        "--mode",
        choices=["blocks", "bp"],
        default="blocks",
        help="Metric to calculate intersections: 'blocks' (count) or 'bp' (base pairs)."
    )
    parser.add_argument(
        "--top",
        type=int,
        default=30,
        help="Number of top intersections to display (default: 30)."
    )
    parser.add_argument(
        "--skip-single-dots",
        action="store_true",
        help="Hide single-sample intersections from the plot."
    )
    parser.add_argument(
        "--out",
        default="pangenome_upset.png",
        help="Output plot filename; the extension selects PNG, PDF, or SVG format."
    )
    parser.add_argument(
        "--verb",
        action="store_true",
        help="Print progress messages to the terminal in real time."
    )
    return parser.parse_args(argv)


def process_data(file_path, mode, verbose=False):
    if verbose:
        print(f"Reading input file: {file_path}")

    with open(file_path, "r") as input_file:
        header = input_file.readline()

    if not header:
        sys.exit("Error: File is empty.")

    if "HOR_3365HOR_3474" in header:
        if verbose:
            print("Patching header typo: HOR_3365HOR_3474")
        header = header.replace("HOR_3365HOR_3474", "HOR_3365 HOR_3474")

    columns = header.split()
    metadata_cols = ["#CHROM", "START", "END"]
    genome_cols = [column for column in columns if column not in metadata_cols]

    if not genome_cols:
        sys.exit("Error: No genome columns found in the input header.")

    if verbose:
        print(f"Found {len(genome_cols)} genomes")

    # Membership sets are represented as integer bitmasks while parsing.
    # This avoids allocating and sorting a tuple of sample names for every
    # row/hash pair.
    genome_bits = [1 << index for index in range(len(genome_cols))]
    intersection_counts = {}
    read_columns = (["START", "END"] if mode == "bp" else []) + genome_cols
    dtypes = {genome: str for genome in genome_cols}
    if mode == "bp":
        dtypes.update({"START": np.int64, "END": np.int64})

    range_count = 0
    chunks = pd.read_csv(
        file_path,
        sep=r"\s+",
        skiprows=1,
        names=columns,
        usecols=read_columns,
        dtype=dtypes,
        keep_default_na=False,
        na_filter=False,
        chunksize=READ_CHUNK_SIZE,
        index_col=False
    )

    for chunk in chunks:
        range_count += len(chunk)
        genome_values = chunk[genome_cols].to_numpy(copy=False)
        if mode == "bp":
            weights = (
                chunk["END"].to_numpy(copy=False)
                - chunk["START"].to_numpy(copy=False)
            )
        else:
            weights = None

        for row_index, values in enumerate(genome_values):
            hashes_to_masks = {}
            for genome_index, hash_value in enumerate(values):
                if hash_value and hash_value != ".":
                    hashes_to_masks[hash_value] = (
                        hashes_to_masks.get(hash_value, 0) | genome_bits[genome_index]
                    )

            weight = weights[row_index] if weights is not None else 1
            for member_mask in hashes_to_masks.values():
                intersection_counts[member_mask] = (
                    intersection_counts.get(member_mask, 0) + weight
                )

    if verbose:
        print(f"Found {range_count} ranges")

    mask_to_members = {
        member_mask: tuple(
            sorted(
                genome_cols[index]
                for index in range(len(genome_cols))
                if member_mask & genome_bits[index]
            )
        )
        for member_mask in intersection_counts
    }
    ordered_intersections = sorted(
        intersection_counts.items(),
        key=lambda item: (-item[1], mask_to_members[item[0]])
    )
    intersection_groups = pd.DataFrame(
        (
            (mask_to_members[member_mask], count)
            for member_mask, count in ordered_intersections
        ),
        columns=["members", "count"]
    )

    set_sizes = {genome: 0 for genome in genome_cols}
    for member_mask, count in intersection_counts.items():
        remaining_bits = member_mask
        while remaining_bits:
            bit = remaining_bits & -remaining_bits
            genome_index = bit.bit_length() - 1
            set_sizes[genome_cols[genome_index]] += count
            remaining_bits ^= bit

    if verbose:
        print(f"Parsed {len(intersection_groups)} intersection groups")
    return intersection_groups, set_sizes, genome_cols


def plot_upset(
    intersection_groups,
    set_sizes,
    genome_cols,
    top_n,
    output_img,
    mode,
    verbose=False,
    skip_single_dots=False
):
    if skip_single_dots:
        intersection_groups = intersection_groups[
            intersection_groups["members"].map(len) > 1
        ]
    top_intersections = intersection_groups.head(top_n)
    if verbose:
        print(f"Generating plot for top {len(top_intersections)} intersections")

    sorted_genomes = sorted(genome_cols, key=lambda genome: set_sizes[genome])
    n_sets = len(sorted_genomes)
    counts = top_intersections["count"].to_numpy()
    n_intersections = len(counts)

    row_height = 0.34
    matrix_height = max(2.0, n_sets * row_height)
    figure_height = 3.1 + n_sets * row_height
    fig, axs = plt.subplots(
        2,
        2,
        figsize=(16, figure_height),
        gridspec_kw={
            "width_ratios": [1, 4],
            "height_ratios": [2.8, matrix_height],
            "wspace": 0.12,
            "hspace": 0.05
        }
    )
    axs[0, 0].axis("off")
    ax_hist, ax_set, ax_matrix = axs[0, 1], axs[1, 0], axs[1, 1]

    metric_label = "Base Pairs (bp)" if mode == "bp" else "Number of Blocks"
    y_formatter = lambda value: f"{int(value):,}"

    ax_hist.bar(
        range(n_intersections),
        counts,
        color="#2c3e50",
        width=0.6,
        edgecolor="black",
        alpha=0.9
    )
    ax_hist.set_ylabel(
        f"Intersection Size\n({metric_label})", fontsize=12, fontweight="bold"
    )
    ax_hist.set_xticks([])
    ax_hist.set_xlim(-0.6, max(n_intersections - 0.2, 0.5))
    ax_hist.spines["top"].set_visible(False)
    ax_hist.spines["right"].set_visible(False)

    max_val = counts.max() if n_intersections else 1
    ax_hist.set_ylim(0, max_val * 1.35)
    for index, value in enumerate(counts):
        ax_hist.text(
            index,
            value + max_val * 0.02,
            y_formatter(value),
            ha="left",
            va="bottom",
            fontsize=9,
            rotation=45
        )

    sorted_sizes = [set_sizes[genome] for genome in sorted_genomes]
    ax_set.barh(
        range(n_sets),
        sorted_sizes,
        color="#34495e",
        height=0.5,
        edgecolor="black",
        alpha=0.9
    )
    ax_set.set_xlabel(f"Total Size ({metric_label})", fontsize=12, fontweight="bold")
    ax_set.set_yticks(range(n_sets))
    ax_set.set_yticklabels(sorted_genomes, fontsize=9, fontweight="bold")
    row_limits = (-0.5, max(n_sets - 0.5, 0.5))
    ax_set.set_ylim(row_limits)
    ax_matrix.set_ylim(row_limits)

    min_size = min(sorted_sizes) if sorted_sizes else 0
    max_size = max(sorted_sizes) if sorted_sizes else 0
    size_range = max_size - min_size
    if size_range == 0:
        size_range = max_size * 0.1 if max_size > 0 else 1
    lower_lim = max(0, min_size - size_range * 0.5)
    upper_lim = max_size + size_range * 0.15
    if upper_lim <= lower_lim:
        upper_lim = lower_lim + 1
    ax_set.set_xlim(upper_lim, lower_lim)
    ax_set.spines["top"].set_visible(False)
    ax_set.spines["left"].set_visible(False)
    ax_set.xaxis.grid(True, linestyle="--", alpha=0.5)
    ax_set.xaxis.set_major_formatter(
        plt.FuncFormatter(lambda value, loc: f"{int(value):,}")
    )
    plt.setp(ax_set.xaxis.get_majorticklabels(), rotation=45, ha="right")

    ax_matrix.set_xlim(-0.5, max(n_intersections - 0.5, 0.5))
    ax_matrix.set_xticks([])
    ax_matrix.tick_params(axis="y", which="both", left=False, labelleft=False)

    for sample_index in range(n_sets):
        bg_color = "#f8f9fa" if sample_index % 2 == 0 else "#ffffff"
        ax_matrix.axhspan(sample_index - 0.5, sample_index + 0.5, color=bg_color, zorder=0)
        ax_matrix.axhline(
            sample_index,
            color="#bdc3c7",
            linestyle="-",
            linewidth=0.5,
            alpha=0.4,
            zorder=1
        )

    genome_indices = {genome: index for index, genome in enumerate(sorted_genomes)}
    matrix = np.zeros((n_sets, n_intersections), dtype=bool)
    for intersection_index, members in enumerate(top_intersections["members"]):
        for genome in members:
            matrix[genome_indices[genome], intersection_index] = True

    inactive_y, inactive_x = np.where(~matrix)
    active_y, active_x = np.where(matrix)
    ax_matrix.scatter(inactive_x, inactive_y, s=18, color="#dcdde1", zorder=2)

    segments = []
    for intersection_index in range(n_intersections):
        active_indices = np.flatnonzero(matrix[:, intersection_index])
        if active_indices.size > 1:
            segments.append([
                (intersection_index, active_indices.min()),
                (intersection_index, active_indices.max())
            ])
    if segments:
        ax_matrix.add_collection(
            LineCollection(segments, colors="#27ae60", linewidths=1.7, zorder=3)
        )
    ax_matrix.scatter(active_x, active_y, s=30, color="#27ae60", zorder=4)

    for spine in ("top", "right", "left", "bottom"):
        ax_matrix.spines[spine].set_visible(False)

    fig.tight_layout()
    if verbose:
        print(f"Saving plot to: {output_img}")

    output_format = os.path.splitext(output_img)[1].lstrip(".").lower() or "png"
    supported_formats = fig.canvas.get_supported_filetypes()
    if output_format not in supported_formats:
        plt.close(fig)
        raise ValueError(
            f"Unsupported output format '.{output_format}'. "
            f"Supported formats: {', '.join(sorted(supported_formats))}"
        )
    fig.savefig(output_img, format=output_format, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    args = parse_arguments(argv)
    if args.top < 0:
        sys.exit("Error: --top must be zero or greater.")
    if not os.path.exists(args.input_file):
        sys.exit(f"Error: File '{args.input_file}' not found.")
    intersections, sizes, genomes = process_data(
        args.input_file, args.mode, verbose=args.verb
    )
    plot_upset(
        intersections,
        sizes,
        genomes,
        args.top,
        args.out,
        args.mode,
        verbose=args.verb,
        skip_single_dots=args.skip_single_dots
    )


if __name__ == "__main__":
    main()
