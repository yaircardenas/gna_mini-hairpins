"""Static visualization using matplotlib and seaborn."""

from pathlib import Path
from math import ceil
from typing import Optional
import logging

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from wordcloud import WordCloud

from ..config import SearchConfig

logger = logging.getLogger("gna_hairpins.visualization")

# Set default style
sns.set_theme(style="whitegrid")


def save_plot(fig: plt.Figure, path: Path, dpi: int = 300) -> None:
    """Save a figure and close it."""
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    logger.debug(f"Saved plot: {path}")


def generate_all_plots(
    df: pd.DataFrame,
    config: SearchConfig,
) -> None:
    """
    Generate all plots based on configuration.

    Args:
        df: Results DataFrame
        config: Search configuration
    """
    if df.empty:
        logger.warning("No data for plotting")
        return

    out_dir = config.output.directory
    dpi = config.output.dpi

    logger.info("Generating plots...")

    # Static plots
    generate_static_plots(df, out_dir, dpi)

    # Sequence logo
    try:
        from .seqlogo import generate_logo_from_dataframe
        generate_logo_from_dataframe(
            df,
            out_dir / "hairpin_seqlogo.png",
            title="Hairpin Sequence Logo",
            dpi=dpi,
        )
    except Exception as e:
        logger.warning(f"Could not generate sequence logo: {e}")

    # Interactive plots (optional)
    if config.output.interactive_plots:
        try:
            from .interactive import generate_interactive_plots
            generate_interactive_plots(df, out_dir)
        except ImportError:
            logger.warning("Plotly not available for interactive plots. Install with: pip install plotly")

    logger.info("Plots generated successfully")


def generate_static_plots(
    df: pd.DataFrame,
    out_dir: Path,
    dpi: int = 300,
) -> None:
    """
    Generate all static matplotlib/seaborn plots.

    Args:
        df: Results DataFrame
        out_dir: Output directory
        dpi: Image resolution
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Position density (KDE)
    if len(df) > 1:
        plot_kde_density(df, out_dir / "hairpin_density.png", dpi)

    # 2. Histogram + KDE
    if len(df) > 1:
        plot_kde_histogram(df, out_dir / "hairpin_density_hist.png", dpi)

    # 3. Relative position distribution
    if len(df) > 1 and "Relative_Pos" in df.columns:
        plot_relative_position(df, out_dir / "hairpin_relative_position.png", dpi)

    # 4. Heatmap
    if len(df) > 0:
        plot_heatmap(df, out_dir / "hairpin_heatmap.png", dpi)

    # 5. Wordcloud
    plot_wordcloud(df, out_dir / "hairpin_wordcloud.png", dpi)

    # 6. Frequency histogram
    plot_frequency_histogram(df, out_dir / "hairpin_histogram.png", dpi)

    # 7. Scatter: DeltaG vs Frequency
    plot_stability_vs_frequency(df, out_dir / "hairpin_scatter.png", dpi)

    # 8. Pie chart
    plot_pie_chart(df, out_dir / "hairpin_piechart.png", dpi)

    # 9. GC content vs stability
    if "GC_Content" in df.columns and len(df) > 1:
        plot_gc_vs_stability(df, out_dir / "hairpin_gc_vs_stability.png", dpi)

    # 10. Tm distribution
    if "Tm" in df.columns and len(df) > 1:
        plot_tm_distribution(df, out_dir / "hairpin_tm_distribution.png", dpi)


def get_dynamic_axis_range(data: pd.Series, margin: float = 0.05) -> tuple:
    """Calculate dynamic axis range with margin."""
    min_val = data.min()
    max_val = data.max()
    range_val = max_val - min_val
    margin_val = range_val * margin if range_val > 0 else 1
    return (max(0, min_val - margin_val), max_val + margin_val)


def plot_kde_density(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Plot kernel density estimate of hairpin positions."""
    fig, ax = plt.subplots(figsize=(10, 5))

    positions = df["Start_Position"].dropna().astype(float)

    sns.kdeplot(positions, fill=True, color="teal", alpha=0.6, ax=ax)

    # Dynamic axis range
    min_x, max_x = get_dynamic_axis_range(positions)
    ax.set_xlim(0, max_x)

    # Dynamic tick spacing
    range_x = max_x
    if range_x <= 1000:
        tick_step = 100
    elif range_x <= 5000:
        tick_step = 500
    else:
        tick_step = 1000

    ticks = np.arange(0, max_x + 1, tick_step)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{int(t)} nt" for t in ticks], rotation=30)

    ax.set_xlabel("Genome Position (nt)", fontsize=11)
    ax.set_ylabel("Density", fontsize=11)
    ax.set_title("Density of Mini-Hairpin Positions", fontsize=13)

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_kde_histogram(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Plot histogram with KDE overlay."""
    fig, ax = plt.subplots(figsize=(10, 5))

    positions = df["Start_Position"].dropna().astype(float)

    # Calculate number of bins dynamically
    n_bins = min(50, max(10, len(positions) // 10))

    sns.histplot(positions, bins=n_bins, stat="density", color="gray", alpha=0.5, ax=ax)
    sns.kdeplot(positions, color="darkblue", lw=2, ax=ax)

    # Dynamic axis
    min_x, max_x = get_dynamic_axis_range(positions)
    ax.set_xlim(0, max_x)

    ax.set_xlabel("Genome Position (nt)", fontsize=11)
    ax.set_ylabel("Density", fontsize=11)
    ax.set_title("Histogram + KDE of Mini-Hairpin Positions", fontsize=13)

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_relative_position(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Plot relative position distribution."""
    fig, ax = plt.subplots(figsize=(8, 5))

    sns.histplot(df["Relative_Pos"], bins=20, kde=True, color="purple", ax=ax)

    ax.set_xlim(0, 1)
    ax.set_xlabel("Normalized Position (0.0 = Start, 1.0 = End)", fontsize=11)
    ax.set_ylabel("Count", fontsize=11)
    ax.set_title("Distribution of Relative Positions (5' → 3')", fontsize=13)

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_heatmap(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
    bin_size: int = 100,
) -> None:
    """Plot conservation heatmap across genomes."""
    try:
        max_len = int(df["Genome_Length"].max())
        num_bins = ceil(max_len / bin_size)

        data = []
        row_labels = []

        for genome, group in df.groupby("Sequence_Name"):
            counts = np.zeros(num_bins, dtype=int)
            for start, end in zip(group["Start_Position"], group["End_Position"]):
                sbin = int(start // bin_size)
                ebin = int(end // bin_size)
                if sbin < num_bins:
                    counts[sbin:min(ebin + 1, num_bins)] += 1
            data.append(counts)
            row_labels.append(str(genome)[:30])  # Truncate long names

        if not data:
            return

        matrix = np.vstack(data)

        # Dynamic figure size
        width = max(12, num_bins * 0.3)
        height = max(4, len(row_labels) * 0.25)

        fig, ax = plt.subplots(figsize=(width, height), constrained_layout=True)

        sns.heatmap(
            matrix,
            cmap="plasma",
            cbar=True,
            ax=ax,
            cbar_kws={"shrink": 0.8, "pad": 0.02},
            xticklabels=False,
            yticklabels=row_labels if len(row_labels) <= 50 else False,
        )

        # X-axis ticks
        step = max(1, num_bins // 10)
        xticks = np.arange(0, num_bins, step)
        ax.set_xticks(xticks)
        ax.set_xticklabels([f"{i * bin_size} nt" for i in xticks], rotation=45, ha="right")

        ax.set_xlabel("Genomic Position (nt)")
        ax.set_ylabel("Genomes")
        ax.set_title(f"Mini-Hairpin Distribution Heatmap (Bin size {bin_size} nt)")

        save_plot(fig, output_path, dpi)

    except Exception as e:
        logger.warning(f"Could not generate heatmap: {e}")


def plot_wordcloud(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Generate word cloud of hairpin sequences."""
    if df.empty:
        return

    freq = df["Hairpin"].value_counts().to_dict()
    if not freq:
        return

    wordcloud = WordCloud(
        width=800,
        height=400,
        background_color="white",
        colormap="viridis",
    ).generate_from_frequencies(freq)

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.imshow(wordcloud, interpolation="bilinear")
    ax.axis("off")
    ax.set_title("Hairpin Sequence Frequency Word Cloud")

    save_plot(fig, output_path, dpi)


def plot_frequency_histogram(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
    top_n: int = 20,
) -> None:
    """Plot bar chart of top hairpin frequencies."""
    if df.empty:
        return

    freq = df["Hairpin"].value_counts().head(top_n)

    fig, ax = plt.subplots(figsize=(12, 5))
    freq.plot(kind="bar", ax=ax, color="steelblue")

    ax.set_xlabel("Hairpin Sequence")
    ax.set_ylabel("Frequency")
    ax.set_title(f"Top {min(top_n, len(freq))} Hairpin Sequences")
    plt.xticks(rotation=45, ha="right")

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_stability_vs_frequency(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Scatter plot of stability (DeltaG) vs frequency."""
    if df.empty:
        return

    freq = df["Hairpin"].value_counts()

    fig, ax = plt.subplots(figsize=(8, 6))

    # Get frequency for each hairpin occurrence
    hairpin_freq = df["Hairpin"].map(freq)

    scatter = ax.scatter(
        df["Delta_G"],
        hairpin_freq,
        s=80,
        alpha=0.6,
        c="steelblue",
        edgecolors="white",
        linewidth=0.5,
    )

    ax.set_xlabel("ΔG (kcal/mol)", fontsize=11)
    ax.set_ylabel("Frequency", fontsize=11)
    ax.set_title("Hairpin Stability vs Frequency", fontsize=13)
    ax.grid(True, alpha=0.3)

    # Label top 3
    top3 = freq.head(3).index
    for seq in top3:
        subset = df[df["Hairpin"] == seq]
        if not subset.empty:
            x = subset["Delta_G"].iloc[0]
            y = freq[seq]
            ax.annotate(
                seq,
                (x, y),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=8,
                alpha=0.8,
            )

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_pie_chart(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
    top_n: int = 10,
) -> None:
    """Pie chart of top hairpin sequences."""
    if df.empty:
        return

    freq = df["Hairpin"].value_counts().head(top_n)

    fig, ax = plt.subplots(figsize=(8, 8))

    total = freq.sum()
    percentages = 100 * freq.values / total

    wedges, texts, autotexts = ax.pie(
        freq,
        labels=None,
        autopct="%1.1f%%",
        startangle=90,
        colors=sns.color_palette("Set3", len(freq)),
    )

    # Adjust text rotation for small slices
    for pct, autotext in zip(percentages, autotexts):
        autotext.set_fontsize(8)
        if pct < 4:
            autotext.set_rotation(60)

    ax.legend(
        wedges,
        freq.index,
        title="Hairpins",
        loc="center left",
        bbox_to_anchor=(1, 0, 0.5, 1),
    )

    ax.set_title(f"Top {len(freq)} Hairpin Sequences Distribution")

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_gc_vs_stability(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Scatter plot of GC content vs stability."""
    fig, ax = plt.subplots(figsize=(8, 6))

    if "Tm" in df.columns:
        scatter = sns.scatterplot(
            data=df,
            x="GC_Content",
            y="Delta_G",
            hue="Tm",
            palette="viridis",
            alpha=0.7,
            ax=ax,
        )
    else:
        scatter = sns.scatterplot(
            data=df,
            x="GC_Content",
            y="Delta_G",
            alpha=0.7,
            ax=ax,
        )

    ax.set_xlabel("GC Content (%)", fontsize=11)
    ax.set_ylabel("ΔG (kcal/mol)", fontsize=11)
    ax.set_title("GC Content vs Stability", fontsize=13)

    fig.tight_layout()
    save_plot(fig, output_path, dpi)


def plot_tm_distribution(
    df: pd.DataFrame,
    output_path: Path,
    dpi: int = 300,
) -> None:
    """Histogram of melting temperatures."""
    fig, ax = plt.subplots(figsize=(8, 5))

    sns.histplot(df["Tm"], bins=20, kde=True, color="orange", ax=ax)

    ax.set_xlabel("Melting Temperature (°C)", fontsize=11)
    ax.set_ylabel("Count", fontsize=11)
    ax.set_title("Melting Temperature (Tm) Distribution", fontsize=13)

    fig.tight_layout()
    save_plot(fig, output_path, dpi)
