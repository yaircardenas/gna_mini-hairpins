"""Interactive visualizations using Plotly (optional dependency)."""

from pathlib import Path
from typing import Optional
import logging

import pandas as pd

logger = logging.getLogger("gna_hairpins.interactive")


def check_plotly_available() -> bool:
    """Check if plotly is available."""
    try:
        import plotly
        return True
    except ImportError:
        return False


def generate_interactive_plots(
    df: pd.DataFrame,
    out_dir: Path,
) -> None:
    """
    Generate interactive Plotly plots.

    Args:
        df: Results DataFrame
        out_dir: Output directory
    """
    if not check_plotly_available():
        logger.warning("Plotly not available. Install with: pip install plotly")
        return

    if df.empty:
        logger.warning("No data for interactive plots")
        return

    import plotly.express as px
    import plotly.graph_objects as go

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Interactive scatter: DeltaG vs GC Content
    if "GC_Content" in df.columns:
        plot_interactive_scatter(df, out_dir / "interactive_scatter.html")

    # 2. Interactive position distribution
    plot_interactive_positions(df, out_dir / "interactive_positions.html")

    # 3. Interactive heatmap
    plot_interactive_heatmap(df, out_dir / "interactive_heatmap.html")

    logger.info("Interactive plots generated")


def plot_interactive_scatter(
    df: pd.DataFrame,
    output_path: Path,
) -> None:
    """Create interactive scatter plot of stability vs GC content."""
    import plotly.express as px

    fig = px.scatter(
        df,
        x="GC_Content",
        y="Delta_G",
        color="Tm" if "Tm" in df.columns else None,
        hover_data=["Hairpin", "Sequence_Name", "Start_Position"],
        title="Hairpin Stability vs GC Content",
        labels={
            "GC_Content": "GC Content (%)",
            "Delta_G": "ΔG (kcal/mol)",
            "Tm": "Melting Temperature (°C)",
        },
    )

    fig.update_layout(
        template="plotly_white",
        hovermode="closest",
    )

    fig.write_html(str(output_path))
    logger.debug(f"Saved interactive scatter: {output_path}")


def plot_interactive_positions(
    df: pd.DataFrame,
    output_path: Path,
) -> None:
    """Create interactive histogram of hairpin positions."""
    import plotly.express as px

    fig = px.histogram(
        df,
        x="Start_Position",
        nbins=50,
        title="Distribution of Hairpin Positions",
        labels={"Start_Position": "Genome Position (nt)"},
        marginal="rug",
        hover_data=["Hairpin", "Delta_G"],
    )

    fig.update_layout(
        template="plotly_white",
        bargap=0.1,
    )

    fig.write_html(str(output_path))
    logger.debug(f"Saved interactive positions: {output_path}")


def plot_interactive_heatmap(
    df: pd.DataFrame,
    output_path: Path,
    bin_size: int = 100,
) -> None:
    """Create interactive heatmap of hairpin distribution."""
    import plotly.graph_objects as go
    import numpy as np
    from math import ceil

    max_len = int(df["Genome_Length"].max())
    num_bins = ceil(max_len / bin_size)

    # Build matrix
    genomes = df["Sequence_Name"].unique()
    matrix = []
    y_labels = []

    for genome in genomes:
        group = df[df["Sequence_Name"] == genome]
        counts = np.zeros(num_bins)
        for start in group["Start_Position"]:
            bin_idx = int(start // bin_size)
            if bin_idx < num_bins:
                counts[bin_idx] += 1
        matrix.append(counts)
        y_labels.append(str(genome)[:40])

    if not matrix:
        return

    matrix = np.array(matrix)

    # Create heatmap
    x_labels = [f"{i * bin_size}" for i in range(num_bins)]

    fig = go.Figure(data=go.Heatmap(
        z=matrix,
        x=x_labels,
        y=y_labels,
        colorscale="Plasma",
        hoverongaps=False,
        hovertemplate="Position: %{x} nt<br>Genome: %{y}<br>Count: %{z}<extra></extra>",
    ))

    fig.update_layout(
        title=f"Hairpin Distribution Heatmap (Bin: {bin_size} nt)",
        xaxis_title="Genomic Position (nt)",
        yaxis_title="Genome",
        template="plotly_white",
    )

    # Reduce x-axis tick density
    fig.update_xaxes(
        tickmode="auto",
        nticks=20,
    )

    fig.write_html(str(output_path))
    logger.debug(f"Saved interactive heatmap: {output_path}")


def create_genome_browser_view(
    df: pd.DataFrame,
    genome_name: str,
    output_path: Path,
) -> None:
    """
    Create a genome browser-like view for a single genome.

    Args:
        df: Results DataFrame
        genome_name: Name of genome to visualize
        output_path: Output HTML path
    """
    import plotly.graph_objects as go

    genome_df = df[df["Sequence_Name"] == genome_name]
    if genome_df.empty:
        logger.warning(f"No hairpins found for genome: {genome_name}")
        return

    genome_len = genome_df["Genome_Length"].iloc[0]

    fig = go.Figure()

    # Add hairpin annotations as rectangles
    for _, row in genome_df.iterrows():
        fig.add_shape(
            type="rect",
            x0=row["Start_Position"],
            x1=row["End_Position"],
            y0=0,
            y1=1,
            fillcolor="steelblue",
            opacity=0.7,
            line_width=0,
        )

        # Add hover annotation
        fig.add_trace(go.Scatter(
            x=[(row["Start_Position"] + row["End_Position"]) / 2],
            y=[0.5],
            mode="markers",
            marker=dict(size=1, opacity=0),
            hovertemplate=(
                f"<b>{row['Hairpin']}</b><br>"
                f"Position: {row['Start_Position']}-{row['End_Position']}<br>"
                f"ΔG: {row['Delta_G']:.2f} kcal/mol<br>"
                f"Structure: {row['Structure']}"
                "<extra></extra>"
            ),
            showlegend=False,
        ))

    fig.update_layout(
        title=f"Hairpin Locations: {genome_name}",
        xaxis_title="Position (nt)",
        xaxis=dict(range=[0, genome_len]),
        yaxis=dict(visible=False, range=[0, 1]),
        template="plotly_white",
        height=200,
    )

    fig.write_html(str(output_path))
    logger.debug(f"Saved genome browser view: {output_path}")
