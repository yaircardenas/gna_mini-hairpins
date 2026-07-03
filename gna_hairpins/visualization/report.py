"""HTML report generator for gna_hairpins results."""

from pathlib import Path
from datetime import datetime
from typing import List, Optional
import base64
import logging

import pandas as pd

from ..config import SearchConfig
from .. import __version__

logger = logging.getLogger("gna_hairpins.report")


def image_to_base64(image_path: Path) -> Optional[str]:
    """Convert image file to base64 string for embedding in HTML."""
    if not image_path.exists():
        return None
    try:
        with open(image_path, "rb") as f:
            return base64.b64encode(f.read()).decode("utf-8")
    except Exception as e:
        logger.warning(f"Could not encode image {image_path}: {e}")
        return None


def generate_html_report(
    df: pd.DataFrame,
    config: SearchConfig,
    input_file: str,
    num_sequences: int,
) -> None:
    """
    Generate a comprehensive HTML report of the analysis results.

    Args:
        df: Results DataFrame
        config: Search configuration used
        input_file: Name of input FASTA file
        num_sequences: Total number of sequences analyzed
    """
    out_dir = config.output.directory
    report_path = out_dir / "report.html"

    # Collect statistics
    if df.empty:
        num_hairpins = 0
        num_seqs_with_hairpins = 0
        unique_hairpins = 0
        avg_delta_g = 0
        min_delta_g = 0
        max_delta_g = 0
        top_hairpins = pd.DataFrame()
    else:
        num_hairpins = len(df)
        num_seqs_with_hairpins = df["Sequence_Name"].nunique()
        unique_hairpins = df["Hairpin"].nunique()
        avg_delta_g = df["Delta_G"].mean()
        min_delta_g = df["Delta_G"].min()
        max_delta_g = df["Delta_G"].max()
        top_hairpins = df["Hairpin"].value_counts().head(10).reset_index()
        top_hairpins.columns = ["Hairpin", "Frequency"]

    # List of plot files to include
    plot_files = [
        ("hairpin_seqlogo.png", "Sequence Logo"),
        ("hairpin_density.png", "Position Density (KDE)"),
        ("hairpin_density_hist.png", "Position Histogram + KDE"),
        ("hairpin_relative_position.png", "Relative Position Distribution"),
        ("hairpin_heatmap.png", "Conservation Heatmap"),
        ("hairpin_histogram.png", "Hairpin Frequency"),
        ("hairpin_wordcloud.png", "Word Cloud"),
        ("hairpin_scatter.png", "Stability vs Frequency"),
        ("hairpin_piechart.png", "Top Hairpins Distribution"),
        ("hairpin_gc_vs_stability.png", "GC Content vs Stability"),
        ("hairpin_tm_distribution.png", "Melting Temperature Distribution"),
    ]

    # Build images HTML
    images_html = ""
    for filename, title in plot_files:
        img_path = out_dir / filename
        if img_path.exists():
            b64 = image_to_base64(img_path)
            if b64:
                images_html += f'''
                <div class="plot-container">
                    <h3>{title}</h3>
                    <img src="data:image/png;base64,{b64}" alt="{title}">
                </div>
                '''
            else:
                images_html += f'''
                <div class="plot-container">
                    <h3>{title}</h3>
                    <img src="{filename}" alt="{title}">
                </div>
                '''

    # Build top hairpins table
    if not top_hairpins.empty:
        top_table_rows = ""
        for _, row in top_hairpins.iterrows():
            top_table_rows += f"<tr><td><code>{row['Hairpin']}</code></td><td>{row['Frequency']}</td></tr>"
        top_table = f"""
        <table class="data-table">
            <thead>
                <tr><th>Hairpin Sequence</th><th>Frequency</th></tr>
            </thead>
            <tbody>
                {top_table_rows}
            </tbody>
        </table>
        """
    else:
        top_table = "<p>No hairpins found.</p>"

    # Build results table (first 100 rows)
    if not df.empty:
        display_df = df.head(100)[["Sequence_Name", "Hairpin", "Start_Position", "End_Position", "Delta_G", "Structure", "Loop", "Stem_Size"]]
        results_rows = ""
        for _, row in display_df.iterrows():
            results_rows += f"""
            <tr>
                <td title="{row['Sequence_Name']}">{str(row['Sequence_Name'])[:30]}...</td>
                <td><code>{row['Hairpin']}</code></td>
                <td>{row['Start_Position']}</td>
                <td>{row['End_Position']}</td>
                <td>{row['Delta_G']:.2f}</td>
                <td><code>{row['Structure']}</code></td>
                <td>{row['Loop']}</td>
                <td>{row['Stem_Size']}</td>
            </tr>
            """
        results_table = f"""
        <table class="data-table results-table">
            <thead>
                <tr>
                    <th>Sequence</th>
                    <th>Hairpin</th>
                    <th>Start</th>
                    <th>End</th>
                    <th>ΔG</th>
                    <th>Structure</th>
                    <th>Loop</th>
                    <th>Stem</th>
                </tr>
            </thead>
            <tbody>
                {results_rows}
            </tbody>
        </table>
        {"<p><em>Showing first 100 results. See hairpins.tsv for complete data.</em></p>" if len(df) > 100 else ""}
        """
    else:
        results_table = "<p>No hairpins found matching the search criteria.</p>"

    # Generate HTML
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GNA Hairpins Analysis Report</title>
    <style>
        :root {{
            --primary-color: #2c3e50;
            --secondary-color: #3498db;
            --accent-color: #e74c3c;
            --bg-color: #f5f6fa;
            --card-bg: #ffffff;
            --text-color: #2c3e50;
            --border-color: #dcdde1;
        }}

        * {{
            margin: 0;
            padding: 0;
            box-sizing: border-box;
        }}

        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            background-color: var(--bg-color);
            color: var(--text-color);
            line-height: 1.6;
        }}

        .container {{
            max-width: 1400px;
            margin: 0 auto;
            padding: 20px;
        }}

        header {{
            background: linear-gradient(135deg, var(--primary-color), var(--secondary-color));
            color: white;
            padding: 40px 20px;
            text-align: center;
            margin-bottom: 30px;
            border-radius: 10px;
        }}

        header h1 {{
            font-size: 2.5em;
            margin-bottom: 10px;
        }}

        header p {{
            opacity: 0.9;
            font-size: 1.1em;
        }}

        .section {{
            background: var(--card-bg);
            border-radius: 10px;
            padding: 25px;
            margin-bottom: 25px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
        }}

        .section h2 {{
            color: var(--primary-color);
            border-bottom: 3px solid var(--secondary-color);
            padding-bottom: 10px;
            margin-bottom: 20px;
        }}

        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 20px;
            margin-bottom: 20px;
        }}

        .stat-card {{
            background: linear-gradient(135deg, var(--secondary-color), #2980b9);
            color: white;
            padding: 20px;
            border-radius: 10px;
            text-align: center;
        }}

        .stat-card.accent {{
            background: linear-gradient(135deg, var(--accent-color), #c0392b);
        }}

        .stat-card.green {{
            background: linear-gradient(135deg, #27ae60, #1e8449);
        }}

        .stat-card .value {{
            font-size: 2.5em;
            font-weight: bold;
            display: block;
        }}

        .stat-card .label {{
            font-size: 0.9em;
            opacity: 0.9;
        }}

        .config-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 15px;
        }}

        .config-item {{
            background: var(--bg-color);
            padding: 15px;
            border-radius: 8px;
            border-left: 4px solid var(--secondary-color);
        }}

        .config-item strong {{
            color: var(--primary-color);
        }}

        .data-table {{
            width: 100%;
            border-collapse: collapse;
            margin-top: 15px;
        }}

        .data-table th,
        .data-table td {{
            padding: 12px;
            text-align: left;
            border-bottom: 1px solid var(--border-color);
        }}

        .data-table th {{
            background: var(--primary-color);
            color: white;
            font-weight: 600;
        }}

        .data-table tr:hover {{
            background: var(--bg-color);
        }}

        .data-table code {{
            background: #ecf0f1;
            padding: 2px 6px;
            border-radius: 4px;
            font-family: 'Consolas', monospace;
        }}

        .results-table {{
            font-size: 0.9em;
        }}

        .results-table td:first-child {{
            max-width: 200px;
            overflow: hidden;
            text-overflow: ellipsis;
            white-space: nowrap;
        }}

        .plots-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(500px, 1fr));
            gap: 25px;
        }}

        .plot-container {{
            background: var(--bg-color);
            padding: 15px;
            border-radius: 10px;
            text-align: center;
        }}

        .plot-container h3 {{
            color: var(--primary-color);
            margin-bottom: 15px;
            font-size: 1.1em;
        }}

        .plot-container img {{
            max-width: 100%;
            height: auto;
            border-radius: 8px;
            box-shadow: 0 2px 8px rgba(0,0,0,0.1);
        }}

        .files-list {{
            list-style: none;
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 10px;
        }}

        .files-list li {{
            background: var(--bg-color);
            padding: 10px 15px;
            border-radius: 6px;
        }}

        .files-list li a {{
            color: var(--secondary-color);
            text-decoration: none;
        }}

        .files-list li a:hover {{
            text-decoration: underline;
        }}

        footer {{
            text-align: center;
            padding: 20px;
            color: #7f8c8d;
            font-size: 0.9em;
        }}

        @media (max-width: 768px) {{
            .plots-grid {{
                grid-template-columns: 1fr;
            }}

            header h1 {{
                font-size: 1.8em;
            }}
        }}
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>🧬 GNA Hairpins Analysis Report</h1>
            <p>Generated on {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
        </header>

        <section class="section">
            <h2>📊 Summary Statistics</h2>
            <div class="stats-grid">
                <div class="stat-card">
                    <span class="value">{num_sequences}</span>
                    <span class="label">Sequences Analyzed</span>
                </div>
                <div class="stat-card green">
                    <span class="value">{num_seqs_with_hairpins}</span>
                    <span class="label">Sequences with Hairpins</span>
                </div>
                <div class="stat-card accent">
                    <span class="value">{num_hairpins}</span>
                    <span class="label">Total Hairpins Found</span>
                </div>
                <div class="stat-card">
                    <span class="value">{unique_hairpins}</span>
                    <span class="label">Unique Hairpin Sequences</span>
                </div>
            </div>
            <div class="stats-grid">
                <div class="stat-card green">
                    <span class="value">{avg_delta_g:.2f}</span>
                    <span class="label">Average ΔG (kcal/mol)</span>
                </div>
                <div class="stat-card">
                    <span class="value">{min_delta_g:.2f}</span>
                    <span class="label">Most Stable ΔG</span>
                </div>
                <div class="stat-card accent">
                    <span class="value">{max_delta_g:.2f}</span>
                    <span class="label">Least Stable ΔG</span>
                </div>
            </div>
        </section>

        <section class="section">
            <h2>⚙️ Analysis Configuration</h2>
            <div class="config-grid">
                <div class="config-item">
                    <strong>Input File:</strong> {input_file}
                </div>
                <div class="config-item">
                    <strong>Stem Size:</strong> {config.stem.min_size} - {config.stem.max_size} nt
                </div>
                <div class="config-item">
                    <strong>Loop Sequences:</strong> {', '.join(config.loop.sequences)}
                </div>
                <div class="config-item">
                    <strong>Max ΔG:</strong> {config.thermodynamics.max_delta_g} kcal/mol
                </div>
                <div class="config-item">
                    <strong>Temperature:</strong> {config.thermodynamics.temperature}°C
                </div>
                <div class="config-item">
                    <strong>Wobble Pairs:</strong> {'Allowed' if config.stem.allow_wobble else 'Not allowed'}
                </div>
                <div class="config-item">
                    <strong>Max Mismatches:</strong> {config.stem.max_mismatches}
                </div>
                <div class="config-item">
                    <strong>Flanking Size:</strong> {config.position.flank_size} nt
                </div>
            </div>
        </section>

        <section class="section">
            <h2>🏆 Top 10 Most Frequent Hairpins</h2>
            {top_table}
        </section>

        <section class="section">
            <h2>📈 Visualizations</h2>
            <div class="plots-grid">
                {images_html}
            </div>
        </section>

        <section class="section">
            <h2>📋 Results Table</h2>
            {results_table}
        </section>

        <section class="section">
            <h2>📁 Output Files</h2>
            <ul class="files-list">
                <li>📄 <a href="hairpins.tsv">hairpins.tsv</a> - Complete results table</li>
                <li>📄 <a href="hairpins.bed">hairpins.bed</a> - BED format (genome browsers)</li>
                <li>📄 <a href="hairpins.gff3">hairpins.gff3</a> - GFF3 annotation format</li>
                <li>📄 <a href="hairpin_frequency.tsv">hairpin_frequency.tsv</a> - Frequency table</li>
                <li>🧬 <a href="sequences_without_hairpins.fasta">sequences_without_hairpins.fasta</a> - Sequences without hairpins</li>
            </ul>
        </section>

        <footer>
            <p>Generated by <strong>GNA Hairpins v{__version__}</strong> |
            <a href="https://github.com/yourusername/gna-hairpins">Documentation</a></p>
        </footer>
    </div>
</body>
</html>
"""

    # Write report
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(html_content)

    logger.info(f"HTML report generated: {report_path}")
