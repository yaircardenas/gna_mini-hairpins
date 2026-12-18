#!/usr/bin/env python3
"""Densitometry of the PAGE gels (Figures 5 and 6; Supplementary Table S7A-B).

Two analyses, both run on the same processed copy of each gel image and never on the image used
for display:
  mobility  - band position per lane, expressed as the distance from the loading well and
              normalised within each gel to the band of the linear (random-sequence) control,
              which therefore defines a relative mobility of 1.0 (Table S7A);
  nuclease  - integrated signal inside a window taken from the no-enzyme lane of each
              oligonucleotide (band peak +/- 1.6 x FWHM) and applied unchanged to the three lanes
              of that oligonucleotide, reported as a percentage of the no-enzyme lane (Table S7B).

Image handling, identical for both: the red channel is read, a per-row background (92nd percentile
of the image) is subtracted so that dark bands become positive signal, and a 3-pixel median filter
removes isolated speckles. Lane centres are placed on an evenly spaced grid fitted to the loading
wells. Band centres are intensity-weighted centroids at full width at half maximum; when a gel
carries a faint horizontal artefact near the front, restrict the search with --window.

Usage
-----
python gel_densitometry.py mobility --image 5A.png --lanes 6 --control-lane 3 \
       --window 270 435 --label "TPE, native" --out mobility_5A.csv
python gel_densitometry.py nuclease --image 6.png --lanes 12 --group-size 3 \
       --names ssCPSw-11 ssCPSm-11 ssYoshizawa88-11 ssRandom11 --out nuclease.csv

Requires numpy, pandas, scipy and matplotlib (for image reading only).
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib.image as mpimg
from scipy.ndimage import median_filter, uniform_filter1d

BACKGROUND_PERCENTILE = 92
MEDIAN_FILTER_PX = 3
LANE_HALF_WIDTH_PX = 26      # half-width of the column strip averaged per lane
WINDOW_FWHM_FACTOR = 1.6     # nuclease window: peak +/- factor x FWHM of the control band
BASELINE_SPAN_PX = (20, 120) # band-free span below the wells used as the per-lane baseline


def load_signal(path):
    """Read the gel and return (signal, raw) with signal positive where the gel is dark."""
    img = mpimg.imread(path)
    raw = (img[..., 0] * 255 if img.dtype != np.uint8 else img[..., 0].astype(float))
    background = np.percentile(raw, BACKGROUND_PERCENTILE, axis=1, keepdims=True)
    return median_filter(np.clip(background - raw, 0, None), size=MEDIAN_FILTER_PX), raw


def well_row(signal, search=120):
    """Row of the loading wells: the sharpest drop of the mean profile near the top."""
    profile = uniform_filter1d(signal[:search].mean(1), 5)
    return int(np.argmin(np.diff(profile))) + 6


def lane_centres(signal, n_lanes, wells_row):
    """Evenly spaced grid fitted to the comb, scored by the mean signal in each window."""
    top = uniform_filter1d(signal[3:max(wells_row - 2, 8)].mean(0), 5)
    width = len(top)
    top = (top - top.min()) / (top.max() - top.min() + 1e-9)
    best = None
    for step in np.arange(width / (n_lanes + 3.0), width / max(n_lanes - 1.5, 1), 0.5):
        for offset in np.arange(6, width - (n_lanes - 1) * step - 6, 1.0):
            xs = offset + step * np.arange(n_lanes)
            if xs[-1] >= width - 3:
                continue
            score = sum(top[max(int(x) - 9, 0):int(x) + 9].mean() for x in xs)
            if best is None or score > best[0]:
                best = (score, [int(round(x)) for x in xs])
    return best[1]


def band(signal, centre, wells_row, window=None, half=LANE_HALF_WIDTH_PX):
    """Intensity-weighted centroid and FWHM of the main band of one lane."""
    x0, x1 = max(centre - half, 0), min(centre + half, signal.shape[1])
    profile = uniform_filter1d(signal[:, x0:x1].mean(1), 5).copy()
    lo_row = wells_row + 10 if window is None else wells_row + window[0]
    hi_row = signal.shape[0] - 16 if window is None else min(wells_row + window[1], signal.shape[0] - 1)
    segment = profile[lo_row:hi_row]
    peak = int(np.argmax(segment)) + lo_row
    half_max = 0.5 * profile[peak]
    lo, hi = peak, peak
    while lo > lo_row and profile[lo] > half_max:
        lo -= 1
    while hi < hi_row - 1 and profile[hi] > half_max:
        hi += 1
    rows = np.arange(lo, hi + 1)
    weights = profile[lo:hi + 1]
    return dict(profile=profile, peak=peak, centroid=float((rows * weights).sum() / weights.sum()),
                fwhm=int(hi - lo))


def mobility(args):
    signal, _ = load_signal(args.image)
    wells = well_row(signal)
    centres = lane_centres(signal, args.lanes, wells)
    window = tuple(args.window) if args.window else None
    bands = [band(signal, c, wells, window) for c in centres]
    distances = [b['centroid'] - wells for b in bands]
    reference = distances[args.control_lane - 1]
    rows = [dict(gel=os.path.basename(args.image), condition=args.label, lane=i + 1,
                 oligonucleotide=(args.names[i] if args.names and i < len(args.names) else ''),
                 migration_px=round(d, 1), relative_mobility=round(d / reference, 3),
                 band_fwhm_px=b['fwhm'],
                 search_window_px=f'{window[0]}-{window[1]}' if window else 'full lane')
            for i, (d, b) in enumerate(zip(distances, bands))]
    return pd.DataFrame(rows)


def nuclease(args):
    signal, _ = load_signal(args.image)
    wells = well_row(signal)
    centres = lane_centres(signal, args.lanes, wells)
    rows = []
    for group, first in enumerate(range(0, args.lanes, args.group_size)):
        lanes = list(range(first, min(first + args.group_size, args.lanes)))
        control = band(signal, centres[lanes[0]], wells, half=args.half_width)
        span = int(WINDOW_FWHM_FACTOR * control['fwhm'])
        lo = max(control['peak'] - span, wells + 8)
        hi = min(control['peak'] + span, signal.shape[0] - 12)
        reference_area = None
        for offset, lane in enumerate(lanes):
            x0 = max(centres[lane] - args.half_width, 0)
            x1 = min(centres[lane] + args.half_width, signal.shape[1])
            profile = uniform_filter1d(signal[:, x0:x1].mean(1), 5)
            baseline = np.median(profile[wells + BASELINE_SPAN_PX[0]:wells + BASELINE_SPAN_PX[1]])
            area = float(np.clip(profile[lo:hi] - baseline, 0, None).sum())
            if reference_area is None:
                reference_area = area
            rows.append(dict(gel=os.path.basename(args.image),
                             oligonucleotide=(args.names[group] if args.names and group < len(args.names) else f'group {group + 1}'),
                             lane=lane + 1,
                             treatment=(args.doses[offset] if args.doses and offset < len(args.doses)
                                        else ('control' if offset == 0 else f'dose {offset}')),
                             window_px=f'{lo - wells}-{hi - wells}',
                             integrated_signal=round(area, 1),
                             pct_of_no_enzyme=round(100 * area / reference_area, 1)))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('analysis', choices=['mobility', 'nuclease'])
    ap.add_argument('--image', required=True)
    ap.add_argument('--lanes', type=int, required=True)
    ap.add_argument('--control-lane', type=int, default=3, help='mobility: lane of the linear control')
    ap.add_argument('--window', type=int, nargs=2, default=None,
                    help='mobility: band search window in pixels below the wells')
    ap.add_argument('--label', default='', help='mobility: electrophoresis condition')
    ap.add_argument('--group-size', type=int, default=3, help='nuclease: lanes per oligonucleotide')
    ap.add_argument('--half-width', type=int, default=20, help='nuclease: half-width of the lane strip')
    ap.add_argument('--names', nargs='*', default=None)
    ap.add_argument('--doses', nargs='*', default=['control', '1 U', '2 U'])
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    table = mobility(args) if args.analysis == 'mobility' else nuclease(args)
    if args.out:
        table.to_csv(args.out, index=False)
    print(table.to_string(index=False))


if __name__ == '__main__':
    main()
