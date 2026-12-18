#!/usr/bin/env python3
"""Statistics of the in planta assay and of the qPCR quantification (Figures 7 and 8;
Supplementary Table S8).

Disease data (one row per plant: Plant, Treatment, Severity_7dpi ... Severity_28dpi):
  AUDPC          trapezoidal rule over the four severity scores (Shaner and Finney 1977);
  AUDPC test     Kruskal-Wallis across treatments, then Dunn with Holm adjustment, because the
                 scores are ordinal and the empty-vector group has zero variance;
  incidence      Fisher's exact test per assessment date, Holm-adjusted across the four dates;
  onset          time to first symptom by Kaplan-Meier, compared with the log-rank test, with
                 plants still asymptomatic at the last date treated as right-censored.

qPCR data (one row per sample: dpi, sample, group, Cq_mean, copies):
  limit of blank mean + 1.645 x SD of the log10 copies of the empty-vector group, per time point;
  comparison     Welch's t-test on log10 copies between the two virus groups, Holm-adjusted across
                 time points, plus Welch's ANOVA and Levene's test for the three-group analysis.

Usage
-----
python infectivity_statistics.py --plants per_plant.csv --qpcr qPCR_perplant_tidy.csv \
       [--days 7 14 21 28] [--outdir out]

Requires numpy, pandas, scipy, statsmodels; scikit-posthocs for Dunn and lifelines for the
log-rank test (both optional: the script reports which tests it could run).
"""
import argparse, itertools, os
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


_trapezoid = getattr(np, 'trapezoid', None) or np.trapz   # numpy >= 2.0 renamed trapz


def audpc(scores, days):
    scores, days = np.asarray(scores, float), np.asarray(days, float)
    return float(_trapezoid(scores, days))


def disease_tests(plants, days, outdir):
    sev = [f'Severity_{d}dpi' for d in days]
    plants = plants.copy()
    plants['AUDPC'] = [audpc(r, days) for r in plants[sev].to_numpy()]
    groups = list(plants['Treatment'].unique())
    rows = []

    samples = [plants.loc[plants.Treatment == g, 'AUDPC'].values for g in groups]
    h, p = stats.kruskal(*samples)
    rows.append(dict(comparison='AUDPC, all treatments', test='Kruskal-Wallis',
                     statistic=f'H = {h:.3f}', df=len(groups) - 1, p_value=f'{p:.3g}'))
    try:
        import scikit_posthocs as sp
        dunn = sp.posthoc_dunn(plants, val_col='AUDPC', group_col='Treatment', p_adjust='holm')
        for a, b in itertools.combinations(groups, 2):
            rows.append(dict(comparison=f'AUDPC, {a} vs {b}', test='Dunn, Holm-adjusted',
                             statistic='', df='', p_value=f'{dunn.loc[a, b]:.3g}'))
    except ImportError:
        rows.append(dict(comparison='AUDPC, pairwise', test='Dunn (scikit-posthocs not installed)',
                         statistic='', df='', p_value='not run'))

    virus = [g for g in groups if g.lower() != 'pbi121'][:2]
    if len(virus) == 2:
        a = plants.loc[plants.Treatment == virus[0], 'AUDPC'].values
        b = plants.loc[plants.Treatment == virus[1], 'AUDPC'].values
        u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
        rows.append(dict(comparison=f'AUDPC, {virus[0]} vs {virus[1]}', test='Mann-Whitney U',
                         statistic=f'U = {u:.0f}', df='', p_value=f'{p:.3g}'))
        raw = []
        for d in days:
            col = f'Severity_{d}dpi'
            table = [[int((plants.loc[plants.Treatment == g, col] > 0).sum()),
                      int((plants.loc[plants.Treatment == g, col] == 0).sum())] for g in virus]
            raw.append(stats.fisher_exact(table)[1])
        adj = multipletests(raw, method='holm')[1]
        for d, p0, p1 in zip(days, raw, adj):
            rows.append(dict(comparison=f'Incidence at {d} dpi, {virus[0]} vs {virus[1]}',
                             test="Fisher's exact, Holm-adjusted", statistic='', df='',
                             p_value=f'{p1:.3g} (raw {p0:.3g})'))
        try:
            from lifelines.statistics import logrank_test
            onset, observed = {}, {}
            for g in virus:
                sub = plants[plants.Treatment == g]
                times, events = [], []
                for _, r in sub.iterrows():
                    first = next((d for d in days if r[f'Severity_{d}dpi'] > 0), None)
                    times.append(first if first is not None else days[-1])
                    events.append(1 if first is not None else 0)
                onset[g], observed[g] = times, events
            res = logrank_test(onset[virus[0]], onset[virus[1]],
                               event_observed_A=observed[virus[0]], event_observed_B=observed[virus[1]])
            rows.append(dict(comparison=f'Time to first symptom, {virus[0]} vs {virus[1]}',
                             test='Log-rank', statistic=f'chi2 = {res.test_statistic:.3f}', df=1,
                             p_value=f'{res.p_value:.3g}'))
            medians = {g: float(np.median([t for t, e in zip(onset[g], observed[g]) if e])) for g in virus}
            rows.append(dict(comparison='Median time to first symptom (symptomatic plants)',
                             test='descriptive', statistic='; '.join(f'{g}: {v:.0f} dpi' for g, v in medians.items()),
                             df='', p_value=''))
        except ImportError:
            rows.append(dict(comparison='Time to first symptom', test='log-rank (lifelines not installed)',
                             statistic='', df='', p_value='not run'))

    tests = pd.DataFrame(rows)
    plants.to_csv(os.path.join(outdir, 'TableS8_per_plant.csv'), index=False)
    tests.to_csv(os.path.join(outdir, 'TableS8_disease_tests.csv'), index=False)
    return tests


def qpcr_tests(q, outdir):
    rows = []
    blank = [g for g in q.group.unique() if g.lower().startswith('pbi')]
    virus = [g for g in q.group.unique() if g not in blank]
    raw = []
    for dpi in sorted(q.dpi.unique()):
        sub = q[q.dpi == dpi]
        if blank:
            b = np.log10(sub.loc[sub.group == blank[0], 'copies'].values)
            lob = b.mean() + 1.645 * b.std(ddof=1)
            rows.append(dict(comparison=f'Limit of blank at {dpi} dpi', test='mean + 1.645 SD of log10 copies',
                             statistic=f'{10 ** lob:.2g} copies per reaction', p_value=''))
        if len(virus) == 2:
            a = np.log10(sub.loc[sub.group == virus[0], 'copies'].values)
            c = np.log10(sub.loc[sub.group == virus[1], 'copies'].values)
            t, p = stats.ttest_ind(a, c, equal_var=False)
            raw.append((dpi, t, p))
        levene = stats.levene(*[np.log10(sub.loc[sub.group == g, 'copies'].values) for g in sub.group.unique()])
        rows.append(dict(comparison=f'Homoscedasticity at {dpi} dpi', test="Levene",
                         statistic=f'W = {levene.statistic:.3f}', p_value=f'{levene.pvalue:.3g}'))
    if raw:
        adj = multipletests([p for _, _, p in raw], method='holm')[1]
        for (dpi, t, p0), p1 in zip(raw, adj):
            rows.append(dict(comparison=f'{virus[0]} vs {virus[1]} at {dpi} dpi',
                             test="Welch's t-test on log10 copies, Holm-adjusted",
                             statistic=f't = {t:.3f}', p_value=f'{p1:.3g} (raw {p0:.3g})'))
    summary = (q.assign(log10_copies=np.log10(q.copies))
                 .groupby(['dpi', 'group'])['log10_copies']
                 .agg(['count', 'mean', 'std'])
                 .assign(geometric_mean_copies=lambda d: 10 ** d['mean'])
                 .round(3).reset_index())
    tests = pd.DataFrame(rows)
    summary.to_csv(os.path.join(outdir, 'TableS8_qpcr_summary.csv'), index=False)
    tests.to_csv(os.path.join(outdir, 'TableS8_qpcr_tests.csv'), index=False)
    return tests


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--plants', default=None, help='per-plant severity table (CSV or XLSX)')
    ap.add_argument('--qpcr', default=None, help='per-sample qPCR table (CSV)')
    ap.add_argument('--days', type=int, nargs='*', default=[7, 14, 21, 28])
    ap.add_argument('--outdir', default='.')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.plants:
        plants = (pd.read_excel(args.plants) if args.plants.lower().endswith(('.xlsx', '.xls'))
                  else pd.read_csv(args.plants))
        print('Disease assay\n' + disease_tests(plants, args.days, args.outdir).to_string(index=False))
    if args.qpcr:
        print('\nqPCR\n' + qpcr_tests(pd.read_csv(args.qpcr), args.outdir).to_string(index=False))


if __name__ == '__main__':
    main()
