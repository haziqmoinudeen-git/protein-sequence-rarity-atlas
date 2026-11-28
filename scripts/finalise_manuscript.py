# SPDX-License-Identifier: MIT
"""Reproduce manuscript statistics and tables from the finished ProteinGym atlas."""
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import platform

import matplotlib
import numpy as np
import openpyxl
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd
import PIL
import scipy
from scipy import stats
from scipy.special import gammaln, logsumexp
from scipy.stats.contingency import odds_ratio

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript_final'
SOURCE = ROOT / 'outputs/tables'
CATS = ['Activity', 'Binding', 'Stability', 'Expression', 'Fitness']
LEVELS = ['q10', 'q25', 'primary', 'q50', 'q75']
SEED = 20261111
BOOT = 10_000
REFERENCE = 77
PROFILES = {
    'BLAT_ECOLX_Deng_2012': 'TEM β-lactamase',
    'GFP_AEQVI_Sarkisyan_2016': 'GFP',
    'RL40A_YEAST_Roscoe_2014': 'Ubiquitin',
}
INPUTS = set()


def load(name):
    path = SOURCE / (name + '.csv')
    INPUTS.add(path)
    return pd.read_csv(path)


def export(frame, path):
    frame.to_csv(OUT / (path + '.csv'), index=False)


def workbook(path, sheets):
    with pd.ExcelWriter(OUT / (path + '.xlsx'), engine='openpyxl') as writer:
        for name, frame in sheets.items():
            frame.to_excel(writer, sheet_name=name, index=False)
            ws = writer.sheets[name]
            ws.freeze_panes = 'A2'
            ws.auto_filter.ref = ws.dimensions
            for column in ws.columns:
                header = column[0]
                header.font = Font(bold=True, color='FFFFFF')
                header.fill = PatternFill('solid', fgColor='30363B')
                width = len(header.value) + 2
                for cell in column[1:]:
                    if cell.data_type == 'f':
                        cell.data_type = 's'
                    if isinstance(cell.value, float):
                        cell.number_format = ('0.000000E+00' if 'p_value' in header.value
                                              or (0 < abs(cell.value) < 0.001)
                                              else '0.000000')
                    width = max(width, len(str(cell.value or '')) + 2
                                if isinstance(cell.value, str) else 16)
                ws.column_dimensions[get_column_letter(header.column)].width = min(width, 70)
                if width > 70:
                    for cell in column[1:]:
                        cell.alignment = openpyxl.styles.Alignment(wrap_text=True, vertical='top')
                        ws.row_dimensions[cell.row].height = max(
                            ws.row_dimensions[cell.row].height or 15,
                            15 * (1 + len(str(cell.value or '')) // 60))


def percentile_ci(draws):
    return np.quantile(draws, [.025, .975])


def median_ci(values):
    v = np.asarray(values, dtype=float)
    draws = np.random.default_rng(SEED).choice(v, (BOOT, len(v)), replace=True)
    return percentile_ci(np.median(draws, axis=1))


def describe(values):
    v = np.asarray(values, dtype=float)
    q10, q25, median, q75, q90 = np.quantile(v, [.1, .25, .5, .75, .9])
    lo, hi = median_ci(v)
    return dict(n=len(v), median_R=median, mean_R=np.mean(v), sd_R=np.std(v),
                q10_R=q10, q25_R=q25, q75_R=q75, q90_R=q90, IQR_R=q75-q25,
                median_ci_lower=lo, median_ci_upper=hi)


def threshold_counts(values):
    n = len(values)
    k = int(np.sum(values >= REFERENCE))
    interval = stats.binomtest(k, n).proportion_ci(method='wilson')
    return dict(n_ge_77=k, denominator=n, pct_ge_77=100*k/n,
                wilson_lower=100*interval.low, wilson_upper=100*interval.high)


def holm(frame):
    p = frame.p_value.to_numpy()
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return frame.assign(p_value_holm=adjusted)


def rank_ci(x, y):
    index = np.random.default_rng(SEED).integers(0, len(x), size=(BOOT, len(x)))
    rx = stats.rankdata(np.asarray(x)[index], axis=1)
    ry = stats.rankdata(np.asarray(y)[index], axis=1)
    rx -= rx.mean(axis=1, keepdims=True)
    ry -= ry.mean(axis=1, keepdims=True)
    denominator = np.sqrt((rx**2).sum(axis=1) * (ry**2).sum(axis=1))
    valid = denominator > 0
    lo, hi = percentile_ci((rx[valid] * ry[valid]).sum(axis=1) / denominator[valid])
    return lo, hi, int(valid.sum())


def table_data():
    proteins = load('rarity_exponents_protein_level')
    thresholds = load('threshold_rarity_per_protein')
    atlas = proteins.merge(thresholds, on='uniprot_id', validate='one_to_one')
    np.testing.assert_allclose(atlas.primary, atlas.R_full)
    np.testing.assert_allclose(atlas.R_per_residue, atlas.R_full / atlas.length_full)
    atlas['R_ge_77'] = atlas.R_full.ge(REFERENCE)

    inventory = load('dataset_inventory').query("dataset == 'substitutions'")
    eligible = inventory[inventory.eligibility_tier.isin(['A', 'B', 'C'])].copy()
    deng_title = eligible.assay_id.eq('BLAT_ECOLX_Deng_2012')
    eligible.loc[deng_title, 'title'] = eligible.loc[deng_title, 'title'].str.replace(
        'Œ≤-Lactamase', 'β-Lactamase', regex=False)
    estimates = load('rarity_exponents_assay_level').query("rarity_model == 'product'")
    threshold_long = load('threshold_sensitivity')
    wide = threshold_long.pivot(index='assay_id', columns='threshold_label', values='R_full')
    assays = eligible.drop(columns=['sequence']).merge(
        estimates[['assay_id', *estimates.columns.difference(eligible.columns)]],
        on='assay_id', validate='one_to_one').merge(wide, on='assay_id', validate='one_to_one')
    assert set(assays.assay_id) == set(eligible.assay_id) == set(estimates.assay_id)
    assert len(atlas) == len(set(atlas.protein_id)) == 179
    assert len(assays) == 207
    ordered = assays.assign(tier_rank=assays.eligibility_tier.map(dict(A=1, B=2, C=3)))
    ordered = ordered.sort_values(
        ['tier_rank', 'position_coverage_region', 'substitution_coverage_region', 'n_variants', 'assay_id'],
        ascending=[True, False, False, False, True])
    rank = ordered.groupby('uniprot_id').cumcount().add(1)
    assays['representative_rank'] = rank.reindex(assays.index)
    assays['is_selected_representative'] = assays.representative_rank.eq(1)
    selection = assays[assays.is_selected_representative].set_index('uniprot_id')
    matched = selection.loc[atlas.uniprot_id]
    assert np.array_equal(matched.assay_id, atlas.assay_id)
    assert np.array_equal(matched.assay_category, atlas.assay_type)
    np.testing.assert_allclose(matched[LEVELS], atlas[LEVELS])
    atlas = atlas.merge(assays[['assay_id', 'first_author', 'year', 'title', 'sequence_hash',
                                'experimental_phenotype', 'taxon', 'region_start', 'region_end']],
                        on='assay_id', validate='one_to_one')
    return atlas, assays, inventory, wide


def category_tests(groups):
    kw = stats.kruskal(*(groups[c].R_full for c in CATS))
    omnibus = pd.DataFrame([dict(test='Kruskal–Wallis', n=sum(map(len, groups.values())),
                                 statistic=kw.statistic, df=4, p_value=kw.pvalue,
                                 epsilon_squared=(kw.statistic-4)/(sum(map(len, groups.values()))-5))])
    pairs = []
    proportions = []
    observed = np.array([[g.R_ge_77.sum(), (~g.R_ge_77).sum()] for g in groups.values()])
    chi = stats.chi2_contingency(observed, correction=False)
    smallest = chi.expected_freq.min()
    enumerated_tables = 0
    p = chi.pvalue
    method = 'Pearson chi-square'
    if smallest < 5:
        totals = observed.sum(axis=1)
        successes = observed[:, 0].sum()
        first = np.array(list(product(*(range(n+1) for n in totals[:-1]))))
        last = successes - first.sum(axis=1)
        valid = (last >= 0) & (last <= totals[-1])
        counts = np.column_stack([first[valid], last[valid]])
        enumerated_tables = len(counts)
        tables = np.stack([counts, totals - counts], axis=2)
        statistic = (((tables - chi.expected_freq)**2) / chi.expected_freq).sum(axis=(1, 2))
        tail = counts[statistic >= chi.statistic - 1e-12]
        log_weights = (gammaln(totals+1) - gammaln(tail+1) - gammaln(totals-tail+1)).sum(axis=1)
        n = totals.sum()
        normalizer = gammaln(n+1) - gammaln(successes+1) - gammaln(n-successes+1)
        p = np.exp(logsumexp(log_weights)-normalizer)
        method = 'Exact fixed-margin Pearson chi-square'
    for a, b in combinations(CATS, 2):
        g, h = groups[a], groups[b]
        x, y = g.R_full, h.R_full
        mw_method = 'exact' if pd.concat([x, y]).is_unique else 'asymptotic'
        u = stats.mannwhitneyu(x, y, alternative='two-sided', method=mw_method)
        common = dict(category_a=a, category_b=b, n_a=len(g), n_b=len(h))
        pairs.append(dict(**common, test='Mann–Whitney U', method=mw_method,
                          statistic=u.statistic, p_value=u.pvalue,
                          cliffs_delta=2*u.statistic/(len(x)*len(y))-1))
        cells = observed[[CATS.index(a), CATS.index(b)]]
        fisher = stats.fisher_exact(cells, alternative='two-sided')
        odds = odds_ratio(cells, kind='conditional')
        ci = odds.confidence_interval()
        proportions.append(dict(**common, test='Fisher exact', n_ge_77_a=cells[0, 0],
                                n_ge_77_b=cells[1, 0], odds_ratio_conditional=odds.statistic,
                                odds_ci_lower=ci.low, odds_ci_upper=ci.high,
                                p_value=fisher.pvalue))
    overall = dict(test=method, n=observed.sum(), statistic=chi.statistic, df=chi.dof,
                   min_expected=smallest, enumerated_tables=enumerated_tables, p_value=p,
                   cramers_v=np.sqrt(chi.statistic / observed.sum()))
    return omnibus, holm(pd.DataFrame(pairs)), pd.concat(
        [pd.DataFrame([overall]), holm(pd.DataFrame(proportions))], ignore_index=True)


def sensitivity(groups):
    summaries, paired, changes = [], [], []
    for category, frame in groups.items():
        for level in LEVELS:
            v = frame[level].dropna().to_numpy()
            summaries.append(dict(category=category, threshold=level, **describe(v),
                                  **threshold_counts(v)))
        for first, second in combinations(LEVELS, 2):
            differences = frame[[first, second]].dropna().eval(f'`{second}` - `{first}`')
            nonzero = differences[differences != 0]
            method = 'exact' if len(nonzero) <= 50 and nonzero.abs().is_unique else 'approx'
            test = (stats.wilcoxon(nonzero, alternative='two-sided', method=method)
                    if len(nonzero) else None)
            summary = describe(differences)
            summary['median_delta_R'] = summary.pop('median_R')
            summary.update(category=category, threshold_a=first, threshold_b=second,
                           n_nonzero=len(nonzero), method=method if test else 'all zero',
                           statistic=test.statistic if test else 0,
                           p_value=test.pvalue if test else 1.0)
            paired.append(summary)
            if (first, second) == ('q10', 'q75'):
                changes.append(summary)
    pairs = pd.DataFrame(paired)
    return (pd.DataFrame(summaries),
            pd.concat([holm(g) for _, g in pairs.groupby('category', sort=False)], ignore_index=True),
            pd.DataFrame(changes))


def positional():
    positions = load('position_tolerance')
    positions = positions.loc[positions.assay_id.isin(PROFILES) & positions.in_region].copy()
    positions.insert(0, 'example', positions.assay_id.map(PROFILES))
    positions = positions.sort_values(['assay_id', 'position'])
    summary = []
    for assay, name in PROFILES.items():
        v = np.sort(positions.loc[positions.assay_id.eq(assay), 'R_position'].to_numpy())
        n, total = len(v), v.sum()
        row = dict(example=name, assay_id=assay, n_observed=n, sum_observed_R=total,
                   median_position_R=np.median(v),
                   gini=2*np.dot(np.arange(1, n+1), v)/(n*total)-(n+1)/n)
        cumulative = np.r_[0, np.cumsum(v[::-1])] / total
        for pct in (10, 20, 50):
            row[f'top_{pct}_pct_contribution_pct'] = 100*np.interp(n*pct/100, np.arange(n+1), cumulative)
        summary.append(row)
    return positions, pd.DataFrame(summary)


def reconcile(overall, category, beta, correlations, inventory, assays):
    records = []

    def add(metric, reference, value, decimals, source, notes='', status=None):
        records.append(dict(metric=metric, reference_value=reference, recomputed_value=value,
                            difference=value-reference, status=status or (
                                'match' if round(value, decimals) == reference else 'discrepancy'),
                            source_file=f'outputs/tables/{source}.csv', notes=notes))

    p = 'rarity_exponents_protein_level'
    add('eligible_assays', 207, len(assays), 0, 'dataset_inventory', 'Substitution tiers A–C')
    add('measured_variants_all_substitution_assays_millions', 2.47, inventory.n_variants.sum()/1e6,
        2, 'dataset_inventory', f'Exact count {inventory.n_variants.sum():,} across {len(inventory)} assays')
    add('measured_variants_eligible_assays_millions', 2.47, assays.n_variants.sum()/1e6,
        2, 'dataset_inventory', f'Exact eligible count {assays.n_variants.sum():,}. The 10 tier D assays account for the remaining 164,049 measurements.',
        'discrepancy: reference covers full substitution inventory')
    for key, reference, decimals in [('n',179,0),('median_R',45.65,2),('q25_R',17.78,2),
                                      ('q75_R',149.66,2),('n_ge_77',79,0),('pct_ge_77',44.1,1)]:
        add('overall_'+key, reference, overall[key], decimals, p)
    for name, n, med, k in zip(CATS, [33,10,66,11,59], [103.9,113.9,17.3,58.7,141.8], [22,7,2,5,43]):
        row = category.set_index('category').loc[name]
        for label, reference, decimals in [('n', n, 0), ('median_R', med, 1), ('n_ge_77', k, 0)]:
            add(f'{name}_{label}', reference, row[label], decimals, p)
    for key, reference, decimals in [('n_assays',4,0),('R_min',106.3,1),('R_median',123.0,1),
                                      ('R_max',128.4,1),('projected_min',55.7,1),('projected_max',67.3,1)]:
        add('TEM_'+key, reference, beta[key], decimals, 'beta_lactamase_comparison')
    add('Axe_reference',77,REFERENCE,0,'beta_lactamase_comparison','Historical comparison benchmark')
    add('length_Spearman_rho',.896,correlations.iloc[0].rho,3,p)
    return pd.DataFrame(records)


def main():
    for directory in ['figures', 'tables', 'supplementary', 'statistics', 'methods', 'results', 'audit']:
        (OUT/directory).mkdir(parents=True, exist_ok=True)
    atlas, assays, inventory, wide = table_data()
    groups = {c: atlas[atlas.assay_type.eq(c)] for c in CATS}
    overall = dict(**describe(atlas.R_full), **threshold_counts(atlas.R_full))
    categories = []
    for c, g in groups.items():
        lo, hi = median_ci(g.R_per_residue)
        categories.append(dict(category=c, **describe(g.R_full), **threshold_counts(g.R_full),
                               atlas_denominator=len(atlas), pct_atlas=100*len(g)/len(atlas),
                               atlas_ge_77_denominator=overall['n_ge_77'],
                               pct_of_atlas_ge_77=100*g.R_ge_77.sum()/overall['n_ge_77'],
                               median_R_per_residue=g.R_per_residue.median(),
                               per_residue_ci_lower=lo, per_residue_ci_upper=hi))
    category = pd.DataFrame(categories)
    breakdown = pd.concat([category, pd.DataFrame([dict(category='Overall', **overall,
        atlas_denominator=len(atlas), pct_atlas=100, atlas_ge_77_denominator=overall['n_ge_77'],
        pct_of_atlas_ge_77=100)])], ignore_index=True)
    breakdown['n_below_77'] = breakdown.n - breakdown.n_ge_77
    breakdown = breakdown[['category','n_ge_77','n_below_77','denominator','pct_ge_77',
                           'wilson_lower','wilson_upper','atlas_denominator','pct_atlas',
                           'atlas_ge_77_denominator','pct_of_atlas_ge_77']]
    omnibus, pairwise, enrich = category_tests(groups)
    all_groups = {'Overall': atlas, **groups}
    threshold, paired, changes = sensitivity(all_groups)
    np.testing.assert_allclose(threshold.iloc[2][['median_ci_lower','median_ci_upper']].astype(float),
                               [overall['median_ci_lower'], overall['median_ci_upper']])
    correlations = []
    for c, g in all_groups.items():
        for outcome in ['R_full', 'R_per_residue']:
            data = g[['length_full', outcome]].dropna()
            x, y = data.length_full, data[outcome]
            test = stats.spearmanr(x, y, alternative='two-sided')
            lo, hi, valid = rank_ci(x, y)
            correlations.append(dict(category=c, outcome=outcome, n=len(x), rho=test.statistic,
                                     ci_lower=lo, ci_upper=hi, p_value=test.pvalue,
                                     valid_bootstrap_draws=valid))
    correlations = pd.DataFrame(correlations)
    beta = load('beta_lactamase_comparison').merge(wide.drop(columns='primary'), on='assay_id',
                                                  validate='one_to_one')
    beta = beta.merge(assays[['assay_id','first_author','year','title']], on='assay_id', validate='one_to_one')
    beta['study'] = beta.first_author.astype(str) + ' ' + beta.year.astype(str)
    beta['R_150_ci_lower'] = beta.R_ci_lower * 150 / beta.length_full
    beta['R_150_ci_upper'] = beta.R_ci_upper * 150 / beta.length_full
    beta = beta[['protein_name','uniprot_id','study','title','assay_id','assay_type','length_full',
                 'R_full','R_ci_lower','R_ci_upper','R_150_projection','R_150_ci_lower','R_150_ci_upper',
                 'q10','q25','q50','q75','percentile_full','percentile_150','is_primary_for_protein']]
    tem = beta[beta.uniprot_id.eq('BLAT_ECOLX')]
    summary = dict(n_assays=len(tem), n_proteins=tem.uniprot_id.nunique(),
                   R_min=tem.R_full.min(), R_median=tem.R_full.median(), R_max=tem.R_full.max(),
                   R_mean=tem.R_full.mean(), R_sd=tem.R_full.std(),
                   projected_min=tem.R_150_projection.min(), projected_max=tem.R_150_projection.max(),
                   projected_median=tem.R_150_projection.median(),
                   projected_mean=tem.R_150_projection.mean(), projected_sd=tem.R_150_projection.std())
    positions, concentration = positional()
    overall_frame = pd.DataFrame([overall])
    for name, frame in {
        'overall_distribution':overall_frame, 'category_omnibus':omnibus, 'category_pairwise':pairwise,
        'threshold_category_tests':enrich, 'length_correlations':correlations,
        'threshold_sensitivity':threshold, 'threshold_paired_comparisons':paired,
        'threshold_delta_summary':changes, 'positional_concentration':concentration,
        'TEM_assay_summary':pd.DataFrame([summary]),
    }.items():
        export(frame, 'statistics/'+name)
    for name, frame in [('Table_1_category_summary',category), ('Table_2_threshold_breakdown',breakdown),
                        ('Table_3_beta_lactamase',beta)]:
        path = 'tables/'+name
        export(frame, path)
        sheets = {'Data':frame}
        if name.startswith('Table_3'):
            sheets['TEM summary'] = pd.DataFrame([summary])
        workbook(path,sheets)
    sheets = {
        'S1 Protein atlas':atlas, 'S2 Eligible assays':assays, 'S3 Category summary':category,
        'S3 Threshold breakdown':breakdown, 'S4 Category omnibus':omnibus, 'S4 Category pairwise':pairwise,
        'S4 Threshold tests':enrich, 'S5 Sensitivity':threshold, 'S5 Paired comparisons':paired,
        'S5 Delta summary':changes, 'S6 Beta lactamase':beta, 'S6 TEM summary':pd.DataFrame([summary]),
        'S7 Position data':positions, 'S7 Concentration':concentration, 'S8 Length correlations':correlations,
    }
    for name, frame in sheets.items():
        export(frame, 'supplementary/'+name.replace(' ','_'))
    workbook('supplementary/Supplementary_Tables', sheets)
    audit = reconcile(overall, category, summary, correlations, inventory, assays)
    export(audit, 'audit/headline_number_reconciliation')
    assert category.n.sum() == overall['n'] == 179
    assert category.n_ge_77.sum() == overall['n_ge_77'] == 79
    for frame in [omnibus, pairwise, enrich, paired, correlations]:
        assert (frame.p_value > 0).all()
        if 'p_value_holm' in frame:
            assert (frame.p_value_holm.dropna() > 0).all()
    files = INPUTS | set((ROOT/'src').glob('*.py')) | set((ROOT/'scripts').glob('*.py'))
    files.update(ROOT/name for name in ['DMS_ProteinGym_substitutions.zip','DMS_ProteinGym_indels.zip',
                 'substitutions_raw_DMS.zip','DMS_substitutions.txt','DMS_indels.txt','run_analysis.py'])
    export(pd.DataFrame([dict(file=str(f.relative_to(ROOT)), sha256=sha256(f.read_bytes()).hexdigest(),
                              bytes=f.stat().st_size) for f in sorted(files) if f.is_file()]), 'audit/source_versions')
    versions = {'Python':platform.python_version(), 'NumPy':np.__version__, 'pandas':pd.__version__,
                'SciPy':scipy.__version__, 'openpyxl':openpyxl.__version__,
                'Matplotlib':matplotlib.__version__, 'Pillow':PIL.__version__}
    (OUT/'audit/software_versions.txt').write_text(''.join(f'{k} {v}\n' for k,v in versions.items()))
    print(f"{len(atlas)} proteins, {len(assays)} assays, {assays.n_variants.sum():,} eligible measurements")
    print(f"Median R {overall['median_R']:.2f}; R ≥ 77: {overall['n_ge_77']}/{overall['n']} ({overall['pct_ge_77']:.1f}%)")
    print(category[['category','median_R','n_ge_77','n','pct_ge_77']].to_string(index=False))
    print(f"Kruskal–Wallis H={omnibus.iloc[0].statistic:.4f}, p={omnibus.iloc[0].p_value:.6e}")
    print(f"Threshold omnibus χ²={enrich.iloc[0].statistic:.4f}, p={enrich.iloc[0].p_value:.6e}")
    print(correlations.iloc[:2].to_string(index=False))
    print(audit.loc[audit.status.ne('match'), ['metric','status','notes']].to_string(index=False))
    print(OUT)


if __name__ == '__main__':
    main()
