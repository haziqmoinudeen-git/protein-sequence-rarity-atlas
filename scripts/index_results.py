# SPDX-License-Identifier: MIT
"""Generate the machine-readable figure and result index."""
from finalise_manuscript import OUT, export
import pandas as pd


def read(path):
    return pd.read_csv(OUT/(path+'.csv'))


def main():
    overall = read('statistics/overall_distribution').iloc[0]
    cat = read('tables/Table_1_category_summary')
    thresholds = read('statistics/threshold_sensitivity').query("category == 'Overall'")
    paired = read('statistics/threshold_paired_comparisons')
    omnibus = read('statistics/category_omnibus').iloc[0]
    enrich = read('statistics/threshold_category_tests')
    pair = read('statistics/category_pairwise')
    beta = read('tables/Table_3_beta_lactamase')
    tem = read('statistics/TEM_assay_summary').iloc[0]
    length = read('statistics/length_correlations')
    pos = read('statistics/positional_concentration')
    audit = read('audit/headline_number_reconciliation').set_index('metric').recomputed_value
    assays = int(audit.eligible_assays)
    variants = round(audit.measured_variants_eligible_assays_millions*1e6)
    total_variants = round(audit.measured_variants_all_substitution_assays_millions*1e6)

    sections = ['Functional rarity across the ProteinGym atlas', 'Dependence on functional definitions',
                'Phenotype-specific differences in functional rarity', 'Independent beta-lactamase estimates',
                'Protein length and positional contributions']
    key_numbers(sections, (assays, variants, total_variants), overall, cat, thresholds, paired, omnibus,
                pair, enrich, beta, tem, length, pos)


def key_numbers(sections, scope, overall, cat, thresholds, paired, omnibus, pair, enrich, beta, tem, length, pos):
    rows = []

    def add(section, metric, value, unit, n, source, panel, low=None, high=None, p=None):
        rows.append(dict(result_id=f'R{section}.{len(rows)+1:03d}',section=sections[section-1],
                         metric=metric,value=value,unit=unit,sample_size=n,ci_lower=low,ci_upper=high,
                         p_value=p,source_table='../'+source+'.csv',figure_panel=panel))

    assays, variants, total = scope
    for metric,value,unit,n in [('eligible assays',assays,'assays',assays),
                                ('eligible measured variants',variants,'measurements',assays),
                                ('total measured variants',total,'measurements',217)]:
        add(1,metric,value,unit,n,'audit/headline_number_reconciliation','1a (atlas scope)')
    source = 'statistics/overall_distribution'
    for x in ['n','mean_R','sd_R','q10_R','q25_R','q75_R','q90_R','n_ge_77']:
        add(1,x,overall[x],'proteins' if x.startswith('n') else 'R',overall.n,source,
            '1c' if x=='n_ge_77' else '1a')
    add(1,'median R',overall.median_R,'R',overall.n,source,'1a',overall.median_ci_lower,overall.median_ci_upper)
    add(1,'R ≥ 77',overall.pct_ge_77,'%',overall.n,source,'1c',overall.wilson_lower,overall.wilson_upper)
    for _,x in thresholds.iterrows():
        source = 'statistics/threshold_sensitivity'
        add(2,x.threshold+' median R',x.median_R,'R',x.n,source,'2a',x.median_ci_lower,x.median_ci_upper)
        add(2,x.threshold+' R ≥ 77',x.pct_ge_77,'%',x.n,source,'2d',x.wilson_lower,x.wilson_upper)
    for _,x in paired.iterrows():
        add(2,f'{x.category} {x.threshold_b} minus {x.threshold_a} median change (Holm p)',
            x.median_delta_R,'R',x.n,'statistics/threshold_paired_comparisons',
            '2c' if (x.threshold_a,x.threshold_b)==('q10','q75') else '2a,b (paired data)',
            x.median_ci_lower,x.median_ci_upper,x.p_value_holm)
    for _,x in cat.iterrows():
        source = 'tables/Table_1_category_summary'
        add(3,x.category+' median R',x.median_R,'R',x.n,source,'3b',x.median_ci_lower,x.median_ci_upper)
        add(3,x.category+' R ≥ 77',x.pct_ge_77,'%',x.n,source,'1c',x.wilson_lower,x.wilson_upper)
        add(3,x.category+' count R ≥ 77',x.n_ge_77,'proteins',x.n,source,'1c')
        add(3,x.category+' median R/L',x.median_R_per_residue,'R/residue',x.n,source,'3c',
            x.per_residue_ci_lower,x.per_residue_ci_upper)
    for x,source,panel,metric in [(omnibus,'category_omnibus','3a,b','Kruskal–Wallis H'),
                                  (enrich.iloc[0],'threshold_category_tests','1c','Exact Pearson chi-square')]:
        add(3,metric,x.statistic,'test statistic',x.n,'statistics/'+source,panel,p=x.p_value)
    for _,x in pair.iterrows():
        y = enrich.query('category_a == @x.category_a and category_b == @x.category_b').iloc[0]
        name = f'{x.category_a} / {x.category_b}'
        add(3,name+' Cliff’s delta (Holm p)',x.cliffs_delta,'delta',x.n_a+x.n_b,
            'statistics/category_pairwise','3a,b (supporting)',p=x.p_value_holm)
        add(3,name+' odds ratio (Holm p)',y.odds_ratio_conditional,'ratio',x.n_a+x.n_b,
            'statistics/threshold_category_tests','1c (supporting)',y.odds_ci_lower,y.odds_ci_upper,y.p_value_holm)
    add(4,'Axe benchmark',77,'R',None,'audit/headline_number_reconciliation','4a,b,d')
    for metric,value in tem.items():
        add(4,'TEM '+metric,value,'assays' if metric=='n_assays' else ('proteins' if metric=='n_proteins' else 'R'),
            tem.n_assays,'statistics/TEM_assay_summary','4a')
    for _,x in beta.iterrows():
        source = 'tables/Table_3_beta_lactamase'
        add(4,x.assay_id+' full-length R',x.R_full,'R',1,source,'4a',x.R_ci_lower,x.R_ci_upper)
        add(4,x.assay_id+' R at 150 residues',x.R_150_projection,'R',1,source,'4a',x.R_150_ci_lower,x.R_150_ci_upper)
        for metric in ['percentile_full','percentile_150','q10','q25','q50','q75']:
            add(4,x.assay_id+' '+metric,x[metric],'percentile' if metric.startswith('percentile') else 'R',
                1,source,'4c' if metric.startswith('percentile') else '4b')
    for _,x in length.iterrows():
        add(5,f'{x.category} length versus {x.outcome}',x.rho,'Spearman rho',x.n,'statistics/length_correlations',
            '5a' if x.outcome=='R_full' else '5b',x.ci_lower,x.ci_upper,x.p_value)
    for _,x in pos.iterrows():
        for metric in pos.columns[2:]:
            unit = '%' if metric.endswith('_pct') else {'n_observed':'positions','gini':'index'}.get(metric,'R')
            add(5,f'{x.example} {metric}',x[metric],unit,x.n_observed,'statistics/positional_concentration',
                '5c' if metric in ['n_observed','sum_observed_R','median_position_R'] else '5d')
    export(pd.DataFrame(rows),'results/KEY_NUMBERS')


if __name__ == '__main__':
    main()
