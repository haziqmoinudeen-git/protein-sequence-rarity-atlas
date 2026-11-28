# SPDX-License-Identifier: MIT
"""Build supplementary tables S9–S12 from frozen atlas outputs and reporting extracts."""
import argparse
import re
from datetime import datetime
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
import pandas as pd
from openpyxl.styles import Alignment, Font
from pandas.testing import assert_frame_equal

ROOT = Path(__file__).resolve().parents[1]
SUP = Path('manuscript_final/supplementary')
DATA = Path('data/discussion')
THRESHOLDS = ['primary', 'q10', 'q25', 'q50', 'q75']
CUTS = (5, 10, 20, 50)
GFP = 'GFP_AEQVI_Sarkisyan_2016'
GB1 = 'SPG1_STRSG_Olson_2014'
UB = 'RL40A_YEAST_Roscoe_2014'
TEM = 'BLAT_ECOLX_Deng_2012'
RBD = 'SPIKE_SARS2_Starr_2020_binding'
DOMAINS = {
    'HECD1_HUMAN_Tsuboyama_2023_3DKM': 35.57,
    'CSN4_MOUSE_Tsuboyama_2023_1UFM': 27.05,
    'FECA_ECOLI_Tsuboyama_2023_2D1U': 25.86,
    'CATR_CHLRE_Tsuboyama_2023_2AMI': 17.07,
    'CBPA2_HUMAN_Tsuboyama_2023_1O6X': 14.04,
}


def read(path, index=None):
    file = ROOT / path
    if not file.is_file():
        raise FileNotFoundError(f'Required frozen supplementary input is missing: {path}')
    result = pd.read_csv(file, float_precision='round_trip')
    return result.set_index(index, verify_integrity=True) if index else result


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, message):
    require(np.allclose(a, b, rtol=1e-10, atol=1e-10), message)


def regional(atlas, assays, meta):
    output = atlas.loc[atlas.assay_type.isin(['Binding', 'Stability'])].index
    fields = ['assay_id', 'assay_type', 'threshold_label', 'R_region', 'R_full', 'R_per_residue']
    t = read(Path('data/processed/threshold_sensitivity.csv')).rename(columns={'assay_category': 'assay_type'})
    t = t.loc[t.assay_id.isin(output), fields].set_index(
        ['assay_id', 'threshold_label'], verify_integrity=True).reset_index()
    require(len(t) == 76 * len(THRESHOLDS), 'Expected five thresholds across 76 representatives')
    context = ['protein_name', 'uniprot_id', 'experimental_phenotype', 'region_start',
               'region_end', 'length_region', 'length_full', 'n_positions_region',
               'single_position_coverage_region', 'substitution_coverage_region',
               'first_author', 'year', 'title']
    t = t.merge(assays[context], on='assay_id', validate='many_to_one')
    t = t.merge(meta[['uniprot_accession', 'publication_doi', 'binding_construct']],
                on='assay_id', validate='many_to_one')
    t['is_tsuboyama_2023'] = t.first_author.eq('Tsuboyama') & t.year.eq(2023)
    t['is_72_residue_example'] = t.assay_id.isin(DOMAINS)
    t['R_80'] = 80 * t.R_per_residue
    primary = t[t.threshold_label.eq('primary')].set_index('assay_id')
    require(primary.assay_type.value_counts().to_dict() == {'Stability': 66, 'Binding': 10},
            'Representative category counts changed')
    require(primary.is_tsuboyama_2023.sum() == 64, 'Tsuboyama representative count changed')
    close(primary.R_full, atlas.loc[primary.index, 'R_full'], 'Primary full rarity mismatch')
    close(t.R_per_residue, t.R_full / t.length_full, 'R/L denominator mismatch')
    for ident in DOMAINS:
        row = primary.loc[ident]
        require(row.length_region == row.n_positions_region == 72
                and row.single_position_coverage_region == 1,
                f'Expected complete positional coverage of 72 residues for {ident}')
    metrics = ['R_region', 'R_full', 'R_per_residue', 'R_80']
    stats = t.melt(id_vars=['assay_type', 'threshold_label'], value_vars=metrics,
                   var_name='metric', value_name='value')
    summary = stats.groupby(['assay_type', 'threshold_label', 'metric']).value.agg(
        n='count', minimum='min', q25=lambda x: x.quantile(.25), median='median',
        q75=lambda x: x.quantile(.75), maximum='max').reset_index()
    summary['IQR'] = summary.q75 - summary.q25
    return t, summary


def paired(atlas, assays, meta):
    p = read(DATA / 'paired_overlap.csv')
    require(len(p) == 34 and not p.duplicated(['assay_a', 'assay_b']).any(),
            'Expected 34 distinct frozen comparisons')
    fields = ['uniprot_id', 'protein_name', 'assay_type', 'sequence_hash', 'selection_assay',
              'raw_phenotype', 'raw_directionality', 'metadata_region', 'region_start',
              'region_end', 'length_region', 'length_full', 'n_positions_region',
              'single_position_coverage_region', 'substitution_coverage_region',
              'functional_threshold', 'threshold_method', 'R_full', 'R_per_residue',
              'R_region', *THRESHOLDS[1:]]
    lookup = assays[fields].join(meta[['uniprot_accession', 'discussion_assay_description']],
                                 validate='one_to_one')
    for side in ('a', 'b'):
        p = p.merge(lookup.add_prefix(side + '_'), left_on=f'assay_{side}', right_index=True,
                    how='left', validate='many_to_one')
        p[f'{side}_representative'] = p[f'assay_{side}'].isin(atlas.index)
    require(p.a_uniprot_id.notna().all() and p.a_uniprot_id.eq(p.b_uniprot_id).all()
            and p.a_sequence_hash.eq(p.b_sequence_hash).all(),
            'A frozen pair no longer matches on UniProt key and exact sequence hash')
    p['uniprot_accession'] = p.a_uniprot_accession.combine_first(p.b_uniprot_accession)
    p['same_region_bounds'] = (p.a_region_start.eq(p.b_region_start)
                               & p.a_region_end.eq(p.b_region_end))
    p['shared_fraction_of_a'] = p.shared_positions / p.a_n_positions_region
    p['shared_fraction_of_b'] = p.shared_positions / p.b_n_positions_region
    for side in ('a', 'b'):
        known = p.shared_positions.notna()
        close(p.loc[known, 'shared_positions'] + p.loc[known, 'positions_only_' + side],
              p.loc[known, side + '_n_positions_region'], 'Shared position counts do not reconcile')
    for metric in ['R_full', 'R_per_residue', 'R_region', *THRESHOLDS[1:]]:
        p[f'delta_b_minus_a_{metric}'] = p['b_' + metric] - p['a_' + metric]
    cells = ['paired_a1_b1', 'paired_a1_b0', 'paired_a0_b1', 'paired_a0_b0']
    p['shared_substitutions'] = p[cells].sum(axis=1, min_count=4)
    p['discordant_substitutions'] = p.paired_a1_b0 + p.paired_a0_b1
    p['discordant_fraction'] = p.discordant_substitutions / p.shared_substitutions.where(
        p.shared_substitutions.gt(0))
    p['comparability'] = np.where(
        p.same_region_bounds, 'Identical reference and scan bounds. Hosts, assays and labels may differ.',
        'Identical reference, different scan bounds. Regional contrasts include coverage differences.')
    p.loc[p.shared_positions.isna(), 'comparability'] += ' Assay-level comparison only.'
    p.loc[p.shared_positions.eq(0), 'comparability'] += ' No shared measured positions.'
    p.loc[p.assay_a.str.contains('Giacomelli'), 'comparability'] += (
        ' Nutlin null screen measures loss of function, whereas Nutlin WT permits dominant-negative '
        'effects. The etoposide null screen probes a different directional selection.')
    return p


def positional(atlas, assays):
    inputs = read(DATA / 'position_rank_inputs.csv', 'assay_id')
    require(set(inputs.index) == set(assays.index), 'Position summaries must cover all 207 assays')
    summary = inputs[['n_observed', 'sum_observed_R']].copy()
    total = summary.sum_observed_R.where(summary.sum_observed_R.gt(0))
    for k in CUTS:
        fraction = (summary.n_observed * k % 100) / 100
        summary[f'top_{k}_pct_contribution_pct'] = 100 * (
            inputs[f'whole_sum_{k}'] + fraction * inputs[f'boundary_R_{k}']) / total
    summary = summary.join(assays[['uniprot_id', 'protein_name', 'R_region']])
    summary['is_representative'] = summary.index.isin(atlas.index)
    old = read(SUP / 'S7_Position_data.csv')
    gb = read(DATA / 'gb1_positions.csv')
    profiles = pd.concat([old, gb], ignore_index=True).sort_values(
        ['assay_id', 'R_position', 'position'], ascending=[True, False, True])
    require(not profiles.duplicated(['assay_id', 'position']).any(),
            'Duplicate assay position in focal profiles')
    groups = profiles.groupby('assay_id')
    for ident, g in groups:
        v = g.R_position.to_numpy()
        close([len(v), v.sum()], summary.loc[ident, ['n_observed', 'sum_observed_R']].astype(float),
              f'Position totals differ for {ident}')
        for k in CUTS:
            value = 100 * np.interp(len(v) * k / 100, np.arange(len(v)+1),
                                    np.r_[0, v.cumsum()]) / v.sum()
            close(value, summary.loc[ident, f'top_{k}_pct_contribution_pct'],
                  f'Rank interpolation differs for {ident} at {k}%')
    require(len(gb) == 55 and ''.join(gb.sort_values('position').reference_aa)
            == 'QYKLILNGKTLKGETTTEAVDAATAEKVFKQYANDNGVDGEWTYDDATKTFTVTE',
            'GB1 scan no longer aligns to positions 228–282 of the reference')
    gb = profiles[profiles.assay_id.eq(GB1)].copy().drop(columns='example')
    gb['scan_position'] = gb.position - assays.loc[GB1, 'region_start'] + 1
    gb['rarity_rank'] = np.arange(1, len(gb) + 1)
    gb['cumulative_measured_rarity_pct'] = 100 * gb.R_position.cumsum() / gb.R_position.sum()
    landmarks = {GFP: {66: 'Y', 67: 'G', 96: 'R'},
                 UB: {75: 'G', 76: 'G', 72: 'R', 44: 'I', 70: 'V'}}
    for ident, sites in landmarks.items():
        observed = profiles[profiles.assay_id.eq(ident)].set_index('position').reference_aa
        require(observed.loc[list(sites)].to_dict() == sites, f'Focal residue identity mismatch: {ident}')
    return summary.reset_index(), gb, profiles


def observed_gfp_doubles(archive_path):
    """Return source doubles and the subset with both constituent labels."""
    member = f'DMS_ProteinGym_substitutions/{GFP}.csv'
    with ZipFile(archive_path) as archive, archive.open(member) as handle:
        gfp = pd.read_csv(handle, usecols=['mutant', 'DMS_score_bin'])
    singles = gfp.loc[~gfp.mutant.str.contains(':')].set_index('mutant', verify_integrity=True)
    doubles = gfp.loc[gfp.mutant.str.count(':').eq(1)].copy()
    for i in (1, 2):
        doubles[f'single_{i}'] = doubles.mutant.str.split(':').str[i-1].map(singles.DMS_score_bin)
    matched = doubles.dropna().astype({'single_1': int, 'single_2': int})
    matched['passing_singles'] = matched.single_1 + matched.single_2
    return len(doubles), matched


def gfp_discordant_examples(archive_path):
    """Recover the original observed-classification extract locally."""
    _, matched = observed_gfp_doubles(archive_path)
    return matched.loc[matched.passing_singles.eq(2) != matched.DMS_score_bin.eq(1),
                       ['mutant','single_1','single_2','DMS_score_bin']].reset_index(drop=True)


def multi(assays, gfp_archive):
    assay = read(DATA / 'validation_multimutant.csv', 'assay_id')
    depth = read(DATA / 'validation_multimutant_by_depth.csv')
    pooled = read(DATA / 'validation_multimutant_calibration.csv', 'depth')
    expected = assays.query('n_multiple_mutants >= 100 and max_depth >= 2').index
    require(set(assay.index) == set(expected) and len(assay) == 67,
            'Validation assay keys differ from the frozen eligibility screen')
    require(not depth.duplicated(['assay_id', 'depth']).any(), 'Duplicate validation depth')
    depth['n_functional'] = (depth.n * depth.observed).round().astype(int)
    close(depth.n_functional, depth.n * depth.observed, 'Depth pass counts do not reconcile')
    depth['predicted_pass_sum'] = depth.n * depth.mean_predicted
    for table, keys, baseline in [(depth, 'assay_id', assay), (depth, 'depth', pooled)]:
        grouped = table.groupby(keys).agg(n=('n', 'sum'), passed=('n_functional', 'sum'),
                                         predicted=('predicted_pass_sum', 'sum')).loc[baseline.index]
        close(grouped.n, baseline['n' if keys == 'assay_id' else 'n_variants'],
              'Validation denominators do not reconcile')
        close(grouped.passed / grouped.n, baseline.observed, 'Observed rates do not reconcile')
        close(grouped.predicted / grouped.n, baseline.mean_predicted, 'Predicted rates do not reconcile')
    close(assay.n_functional / assay.n, assay.observed, 'Assay pass counts do not reconcile')
    aggregate = pd.DataFrame([
        dict(scope='GFP', n_assays=1, n_variants=assay.loc[GFP, 'n'],
             observed=assay.loc[GFP, 'observed'], mean_predicted=assay.loc[GFP, 'mean_predicted']),
        dict(scope='Pooled', n_assays=len(assay), n_variants=assay.n.sum(),
             observed=assay.n_functional.sum()/assay.n.sum(),
             mean_predicted=np.average(assay.mean_predicted, weights=assay.n))])
    for frame in (assay, depth, pooled, aggregate):
        frame['absolute_gap_pp'] = 100 * (frame.observed - frame.mean_predicted).abs()
    counts = read(DATA / 'gfp_double_counts.csv')
    variants = gfp_discordant_examples(gfp_archive)
    require(len(counts) == 6 and not counts.duplicated(['passing_singles', 'DMS_score_bin']).any(),
            'Expected six GFP joint classification cells')
    variants['passing_singles'] = variants.single_1 + variants.single_2
    vd = variants.groupby(['passing_singles', 'DMS_score_bin']).size()
    ct = counts.set_index(['passing_singles', 'DMS_score_bin']).n
    for key in ((0, 1), (1, 1), (2, 0)):
        require(vd.get(key, 0) == ct.loc[key], f'GFP IDs do not reproduce cell {key}')
    require(len(variants) == ct.loc[0, 1]+ct.loc[1, 1]+ct.loc[2, 0],
            'GFP discordant identifier total mismatch')
    counts['all_depth_two_n'] = depth.loc[depth.assay_id.eq(GFP) & depth.depth.eq(2), 'n'].item()
    counts['matched_double_n'] = counts.n.sum()
    return assay.reset_index(), depth.drop(columns='predicted_pass_sum'), pooled.reset_index(), aggregate, counts, variants


def check_local_archives(pairs, profiles, counts, variants):
    """Cross-check reporting extracts against the optional original archives."""
    metadata = read(Path('DMS_substitutions.txt'), 'DMS_id')
    for ident, group in profiles.groupby('assay_id'):
        sequence = metadata.loc[ident, 'target_seq']
        require(all(sequence[r.position - 1] == r.reference_aa for r in group.itertuples()),
                f'Frozen target sequence does not match focal profile {ident}')
    positions = read(Path('outputs/tables/position_tolerance.csv'))
    sites = {i: set(g.position) for i, g in positions[positions.in_region].groupby('assay_id')}

    def labels(ident, positions):
        with np.load(ROOT / 'outputs/checkpoints/parsed' / f'{ident}.npz') as parsed:
            frame = pd.DataFrame(dict(position=parsed['single_pos'] + 1, alt=parsed['single_alt'],
                                     label=parsed['single_y']))
        return frame[frame.position.isin(positions) & frame.label.isin([0, 1])]

    for pair in pairs.itertuples():
        if pd.isna(pair.shared_positions):
            continue
        overlap = sites[pair.assay_a] & sites[pair.assay_b]
        require(len(overlap) == pair.shared_positions, f'Archived overlap differs for {pair.assay_a}')
        a, b = (labels(ident, overlap)
                for ident in (pair.assay_a, pair.assay_b))
        merged = a.merge(b, on=['position', 'alt'], suffixes=('_a', '_b'), validate='one_to_one')
        for x, y in ((1, 1), (1, 0), (0, 1), (0, 0)):
            got = ((merged.label_a == x) & (merged.label_b == y)).sum()
            require(got == getattr(pair, f'paired_a{x}_b{y}'),
                    f'Archived labels differ for {pair.assay_a} and {pair.assay_b}')
    n, matched = observed_gfp_doubles(ROOT / 'DMS_ProteinGym_substitutions.zip')
    require(n == counts.all_depth_two_n.iloc[0], 'GFP raw doubles count differs')
    grouped = matched.groupby(['passing_singles', 'DMS_score_bin']).size()
    expected = counts.set_index(['passing_singles', 'DMS_score_bin']).n
    close(grouped.reindex(expected.index, fill_value=0), expected, 'GFP raw contingency differs')
    discordant = matched.loc[matched.passing_singles.eq(2) != matched.DMS_score_bin.eq(1)]
    assert_frame_equal(discordant[variants.columns].reset_index(drop=True), variants,
                       check_dtype=False)
    print('Optional raw check: focal numbering, paired substitution labels and GFP doubles verified')


def write_workbook(file, sheets):
    """Normalise ZIP and core timestamps so identical inputs give identical files."""
    memory = BytesIO()
    fixed = datetime(2000, 1, 1)
    with pd.ExcelWriter(memory, engine='openpyxl') as writer:
        writer.book.properties.created = fixed
        writer.book.properties.modified = fixed
        for name, frame in sheets.items():
            frame.to_excel(writer, sheet_name=name, index=False)
            sheet = writer.sheets[name]
            sheet.freeze_panes = 'B2'
            sheet.auto_filter.ref = sheet.dimensions
            for cell, column in zip(sheet[1], frame.columns):
                cell.font = Font(bold=True, color='17365D')
                cell.alignment = Alignment(wrap_text=True, vertical='center')
                sheet.column_dimensions[cell.column_letter].width = min(
                    42, max(14, len(column)+2))
            sheet.row_dimensions[1].height = 34
    with ZipFile(memory) as source, ZipFile(file, 'w') as out:
        for name in source.namelist():
            contents = source.read(name)
            if name == 'docProps/core.xml':
                contents = re.sub(rb'(<dcterms:modified[^>]*>)[^<]+', rb'\g<1>2000-01-01T00:00:00Z', contents)
            out.writestr(ZipInfo(name, (2000, 1, 1, 0, 0, 0)), contents, compress_type=ZIP_DEFLATED)


def export(out, base, sheets):
    for name, frame in sheets.items():
        frame.to_csv(out / f'{base}_{name}.csv', index=False, lineterminator='\n')
    file = out / f'{base}.xlsx'
    write_workbook(file, sheets)
    for name in sheets:
        csv = pd.read_csv(out / f'{base}_{name}.csv', float_precision='round_trip')
        xlsx = pd.read_excel(file, sheet_name=name)
        assert_frame_equal(csv, xlsx, check_dtype=False, rtol=1e-12, atol=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT / SUP,
                        help='Write generated tables to this directory')
    parser.add_argument('--verify-local-archives', action='store_true',
                        help='Cross-check extracts against local raw and parsed archives')
    parser.add_argument('--gfp-archive', type=Path, required=True,
                        help='Verified frozen ProteinGym substitution ZIP.')
    args = parser.parse_args()
    atlas = read(SUP / 'S1_Protein_atlas.csv', 'assay_id')
    assays = read(SUP / 'S2_Eligible_assays.csv', 'assay_id')
    meta = read(DATA / 'assay_metadata.csv', 'assay_id')
    require(len(atlas) == atlas.uniprot_id.nunique() == 179 and len(assays) == 207
            and atlas.index.isin(assays.index).all(), 'Frozen atlas counts or keys changed')
    region, summary = regional(atlas, assays, meta)
    pairs = paired(atlas, assays, meta)
    concentration, gb, profiles = positional(atlas, assays)
    focal = profiles[~profiles.assay_id.eq(GB1)].copy()
    focal['scan_position'] = focal.position - focal.assay_id.map(assays.region_start) + 1
    focal['rarity_rank'] = focal.groupby('assay_id').cumcount() + 1
    focal['cumulative_measured_rarity_pct'] = (
        100 * focal.groupby('assay_id').R_position.cumsum()
        / focal.groupby('assay_id').R_position.transform('sum'))
    focal = focal[['assay_id', 'position', 'scan_position', 'rarity_rank',
                   'cumulative_measured_rarity_pct']]
    validation, depth, calibration, aggregate, counts, variants = multi(assays, args.gfp_archive)
    if args.verify_local_archives:
        check_local_archives(pairs, profiles, counts, variants)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    export(out, 'S9_Regional_rarity', {'assays': region, 'summary': summary})
    export(out, 'S10_Paired_phenotypes', {'comparisons': pairs})
    export(out, 'S11_Positional_rarity', {'concentration': concentration, 'GB1_positions': gb,
                                         'S7_row_index': focal})
    export(out, 'S12_Multimutant_validation', {
        'assays': validation, 'depth': depth, 'pooled_depth': calibration, 'aggregate': aggregate,
        'GFP_double_counts': counts, 'GFP_discordant_variants': variants})
    print('Generated S9–S12: 12 CSV components and four XLSX workbooks.')


if __name__ == '__main__':
    main()
