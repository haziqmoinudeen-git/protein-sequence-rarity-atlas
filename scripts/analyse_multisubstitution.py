# SPDX-License-Identifier: MIT
"""Summarise archived primary-label multi-substitution predictions and constituent coverage."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]
SUP = ROOT / 'manuscript_final/supplementary'
FROZEN = ROOT / 'data/discussion'
GFP = 'GFP_AEQVI_Sarkisyan_2016'
CREILOV = 'PHOT_CHLRE_Chen_2023'
TOKEN = re.compile(r'^([A-Z])(\d+)([A-Z])$')
AA = 'ACDEFGHIKLMNPQRSTVWY'
MINIMUMS = (25, 100, 250)
SEED = 6913


def parse_variant(annotation, reference):
    """Use the S12 grammar, reference check and distinct-position filter."""
    mutations = []
    for token in annotation.strip().split(':'):
        match = TOKEN.fullmatch(token)
        if not match:
            return ()
        wt, position, alt = match.groups()
        i = int(position) - 1
        if not 0 <= i < len(reference) or reference[i] != wt or wt == alt:
            return ()
        mutations.append((i, alt))
    if len({i for i, _ in mutations}) != len(mutations):
        return ()
    return tuple(sorted(mutations))


def position_log_probabilities(checkpoint, length):
    """Translate the frozen S12 tolerance and fallback into log probabilities."""
    with np.load(checkpoint, allow_pickle=False) as data:
        q = data['q']
        values = np.full(length, q.mean() if len(q) else .5)
        values[data['positions']] = q
        measured = set(data['positions'].tolist())
    return np.log(np.clip((1 + 19 * values) / 20, 1e-12, 1)), measured


def report_rates(n, observed, predicted):
    return dict(n=n, observed=observed, mean_predicted=predicted,
                signed_gap_pp=100 * (predicted - observed),
                absolute_gap_pp=100 * abs(predicted - observed),
                predicted_to_observed=predicted / observed if observed > 0 else np.nan)


def scan_assay(archive, member, meta, checkpoints):
    assay = meta.name
    reference = meta.target_seq
    logp, measured = position_log_probabilities(checkpoints / 'phase2' / f'{assay}.npz',
                                                 len(reference))
    with np.load(checkpoints / 'parsed' / f'{assay}.npz', allow_pickle=False) as parsed:
        singles = {(int(i), AA[j]): (int(y), float(s)) for i, j, y, s in zip(
            parsed['single_pos'], parsed['single_alt'], parsed['single_y'], parsed['single_score'])}
    totals = defaultdict(lambda: np.zeros(7))
    block = defaultdict(lambda: np.zeros((len(reference), 3)))
    unique = defaultdict(set)
    contingency = np.zeros((3, 2), dtype=int)
    score_margins = defaultdict(list)
    examples = []
    example_counts = defaultdict(int)
    cutoff = float(meta.DMS_binarization_cutoff)
    with archive.open(member) as stream:
        for chunk in pd.read_csv(stream, usecols=['mutant', 'DMS_score', 'DMS_score_bin'],
                                 chunksize=50000):
            for annotation, score, y in chunk[['mutant','DMS_score','DMS_score_bin']].itertuples(index=False, name=None):
                if y not in (0, 1) or not isinstance(annotation, str) or ':' not in annotation:
                    continue
                mutations = parse_variant(annotation, reference)
                if len(mutations) < 2:
                    continue
                d = len(mutations)
                positions = [i for i, _ in mutations]
                predicted = min(1 - 1e-12, max(1e-12, np.exp(max(-700, sum(logp[i] for i in positions)))))
                labels = [singles.get(mutation) for mutation in mutations]
                complete = all(value is not None for value in labels)
                totals[d] += (1, y, predicted, complete, any(i not in measured for i in positions),
                              y if complete else 0, predicted if complete else 0)
                unique[d].add(mutations)
                # Each deletion removes every record involving that reference site.
                block[d][positions] += (1, y, predicted)
                if d != 2 or not complete:
                    continue
                passed = labels[0][0] + labels[1][0]
                contingency[passed, int(y)] += 1
                discordant = (passed == 2) != bool(y)
                if np.isfinite(score) and np.isfinite(cutoff):
                    score_margins[discordant].append(abs(score - cutoff))
                # For CreiLOV retain the first three archive records in each discordance direction.
                if discordant and (assay == GFP or (assay == CREILOV and example_counts[y] < 3)):
                    example_counts[y] += 1
                    variants = [f'{reference[i]}{i + 1}{aa}' for i, aa in mutations]
                    examples.append(dict(assay_id=assay, mutant=annotation,
                                         single_a=variants[0], single_b=variants[1],
                                         single_1=labels[0][0], single_2=labels[1][0],
                                         score_a=labels[0][1], score_b=labels[1][1],
                                         double_score=score, DMS_score_bin=int(y),
                                         threshold_value=cutoff, passing_singles=passed))
    depths = []
    for depth, (n, passed, predicted, complete, imputed, complete_pass, complete_pred) in sorted(totals.items()):
        retained = np.array([n, passed, predicted]) - block[depth]
        # Require at least half the records after deletion and an actual deletion.
        retained = retained[(retained[:, 0] >= n / 2) & (retained[:, 0] < n)]
        ranges = {}
        for name, values in [('observed', retained[:, 1]), ('predicted', retained[:, 2]),
                             ('gap_pp', 100 * (retained[:, 2] - retained[:, 1]))]:
            rates = values / retained[:, 0]
            ranges[f'delete_site_{name}_min'] = rates.min() if len(rates) else np.nan
            ranges[f'delete_site_{name}_max'] = rates.max() if len(rates) else np.nan
        depths.append(dict(assay_id=assay, depth=depth, **report_rates(int(n), passed/n, predicted/n),
                           n_functional=int(passed), n_unique_sequences=len(unique[depth]),
                           n_all_singles_measured=int(complete), all_singles_measured_fraction=complete/n,
                           n_with_imputed_sites=int(imputed),
                           observed_complete=complete_pass/complete if complete else np.nan,
                           predicted_complete=complete_pred/complete if complete else np.nan,
                           n_site_deletions=len(retained), **ranges))
    double = []
    for k, y in product(range(3), range(2)):
        denominator = contingency[k].sum()
        double.append(dict(assay_id=assay, passing_singles=k, DMS_score_bin=y,
                           n=int(contingency[k, y]), n_constituent_group=int(denominator),
                           conditional_fraction=contingency[k,y]/denominator if denominator else np.nan))
    margins = [dict(assay_id=assay, is_discordant=d, n=len(scores),
                    median_abs_score_margin=np.median(scores))
               for d, scores in score_margins.items()]
    return depths, double, examples, margins


def paired_depths(depth, minimum):
    eligible = depth[depth.n.ge(minimum)]
    keys = ['assay_id','uniprot_id','assay_category']
    before = eligible[keys+['depth','signed_gap_pp','n']].rename(
        columns={'signed_gap_pp':'gap_from_pp','n':'n_from','depth':'depth_from'})
    before['depth'] = before.depth_from + 1
    after = eligible[['assay_id','depth','signed_gap_pp','n']].rename(
        columns={'signed_gap_pp':'gap_to_pp','n':'n_to'})
    pairs = before.merge(after,on=['assay_id','depth'],validate='one_to_one')
    pairs['change_pp'] = pairs.gap_to_pp - pairs.gap_from_pp
    pairs['minimum_records'] = minimum
    return pairs.rename(columns={'depth':'depth_to'})


def bootstrap_proteins(values):
    values = np.asarray(values, dtype=float)
    if len(values) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(SEED)
    samples = rng.choice(values, size=(5000, len(values)), replace=True).mean(axis=1)
    return np.quantile(samples, [.025, .975])


def sign_p(values):
    positive = (values > 0).sum()
    nonzero = (values != 0).sum()
    return binomtest(positive, nonzero).pvalue if nonzero else np.nan


def cross_assay(depth, assays, doubles):
    overviews = []
    for scope, selected in [('All', assays), ('Exclude GFP', assays[assays.assay_id.ne(GFP)]),
                            ('Exclude two largest', assays.drop(assays.nlargest(2,'n').index)),
                            ('Tier A', assays[assays.eligibility_tier.eq('A')])]:
        for weight in ['Variant records','Assays','Proteins']:
            fields = ['observed','mean_predicted','signed_gap_pp']
            protein = selected.groupby('uniprot_id')[fields].mean()
            if weight == 'Variant records':
                o, p, _ = np.average(selected[fields], weights=selected.n, axis=0)
            else:
                o, p, _ = (protein if weight == 'Proteins' else selected[fields]).mean()
            lo, hi = bootstrap_proteins(protein.signed_gap_pp) if weight == 'Proteins' else (np.nan,np.nan)
            overviews.append(dict(scope=scope, weighting=weight,
                                  n_assays=len(selected), n_proteins=len(protein),
                                  n_positive=int(selected.signed_gap_pp.gt(0).sum()),
                                  n_negative=int(selected.signed_gap_pp.lt(0).sum()),
                                  protein_sign_p=sign_p(protein.signed_gap_pp),
                                  ci_lower=lo, ci_upper=hi, **report_rates(selected.n.sum(),o,p)))
    matches = pd.concat([paired_depths(depth, n) for n in MINIMUMS], ignore_index=True)
    summaries = []
    for (minimum, start, stop), group in matches.groupby(['minimum_records','depth_from','depth_to']):
        for scope, selected in [('All', group), ('Exclude GFP', group[group.assay_id.ne(GFP)])]:
            if selected.empty:
                continue
            per_protein = selected.groupby('uniprot_id').change_pp.mean()
            lo, hi = bootstrap_proteins(per_protein)
            summaries.append(dict(scope=scope, minimum_records=minimum, depth_from=start, depth_to=stop,
                                  n_assays=len(selected), n_proteins=len(per_protein),
                                  n_positive=int(selected.change_pp.gt(0).sum()),
                                  n_negative=int(selected.change_pp.lt(0).sum()),
                                  protein_sign_p=sign_p(per_protein),
                                  median_change_pp=selected.change_pp.median(),
                                  mean_protein_change_pp=per_protein.mean(),ci_lower=lo,ci_upper=hi))
    trends = []
    for minimum in MINIMUMS:
        for ident, group in depth[depth.n.ge(minimum)].groupby('assay_id'):
            if len(group) >= 3:
                trends.append(dict(assay_id=ident, minimum_records=minimum,n_depths=len(group),
                                   depth_from=group.depth.min(),depth_to=group.depth.max(),
                                   slope_pp_per_depth=np.polyfit(group.depth,group.signed_gap_pp,1)[0]))
    pooled_depth = [dict(depth=d,n_assays=len(g), n_proteins=g.uniprot_id.nunique(),
                         **report_rates(g.n.sum(),np.average(g.observed,weights=g.n),
                                        np.average(g.mean_predicted, weights=g.n)))
                    for d,g in depth.groupby('depth')]
    double_summary = []
    for scope, g in [('All',doubles), ('GFP',doubles[doubles.assay_id.eq(GFP)]),
                     ('Exclude GFP',doubles[doubles.assay_id.ne(GFP)])]:
        for both in [True,False]:
            relevant = g[g.passing_singles.eq(2).eq(both)]
            n = relevant.n.sum()
            discordant = relevant[relevant.DMS_score_bin.eq(int(not both))].n.sum()
            double_summary.append(dict(scope=scope,both_singles_pass=both,n=n,
                                       n_discordant=discordant,conditional_fraction=discordant/n,
                                       n_assays=relevant.groupby('assay_id').n.sum().gt(0).sum()))
    coverage = []
    for scope, g in [('All', depth), ('Exclude GFP', depth[depth.assay_id.ne(GFP)])]:
        subset = g[g.n_all_singles_measured.gt(0)]
        for label, n, o, p in [
            ('All in coverage-supported cells', 'n', 'observed', 'mean_predicted'),
            ('All constituents measured', 'n_all_singles_measured', 'observed_complete', 'predicted_complete'),
        ]:
            coverage.append(dict(scope=scope, coverage_subset=label,
                                 n_assays=subset.assay_id.nunique(),n_proteins=subset.uniprot_id.nunique(),
                                 **report_rates(subset[n].sum(),np.average(subset[o],weights=subset[n]),
                                                np.average(subset[p],weights=subset[n]))))
    return dict(coverage=pd.DataFrame(coverage), overall=pd.DataFrame(overviews), matches=matches,
                match_summary=pd.DataFrame(summaries), trends=pd.DataFrame(trends),
                pooled_depth=pd.DataFrame(pooled_depth), double_summary=pd.DataFrame(double_summary))


def inspect_archive(raw_dir, checkpoint_dir):
    metadata_path = next((raw_dir / name for name in ('DMS_substitutions.csv','DMS_substitutions.txt')
                          if (raw_dir / name).is_file()), raw_dir/'DMS_substitutions.csv')
    archive_path = raw_dir/'DMS_ProteinGym_substitutions.zip'
    checksums = dict(line.split()[::-1] for line in (ROOT/'data/input_checksums.sha256').read_text().splitlines())
    for path, registered in [(metadata_path,'DMS_substitutions.csv'),(archive_path,archive_path.name)]:
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != checksums[registered]:
            raise ValueError(f'Missing or mismatched frozen input: {path}')
    meta = pd.read_csv(metadata_path).set_index('DMS_id',verify_integrity=True)
    baseline = pd.read_csv(FROZEN/'validation_multimutant.csv')
    eligible = pd.read_csv(SUP/'S2_Eligible_assays.csv').query('n_multiple_mutants >= 100 and max_depth >= 2')
    if set(eligible.assay_id) != set(baseline.assay_id):
        raise ValueError('Existing validation assay set does not match the eligibility rule')
    parts = [[],[],[],[]]
    with ZipFile(archive_path) as archive:
        members = {Path(name).name:name for name in archive.namelist()}
        for assay in sorted(baseline.assay_id):
            for target, data in zip(parts,scan_assay(archive,members[assay+'.csv'],meta.loc[assay],checkpoint_dir)):
                target.extend(data)
    depth,doubles,examples,margins = map(pd.DataFrame,parts)
    keys = ['assay_id','depth']
    frozen_depth = pd.read_csv(FROZEN/'validation_multimutant_by_depth.csv').set_index(keys).sort_index()
    reproduced = depth.set_index(keys).sort_index()
    pd.testing.assert_index_equal(reproduced.index,frozen_depth.index)
    np.testing.assert_allclose(reproduced[['n','observed','mean_predicted']],
                               frozen_depth[['n','observed','mean_predicted']], rtol=1e-11, atol=1e-11)
    info = baseline[['assay_id','uniprot_id','assay_category','eligibility_tier']]
    depth = depth.merge(info,on='assay_id',validate='many_to_one')
    assay_rows = []
    for assay,g in depth.groupby('assay_id'):
        n = g.n.sum()
        assay_rows.append(dict(assay_id=assay, **report_rates(n,g.n_functional.sum()/n,
                                                             np.average(g.mean_predicted,weights=g.n)),
                               n_unique_sequences=g.n_unique_sequences.sum(),
                               n_all_singles_measured=g.n_all_singles_measured.sum(),
                               all_singles_measured_fraction=g.n_all_singles_measured.sum()/n))
    assays = pd.DataFrame(assay_rows).merge(info,on='assay_id',validate='one_to_one')
    check = doubles[doubles.assay_id.eq(GFP)].set_index(['passing_singles','DMS_score_bin'])
    frozen = pd.read_csv(FROZEN/'gfp_double_counts.csv').set_index(check.index.names)
    pd.testing.assert_series_equal(check.n,frozen.n)
    return dict(assays=assays,depth=depth,doubles=doubles,examples=examples,margins=margins,
                **cross_assay(depth,assays,doubles))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir',type=Path,required=True)
    parser.add_argument('--checkpoint-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,default=SUP)
    args = parser.parse_args()
    results = inspect_archive(args.raw_dir,args.checkpoint_dir)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for name, frame in results.items():
        frame.to_csv(args.output_dir/f'S13_Multisubstitution_{name}.csv',index=False)
    print(results['overall'].to_string(index=False))


if __name__ == '__main__':
    main()
