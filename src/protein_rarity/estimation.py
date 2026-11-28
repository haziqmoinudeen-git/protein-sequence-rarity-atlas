# SPDX-License-Identifier: MIT
"""Adapt one substitution assay to the archived product estimator."""
from pathlib import Path

import numpy as np
import pandas as pd

from protein_rarity_pipeline.config import AA, N_BOOT, SEED
from protein_rarity_pipeline.parsing import parse_assay
from protein_rarity_pipeline.tolerance import fit_beta_binomial, product_rarity, threshold_position_counts

QUANTILES = {'q10': .10, 'q25': .25, 'q50': .50, 'q75': .75}


class InputFile:
    """Present a plain CSV through the same read interface as a ZIP member."""
    @staticmethod
    def open(member):
        return Path(member).open('rb')


def estimate(input_path, metadata_path, output, definitions=('primary',), replicates=N_BOOT, seed=SEED):
    """Apply the original assay estimator to one ProteinGym-style substitution assay."""
    metadata = pd.read_csv(metadata_path, dtype=str, keep_default_na=False)
    if len(metadata) != 1 or not {'DMS_id', 'UniProt_ID', 'target_seq'} <= set(metadata):
        raise ValueError('Metadata must have one row and DMS_id, UniProt_ID and target_seq columns.')
    meta = metadata.iloc[0].copy()
    if not meta.DMS_id or not meta.UniProt_ID or not meta.target_seq or set(meta.target_seq) - set(AA):
        raise ValueError('Metadata IDs must be nonempty and target_seq must use the 20 canonical amino acids.')
    meta['region_mutated'] = meta.get('region_mutated', '')
    if replicates < 1 or seed < 0:
        raise ValueError('Replicates must be positive and seed must be nonnegative.')
    parsed = parse_assay(InputFile(), str(input_path), meta, max_seq_check=0)
    if parsed['invalid_annotations']:
        raise ValueError('; '.join(parsed['invalid_examples']))
    if not parsed['n_single']:
        raise ValueError('At least one valid single substitution is required.')
    rows = []
    for definition in definitions:
        primary = definition == 'primary'
        cutoff = np.nan if primary else np.quantile(parsed['single_score'].astype(float), QUANTILES[definition])
        pos, n, s = threshold_position_counts(parsed['single_pos'], parsed['single_score'],
                                              parsed['single_y'], cutoff, primary)
        mask = (pos >= parsed['region_start']-1) & (pos < parsed['region_end'])
        result = product_rarity(n, s, mask, parsed['region_length'], parsed['ref_length'],
                                fit_beta_binomial(s, n), n_boot=replicates, seed=seed)
        fields = ('R_full', 'R_region', 'R_per_residue', 'R_full_ci_lower', 'R_full_ci_upper',
                  'R_region_ci_lower', 'R_region_ci_upper', 'n_positions', 'n_unmeasured_full')
        rows.append(dict(assay_id=meta.DMS_id, uniprot_id=meta.UniProt_ID, definition=definition,
                         score_cutoff=cutoff, length_full=parsed['ref_length'],
                         region_start=parsed['region_start'], region_end=parsed['region_end'],
                         replicate_count=replicates, seed=seed, **{key: result[key] for key in fields}))
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(output/'assay_rarity.csv', index=False)
    return frame


def estimate_rarity(
    variants: pd.DataFrame,
    reference_sequence: str,
    *,
    mutation_column: str = 'mutant',
    functional_column: str = 'functional',
    seed: int = SEED,
    replicates: int = N_BOOT,
) -> dict:
    """Estimate full-reference rarity from one-based single substitutions.

    Identical duplicate records are collapsed. Conflicting classifications are
    rejected. The output includes the original measured-site and imputation
    statistics, log10 density and the conditional bootstrap interval.
    """
    import re
    from .assembly import canonical
    from protein_rarity_pipeline.tolerance import position_counts, tolerance_estimates

    seq = canonical(reference_sequence)
    if not {mutation_column, functional_column} <= set(variants) or not len(variants):
        raise ValueError('Supply at least one mutation and binary functional label.')
    if seed < 0 or replicates < 1:
        raise ValueError('The seed must be nonnegative and replicates positive.')
    labels = {}
    for mutant, label in variants[[mutation_column,functional_column]].itertuples(index=False,name=None):
        match = re.fullmatch(r'([A-Z])([1-9][0-9]*)([A-Z])', str(mutant))
        if match is None or pd.isna(label) or label not in (0,1):
            raise ValueError(f'Invalid single substitution or label: {mutant}')
        ref, raw_position, alt = match.groups()
        position = int(raw_position) - 1
        if position >= len(seq) or ref != seq[position] or alt not in AA or ref == alt:
            raise ValueError(f'Substitution disagrees with the reference: {mutant}')
        key = position,alt
        if key in labels and labels[key] != label:
            raise ValueError(f'Conflicting labels for {mutant}')
        labels[key] = int(label)
    pos, n, s, _ = position_counts(np.array([k[0] for k in labels]),np.array(list(labels.values())))
    prior = fit_beta_binomial(s,n)
    result = product_rarity(n,s,np.ones(len(pos),dtype=bool),len(seq),len(seq),prior,n_boot=replicates,seed=seed)
    return dict(rarity=result['R_full'],rarity_per_residue=result['R_per_residue'],
                log10_density=-result['R_full'],confidence_interval=(result['R_full_ci_lower'],result['R_full_ci_upper']),
                positions=pos+1,sites=tolerance_estimates(n,s,prior),prior=prior)
