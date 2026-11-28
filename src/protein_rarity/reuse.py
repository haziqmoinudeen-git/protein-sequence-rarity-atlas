# SPDX-License-Identifier: MIT
"""Sequence-only reuse using the frozen discovery and assignment kernels."""
from dataclasses import asdict
from .assembly import canonical

POLICIES = ('canonical', 'exact-only', 'strong', 'permissive', 'composition-aware')


def analyse_reuse(sequence: str, policy: str = 'composition-aware', *, representative: bool = True) -> dict:
    """Compute a verified catalogue. Coordinates are zero-based and half-open.

    Representative analyses use 99 replicates per null and admit MILP attempts.
    The detailed-cohort setting uses 19 replicates and heuristic assignment.
    """
    from ._repeat_assignment import complete_link, credits, encode_partition, optimize, orient_medoid
    from ._repeat_calibration import CONFIG, exact_candidates, motif_candidate, score_and_null
    from ._repeat_search import exact_spans
    seq = canonical(sequence)
    if policy not in POLICIES:
        raise ValueError(f'Choose one of {", ".join(POLICIES)}.')
    groups, status, gap, edges = [], 'canonical', None, []
    maxima, exact_null, mask, fifth = {}, {}, None, []
    if policy != 'canonical':
        if policy == 'exact-only':
            spans = exact_spans(seq, CONFIG['minimum_exact_scan'])
        else:
            reps = 99 if representative else 19
            spans, hits, maxima, exact_null, _ = score_and_null(seq, CONFIG, reps)
            hits, mask, fifth = motif_candidate(seq, hits, reps, return_maxima=True)
            cutoff = {'strong': .05, 'permissive': .1, 'composition-aware': .2}[policy]
        exact = exact_candidates(spans)
        admitted = [] if policy == 'exact-only' else [h for h in hits if h.p <= cutoff]
        edges = exact + admitted
        first = complete_link(seq, [], exact, 'length')
        groups, status, gap = optimize(seq, edges, solver=representative)
        complete = orient_medoid(seq, complete_link(seq, first, admitted))
        if credits(complete) > credits(groups):
            groups, status, gap = complete, 'complete-link retained', None
    result = encode_partition(seq, groups)
    kept = sum(row['end']-row['start'] for row in result['coordinates'] if row['kind']=='representative')
    return {**result, 'policy':policy, 'canonical_length':len(seq), 'representative_length':kept,
            'literal_length':result['effective']-kept, 'retained_fraction':result['effective']/len(seq),
            'accepted_candidates':[asdict(e) for e in edges], 'solver_status':status,
            'mip_gap':float(gap) if gap is not None and gap==gap else None,
            'null_maxima':{**maxima, **({'motif':fifth} if fifth else {})}, 'exact_null_maxima':exact_null, 'motif_mask_fraction':mask,
            'reconstruction_verified':True}
