# SPDX-License-Identifier: MIT
"""Combinatorial quantities under a uniform finite alphabet."""
from math import comb, log10


def hamming_shell(length: int, distance: int, alphabet: int = 20) -> int:
    """Number of sequences at exactly the requested Hamming distance."""
    if not 0 <= distance <= length or alphabet < 2:
        raise ValueError('Require 0 ≤ distance ≤ length and alphabet ≥ 2.')
    return comb(length,distance)*(alphabet-1)**distance


def hamming_ball(length: int, radius: int, alphabet: int = 20) -> int:
    """Number of sequences within the radius, including the reference."""
    hamming_shell(length,radius,alphabet)
    return sum(hamming_shell(length,d,alphabet) for d in range(radius+1))


def log10_space(length: int, alphabet: int = 20) -> float:
    """Log10 of the total number of fixed-length sequences."""
    hamming_shell(length,0,alphabet)
    return length*log10(alphabet)


def hamming_moments(length: int, alphabet: int = 20) -> tuple[float,float]:
    """Mean and variance of distance between independent uniform sequences."""
    hamming_shell(length,0,alphabet)
    mismatch=1-1/alphabet
    return length*mismatch,length*mismatch/alphabet


def log10_retaining_count(length: int, rarity: float, alphabet: int = 20) -> float:
    """Log10 modelled phenotype-retaining sequence count."""
    if rarity < 0:
        raise ValueError('Rarity must be nonnegative.')
    return log10_space(length,alphabet)-rarity


def effective_alphabet(mean_site_probability: float, alphabet: int = 20) -> float:
    """Equivalent number of uniformly available residues at a site."""
    if not 0<=mean_site_probability<=1 or alphabet<2:
        raise ValueError('Require a probability in [0, 1] and alphabet ≥ 2.')
    return alphabet*mean_site_probability
