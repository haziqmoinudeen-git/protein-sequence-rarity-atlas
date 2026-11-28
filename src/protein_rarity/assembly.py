# SPDX-License-Identifier: MIT
"""Exact constructive complexity and verified grammar export."""
from dataclasses import dataclass
from math import ceil

from ._grammar import repair
from protein_rarity_pipeline.config import AA


def canonical(sequence: str) -> str:
    """Normalise case and whitespace and require a nonempty canonical sequence."""
    seq = ''.join(sequence.split()).upper()
    if not seq or set(seq) - set(AA):
        raise ValueError('Use a nonempty sequence of canonical amino acids.')
    return seq


@dataclass(frozen=True)
class Construction:
    """One verified binary grammar. Rule IDs follow terminal IDs."""
    length: int
    lower_bound: int
    upper_bound: int
    root: int
    terminals: tuple[str, ...]
    rules: dict[int, tuple[int, int]]
    largest_reused: int

    @property
    def sequential_cost(self) -> int:
        return self.length - 1

    def reconstruct(self) -> str:
        stack = [self.root]
        residues = []
        while stack:
            node = stack.pop()
            if node in self.rules:
                stack.extend(reversed(self.rules[node]))
            else:
                residues.append(self.terminals[node])
        return ''.join(residues)


def constructive_complexity(sequence: str) -> Construction:
    """Compute the recovered Re-Pair cost and the distinct-substring bound."""
    seq = canonical(sequence)
    grammar, root, _ = repair(seq)
    metrics, reachable, _, _, _ = grammar.accounting(root)
    lower = max((ceil(len({seq[i:i+k] for i in range(len(seq)-k+1)})/(k-1))
                 for k in (2,3,4,5,8,16)), default=0)
    result = Construction(len(seq), lower, metrics['operations'], root, tuple(grammar.alphabet),
                          {node:grammar.rules[node] for node in reachable}, metrics['largest_reused'])
    if result.reconstruct() != seq or not lower <= result.upper_bound <= result.sequential_cost:
        raise RuntimeError('The assembly failed grammar verification.')
    return result


def screen_complexity(sequence: str, library_path: str) -> dict:
    """Get exact Re-Pair screening counts using a locally compiled tool.

    The screen returns summary counts and the doubling bound. For the
    distinct-substring bound and the reconstructing grammar use
    constructive_complexity.
    """
    from ._fast_repair import fast_stats
    return fast_stats(sequence,library_path)
