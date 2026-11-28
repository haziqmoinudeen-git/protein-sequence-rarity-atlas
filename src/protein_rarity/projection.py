# SPDX-License-Identifier: MIT
"""Conditional structural rarity on the final stability calibration."""
import csv
from importlib.resources import files
from math import isfinite


def stability_projection(length: float, model: str = 'proportional') -> dict[str, float | str | bool]:
    """Evaluate the selected frozen fit, returning rarity in log10 units."""
    if not isfinite(length) or length <= 0:
        raise ValueError('Effective length must be finite and positive.')
    if model not in ('power','proportional'):
        raise ValueError('Select power or proportional.')
    with files(__package__).joinpath('structural_calibration.csv').open() as f:
        fit = next(csv.DictReader(f))
    exponent = float(fit['beta']) if model == 'power' else 1.
    coefficient = float(fit['a'] if model=='power' else fit['proportional'])
    rarity = coefficient * length**exponent
    return dict(model=model, length=length, rarity=rarity, log10_density=-rarity,
                extrapolated=not float(fit['support_min'])<=length<=float(fit['support_max']))


def density_expression(rarity: float) -> str:
    """Express a finite, nonnegative rarity as an unevaluated power of ten."""
    if not isfinite(rarity) or rarity < 0:
        raise ValueError('Rarity must be finite and nonnegative.')
    return f'10^({-rarity:.12g})'
