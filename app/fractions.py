"""Exact-fraction helpers shared by the API and the planner."""

from __future__ import annotations

from fractions import Fraction
from typing import Dict


def fraction_string(value: Fraction) -> str:
    """Render an exact, reduced fraction: ``"1/8"``, or ``"0"`` for zero."""
    value = Fraction(value)
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def fraction_decimal(value: Fraction) -> str:
    """Exact decimal when it terminates, otherwise a 12-digit approximation."""
    value = Fraction(value)
    remainder = value.denominator
    for prime in (2, 5):
        while remainder % prime == 0:
            remainder //= prime
    if remainder == 1:
        text = format(value.numerator / value.denominator, ".12f").rstrip("0").rstrip(".")
        return text or "0"
    return f"{value.numerator / value.denominator:.12f}"


def fraction_parts(value: Fraction) -> Dict[str, int]:
    """Numerator/denominator pair, useful for clients that avoid strings."""
    value = Fraction(value)
    return {"numerator": value.numerator, "denominator": value.denominator}
