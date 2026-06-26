"""Utility functions for graph magma algebra computations."""

from __future__ import annotations

from typing import Iterable, List, Sequence

from ._sage import Matrix, VectorSpace, matrix, vector


def get_coordinates(base_field, basis, v, printable: bool = False):
    """Coordinates of ``v`` in the span of ``basis`` if possible."""
    V = VectorSpace(base_field, len(list(v)))
    W = V.span([V(b) for b in basis])
    vv = V(v)
    if vv not in W:
        return None
    coords = W.coordinate_vector(vv)
    if printable:
        print(coords)
    return coords


def direct_sum_of_modules(modules):
    """Direct sum of a non-empty list of modules."""
    if not modules:
        raise ValueError("modules must be non-empty")
    out = modules[0]
    for m in modules[1:]:
        out = out.direct_sum(m)
    return out


# Notebook-compatible alias.
get_direct_sum_of_list = direct_sum_of_modules
