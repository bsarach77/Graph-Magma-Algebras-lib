"""Finite-dimensional elements of graph magma algebras.

The original notebook represented algebra elements through Sage's
``FreeAlgebraQuotient`` and later recovered coefficients by parsing strings.  In
this library an algebra element is stored directly by its coefficient vector in
basis

    1, a_0_0, a_0_1, ..., a_{r-1,n_r-1}.

This makes coordinate computations independent of pretty-printing and works over
arbitrary Sage base fields.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Sequence, Union, Any

from ._sage import vector

ScalarLike = Any


@dataclass(frozen=True)
class AlgebraElement:
    """Element of a :class:`GraphMagmaAlgebra`.

    Parameters
    ----------
    parent:
        The algebra containing the element.
    coeffs:
        Coefficients in the ordered basis ``1`` followed by graph vertices.
    """

    parent: Any
    coeffs: tuple

    def __init__(self, parent: Any, coeffs: Sequence[Any]):
        object.__setattr__(self, "parent", parent)
        if len(coeffs) != parent.dimension():
            raise ValueError(
                f"Expected {parent.dimension()} coefficients, got {len(coeffs)}."
            )
        R = parent.base_ring
        object.__setattr__(self, "coeffs", tuple(R(c) for c in coeffs))

    def _coerce(self, other: Union["AlgebraElement", int, ScalarLike]):
        return self.parent.element(other)

    def __add__(self, other):
        other = self._coerce(other)
        return self.parent.element([a + b for a, b in zip(self.coeffs, other.coeffs)])

    __radd__ = __add__

    def __neg__(self):
        return self.parent.element([-a for a in self.coeffs])

    def __sub__(self, other):
        other = self._coerce(other)
        return self.parent.element([a - b for a, b in zip(self.coeffs, other.coeffs)])

    def __rsub__(self, other):
        other = self._coerce(other)
        return other - self

    def __mul__(self, other):
        if isinstance(other, AlgebraElement):
            if other.parent is not self.parent:
                raise TypeError("Cannot multiply elements from different algebras.")
            return self.parent.multiply(self, other)
        return self.parent.element([other * c for c in self.coeffs])

    def __rmul__(self, other):
        if isinstance(other, AlgebraElement):
            return other.__mul__(self)
        return self.parent.element([other * c for c in self.coeffs])

    def __truediv__(self, other):
        return self.parent.element([c / other for c in self.coeffs])

    def __eq__(self, other):
        try:
            other = self._coerce(other)
        except Exception:
            return False
        return self.parent is other.parent and self.coeffs == other.coeffs

    def __bool__(self):
        return any(c != 0 for c in self.coeffs)

    def is_zero(self) -> bool:
        return not bool(self)

    def vector(self):
        """Return the coefficient vector over the base ring."""
        return vector(self.parent.base_ring, list(self.coeffs))

    def support(self) -> List[int]:
        """Indices of nonzero basis coefficients."""
        return [i for i, c in enumerate(self.coeffs) if c != 0]

    def __repr__(self) -> str:
        names = self.parent.basis_names
        terms = []
        for c, name in zip(self.coeffs, names):
            if c == 0:
                continue
            if name == "1":
                terms.append(str(c))
            elif c == 1:
                terms.append(name)
            elif c == -1:
                terms.append(f"-{name}")
            else:
                terms.append(f"{c}*{name}")
        if not terms:
            return "0"
        s = " + ".join(terms)
        return s.replace("+ -", "- ")

    __str__ = __repr__
