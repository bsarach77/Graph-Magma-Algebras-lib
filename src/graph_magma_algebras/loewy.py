"""Loewy-length two module data for radical-square-zero graph magma algebras.

The algebra attached to a block signature is isomorphic to ``kQ/J^2``.  A
left module can therefore be represented by its top spaces, radical spaces, and
linear maps along the arrows of ``Q``:

    top_s  --alpha-->  rad_t.

This module provides a lightweight data model for that representation and a
translator back to ``GraphMagmaModule`` action matrices.  It is the intended
bridge for later explicit construction of uniserial modules and Kronecker
families.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Sequence, Tuple

from ._sage import identity_matrix, matrix, zero_matrix
from .modules import GraphMagmaModule


ArrowKey = Tuple[int, int, int]  # (source, target, occurrence)


@dataclass
class LoewyTwoModuleData:
    """Top/radical-arrow data for a left module over ``kQ/J^2``.

    Parameters
    ----------
    algebra:
        A ``GraphMagmaAlgebra`` whose ordinary quiver is ``Q``.
    top_dims:
        Dimensions of the top spaces ``T_i``.
    radical_dims:
        Dimensions of the radical spaces ``R_i``.
    arrow_maps:
        Dictionary keyed by ``(source, target, occurrence)``.  The value is a
        matrix of shape ``radical_dims[target] x top_dims[source]``.
    """

    algebra: Any
    top_dims: Tuple[int, ...]
    radical_dims: Tuple[int, ...]
    arrow_maps: Dict[ArrowKey, Any]

    @classmethod
    def zero(cls, algebra: Any) -> "LoewyTwoModuleData":
        n = len(algebra.signature) + 1
        return cls(algebra, tuple(0 for _ in range(n)), tuple(0 for _ in range(n)), {})

    @classmethod
    def simple(cls, algebra: Any, vertex: int) -> "LoewyTwoModuleData":
        n = len(algebra.signature) + 1
        if vertex < 0 or vertex >= n:
            raise ValueError(f"vertex must be between 0 and {n-1}.")
        top = [0] * n
        top[vertex] = 1
        return cls(algebra, tuple(top), tuple(0 for _ in range(n)), {})

    @classmethod
    def from_interval_support(
        cls,
        algebra: Any,
        support: Sequence[Tuple[int, str]],
    ) -> "LoewyTwoModuleData":
        """Build the thin interval representation supported on separated vertices.

        This constructor is intended for Dynkin ``A`` separated components, so it
        requires every used arrow to have multiplicity one.
        """
        support = tuple(support)
        n = len(algebra.signature) + 1
        top = [0] * n
        rad = [0] * n
        for v, sign in support:
            if v < 0 or v >= n or sign not in {"+", "-"}:
                raise ValueError(f"Invalid separated vertex {(v, sign)!r}.")
            if sign == "+":
                top[v] = 1
            else:
                rad[v] = 1

        R = algebra.base_ring
        maps: Dict[ArrowKey, Any] = {}
        support_set = set(support)
        for s, t, mult, _label in algebra.quiver_data.arrows:
            sep_s = (s, "+")
            sep_t = (t, "-")
            if sep_s in support_set and sep_t in support_set:
                if mult != 1:
                    raise ValueError("Thin interval construction requires arrow multiplicity one.")
                maps[(s, t, 0)] = matrix(R, 1, 1, [R(1)])
        return cls(algebra, tuple(top), tuple(rad), maps)

    @property
    def dimension(self) -> int:
        return sum(self.top_dims) + sum(self.radical_dims)

    def dimension_vector(self) -> Dict[Tuple[int, str], int]:
        out: Dict[Tuple[int, str], int] = {}
        for i, d in enumerate(self.top_dims):
            if d:
                out[(i, "+")] = d
        for i, d in enumerate(self.radical_dims):
            if d:
                out[(i, "-")] = d
        return out

    def _offsets(self):
        top_offsets = []
        total = 0
        for d in self.top_dims:
            top_offsets.append(total)
            total += d
        rad_offsets = []
        for d in self.radical_dims:
            rad_offsets.append(total)
            total += d
        return tuple(top_offsets), tuple(rad_offsets), total

    def idempotent_action(self, vertex: int):
        """Action matrix of the primitive idempotent ``e_vertex``."""
        R = self.algebra.base_ring
        top_offsets, rad_offsets, total = self._offsets()
        M = zero_matrix(R, total, total)
        if self.top_dims[vertex]:
            off = top_offsets[vertex]
            for a in range(self.top_dims[vertex]):
                M[off + a, off + a] = R(1)
        if self.radical_dims[vertex]:
            off = rad_offsets[vertex]
            for a in range(self.radical_dims[vertex]):
                M[off + a, off + a] = R(1)
        return M

    def arrow_action(self, source: int, target: int, occurrence: int = 0):
        """Action matrix of an ordinary quiver arrow ``source -> target``."""
        R = self.algebra.base_ring
        top_offsets, rad_offsets, total = self._offsets()
        M = zero_matrix(R, total, total)
        ts = self.top_dims[source]
        rt = self.radical_dims[target]
        if ts == 0 or rt == 0:
            return M
        A = self.arrow_maps.get((source, target, occurrence))
        if A is None:
            A = zero_matrix(R, rt, ts)
        else:
            A = A.change_ring(R)
            if A.nrows() != rt or A.ncols() != ts:
                raise ValueError(
                    f"arrow map {(source,target,occurrence)} has shape "
                    f"{A.nrows()}x{A.ncols()}, expected {rt}x{ts}."
                )
        roff = rad_offsets[target]
        toff = top_offsets[source]
        for i in range(rt):
            for j in range(ts):
                M[roff + i, toff + j] = A[i, j]
        return M

    def validate(self, raise_on_error: bool = False) -> bool:
        """Check arrow map shapes against top/radical dimensions."""
        ok = True
        errors = []
        for (s, t, k), A in self.arrow_maps.items():
            if s < 0 or s >= len(self.top_dims) or t < 0 or t >= len(self.radical_dims):
                ok = False
                errors.append(f"invalid arrow key {(s,t,k)}")
                continue
            if A.nrows() != self.radical_dims[t] or A.ncols() != self.top_dims[s]:
                ok = False
                errors.append(f"wrong shape for arrow {(s,t,k)}")
        if raise_on_error and not ok:
            raise ValueError("; ".join(errors))
        return ok

    def to_graph_magma_module(self, validate: bool = True) -> GraphMagmaModule:
        """Translate the Loewy-two data to generator action matrices."""
        self.validate(raise_on_error=True)
        A = self.algebra
        R = A.base_ring
        if self.dimension == 0:
            raise ValueError("The zero module is not represented by GraphMagmaModule.")

        # Basis of the algebra adapted to kQ/J^2.
        radical_by_arrows = A.radical_basis_by_arrows()
        algebra_basis = list(A.local_decomposition) + [x for *_prefix, x in radical_by_arrows]

        # Corresponding action matrices.
        action_basis = [self.idempotent_action(i) for i in range(len(A.local_decomposition))]
        for s, t, k, _x in radical_by_arrows:
            action_basis.append(self.arrow_action(s, t, k))

        actions = {}
        for g, name in zip(A.gens, A.vertex_names):
            coords = A.coordinates_in_basis(algebra_basis, g)
            M = zero_matrix(R, self.dimension, self.dimension)
            for c, B in zip(coords, action_basis):
                if c != 0:
                    M += c * B
            actions[name] = M

        labels = []
        for i, d in enumerate(self.top_dims):
            labels.extend([f"T{i}_{j}" for j in range(d)])
        for i, d in enumerate(self.radical_dims):
            labels.extend([f"R{i}_{j}" for j in range(d)])
        return GraphMagmaModule(A, actions, right_module=False, basis_labels=labels, validate=validate)


# Descriptive alias.
SeparatedQuiverRepresentation = LoewyTwoModuleData
