"""Hom spaces between graph magma modules."""

from __future__ import annotations

from typing import List

from ._sage import PolynomialRing, identity_matrix, matrix, zero_matrix
from .modules import GraphMagmaModule


class GraphMagmaModuleMorphismSpace:
    """Linear space ``Hom_A(source, target)``.

    The basis is computed by solving the linear equations

        X A_g = B_g X

    for every vertex generator ``g``.  The lists ``embeddings``,
    ``surjectives`` and ``isomorphisms`` are kept for notebook compatibility and
    contain basis morphisms with the relevant rank.  For existence questions one
    should use ``has_embedding()``, ``has_surjection()`` and
    ``has_isomorphism()``, which test a generic linear combination of the basis.
    """

    def __init__(self, source: GraphMagmaModule, target: GraphMagmaModule):
        if source.algebra is not target.algebra:
            raise TypeError("Source and target must be over the same algebra object.")
        if source.right_module != target.right_module:
            raise TypeError("Source and target must have the same side.")
        self.source = source
        self.target = target
        self.basis = self._compute_basis()
        self.morphisms = self.basis  # notebook compatibility
        self.representation = self.basis
        self.embeddings = self._embeddings_basis_only()
        self.surjectives = self._surjectives_basis_only()
        self.isomorphisms = self._isomorphisms_basis_only()

    def _compute_basis(self) -> List:
        R = self.source.algebra.base_ring
        sdim = self.source.dimension
        tdim = self.target.dimension
        nvars = tdim * sdim

        # If the algebra is the ground field, every linear map is a morphism.
        if not self.source.algebra.vertex_names:
            basis = []
            for col in range(nvars):
                entries = [R(0)] * nvars
                entries[col] = R(1)
                basis.append(matrix(R, tdim, sdim, entries))
            return basis

        columns = []
        # Unknown matrix X has shape target_dim x source_dim.  For each basis
        # matrix E, collect coefficients of E*A_s - A_t*E for all generators.
        for col in range(nvars):
            entries = [R(0)] * nvars
            entries[col] = R(1)
            E = matrix(R, tdim, sdim, entries)
            rels = []
            for name in self.source.algebra.vertex_names:
                rels.extend((E * self.source.scalar_mults[name] - self.target.scalar_mults[name] * E).list())
            columns.append(rels)

        relation_matrix = matrix(R, columns).transpose()
        return [matrix(R, tdim, sdim, list(v)) for v in relation_matrix.right_kernel().basis()]

    def _embeddings_basis_only(self):
        return [f for f in self.basis if f.rank() == self.source.dimension]

    def _surjectives_basis_only(self):
        return [f for f in self.basis if f.rank() == self.target.dimension]

    def _isomorphisms_basis_only(self):
        return [
            f for f in self.basis
            if self.source.dimension == self.target.dimension and f.rank() == self.source.dimension
        ]

    def generic_morphism_matrix(self, var_name: str = "h"):
        """Return the generic element ``sum h_i f_i`` of the Hom space."""
        R = self.source.algebra.base_ring
        n = len(self.basis)
        P = PolynomialRing(R, n, var_name)
        gens = P.gens()
        M = zero_matrix(P, self.target.dimension, self.source.dimension)
        for h, f in zip(gens, self.basis):
            M += h * f.change_ring(P)
        return P, M

    def generic_rank(self) -> int:
        """Rank of a generic linear combination of Hom-basis elements."""
        if not self.basis:
            return 0
        P, M = self.generic_morphism_matrix()
        return M.change_ring(P.fraction_field()).rank()

    def has_embedding(self) -> bool:
        """Return whether a generic Hom-linear combination is injective.

        Over an infinite base field this is equivalent to the existence of an
        injective morphism.
        """
        return self.generic_rank() == self.source.dimension

    def has_surjection(self) -> bool:
        """Return whether a generic Hom-linear combination is surjective.

        Over an infinite base field this is equivalent to the existence of a
        surjective morphism.
        """
        return self.generic_rank() == self.target.dimension

    def has_isomorphism(self) -> bool:
        """Return whether source and target are isomorphic over an infinite field."""
        return (
            self.source.dimension == self.target.dimension
            and self.generic_rank() == self.source.dimension
        )

    def splitting_morphisms(self, inverses: bool = False):
        # Basis-level splittings are not enough to decide all linear
        # combinations, but this method is kept as an explicit compatibility
        # routine.
        reverse = GraphMagmaModuleMorphismSpace(self.target, self.source).basis
        left_id = identity_matrix(self.source.algebra.base_ring, self.source.dimension)
        right_id = identity_matrix(self.source.algebra.base_ring, self.target.dimension)
        out = []
        for f in self.basis:
            for g in reverse:
                if g * f == left_id or f * g == right_id:
                    out.append((f, g) if inverses else f)
        return out


# Backwards-compatible notebook name.
GMM_Morph = GraphMagmaModuleMorphismSpace
