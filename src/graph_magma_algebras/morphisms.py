"""Hom spaces between graph magma modules."""

from __future__ import annotations

from typing import List

from ._sage import Matrix, identity_matrix, matrix, vector
from .modules import GraphMagmaModule


class GraphMagmaModuleMorphismSpace:
    """Linear space ``Hom_A(source, target)``.

    The original notebook solved symbolic equations and contained the typo
    ``target.scalar_mult_dict``.  This implementation builds a linear system over
    the actual base field and returns a basis of homomorphism matrices.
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
        self.embeddings = self._embeddings()
        self.surjectives = self._surjectives()
        self.isomorphisms = self._isomorphisms()

    def _compute_basis(self) -> List:
        R = self.source.algebra.base_ring
        sdim = self.source.dimension
        tdim = self.target.dimension
        nvars = tdim * sdim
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
        if not columns:
            return []
        relation_matrix = matrix(R, columns).transpose()
        basis = []
        for v in relation_matrix.right_kernel().basis():
            basis.append(matrix(R, tdim, sdim, list(v)))
        return basis

    def _embeddings(self):
        return [f for f in self.basis if f.rank() == self.source.dimension]

    def _surjectives(self):
        return [f for f in self.basis if f.rank() == self.target.dimension]

    def _isomorphisms(self):
        return [f for f in self.basis if self.source.dimension == self.target.dimension and f.rank() == self.source.dimension]

    def splitting_morphisms(self, inverses: bool = False):
        # Basis-level splittings are not enough to decide all linear combinations.
        # We therefore provide a safe, explicit check for basis morphisms only.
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
