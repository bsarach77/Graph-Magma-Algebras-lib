"""Graph magmas induced by block decompositions."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Optional, Sequence, Tuple

from ._sage import Matrix, SR, ZZ, matrix, var
from .signature import blocks_from_signature

Block = Tuple[str, int]


@dataclass(frozen=True)
class Vertex:
    """A vertex in a block-decomposed graph."""

    block: int
    local_index: int
    global_index: int
    name: str


class GraphMagma:
    """Magma induced by a finite block-decomposed directed graph.

    The primary input for two-value graph magma algebras is a list of blocks such
    as ``[("K", 2), ("N", 3)]``, representing ``K_2 \\oplus N_3``.  This is the
    normal form used in the article and in the original notebook.

    Parameters
    ----------
    graph:
        List of pairs ``("K" or "N", positive_integer)`` for two-value graph
        magmas.
    value_number:
        ``2`` for two-value graph magmas.  A small compatibility constructor for
        the old one-value parameter list is kept, but the structural module
        routines are intended for the two-value case.
    params_for_1_value:
        Compatibility with the notebook's old one-value constructor.
    prefix:
        Prefix used in vertex names.
    """

    @classmethod
    def from_signature(
        cls,
        signature: Sequence[int],
        *,
        prefix: str = "a",
        zero_kind: str = "K",
    ) -> "GraphMagma":
        """Construct the canonical two-value graph magma from a block signature.

        A positive entry ``e`` is realised as a ``K_{e+1}`` block, a negative
        entry ``e`` as an ``N_{-e+1}`` block, and a zero entry as a singleton
        ``K_1`` block by default.  Since ``K_1`` and ``N_1`` produce the same
        zero arrow contribution, the choice can be changed with
        ``zero_kind="N"`` when one wants to preserve a graph-level convention.
        """
        return cls(
            blocks_from_signature(signature, zero_kind=zero_kind),
            value_number=2,
            prefix=prefix,
        )

    def __init__(
        self,
        graph: Optional[Sequence[Block]] = None,
        value_number: int = 2,
        params_for_1_value: Optional[Sequence[int]] = None,
        prefix: str = "a",
    ):
        self.value_number = int(value_number)
        self.prefix = prefix
        self.params_for_1_value = list(params_for_1_value or [])
        if self.value_number == 2:
            self.graph = self._validate_blocks(graph or [])
        elif self.value_number == 1:
            self.graph = self._one_value_blocks(self.params_for_1_value)
        else:
            raise ValueError("value_number must be either 1 or 2.")

        self.vertices: List[Vertex] = self._make_vertices()
        self.generators = [var(v.name, latex_name=self._latex_name(v)) for v in self.vertices]
        self.Inc = self.get_incidence_matrix()
        self.multiplication_table = self.get_multiplication_table()

    @staticmethod
    def _validate_blocks(graph: Sequence[Block]) -> List[Block]:
        blocks: List[Block] = []
        for b in graph:
            if len(b) != 2:
                raise ValueError(f"Invalid block {b!r}; expected ('K' or 'N', size).")
            kind, size = b
            kind = str(kind).upper()
            size = int(size)
            if kind not in {"K", "N"}:
                raise ValueError(f"Invalid block kind {kind!r}; expected 'K' or 'N'.")
            if size <= 0:
                raise ValueError("Block sizes must be positive integers.")
            blocks.append((kind, size))
        return blocks

    @staticmethod
    def _one_value_blocks(params: Sequence[int]) -> List[Block]:
        # Kept only to avoid silently breaking old notebooks.  The old notebook
        # encoded N_t plus a sequence of N_p \oplus K_1 pieces.
        if not params:
            raise ValueError(
                "For value_number=1, provide params_for_1_value=[t,p1,...,ps]."
            )
        if params[0] < 0 or any(p <= 0 for p in params[1:]):
            raise ValueError("Invalid one-value parameters.")
        blocks: List[Block] = []
        if params[0] > 0:
            blocks.append(("N", int(params[0])))
        for p in params[1:]:
            blocks.append(("N", int(p)))
            blocks.append(("K", 1))
        return blocks

    def _make_vertices(self) -> List[Vertex]:
        vertices: List[Vertex] = []
        g = 0
        for i, (_, size) in enumerate(self.graph):
            for j in range(size):
                vertices.append(Vertex(i, j, g, f"{self.prefix}_{i}_{j}"))
                g += 1
        return vertices

    def _latex_name(self, v: Vertex) -> str:
        return fr"\alpha_{{{v.block},{v.local_index}}}"

    @property
    def num_vertices(self) -> int:
        return len(self.vertices)

    @property
    def num_blocks(self) -> int:
        return len(self.graph)

    def block_start(self, block_index: int) -> int:
        return sum(size for _, size in self.graph[:block_index])

    def block_indices(self, block_index: int) -> List[int]:
        start = self.block_start(block_index)
        return list(range(start, start + self.graph[block_index][1]))

    def representative_index(self, block_index: int) -> int:
        return self.block_start(block_index)

    def getGraph(self):  # notebook compatibility
        return self.graph

    def getGenerators(self):  # notebook compatibility
        return self.generators

    def get_incidence_matrix(self):
        n = self.num_vertices
        M = matrix(ZZ, n, n, [0] * (n * n))
        if self.value_number == 2:
            for u in self.vertices:
                for v in self.vertices:
                    if u.block < v.block:
                        M[u.global_index, v.global_index] = 1
                    elif u.block == v.block and self.graph[u.block][0] == "K":
                        M[u.global_index, v.global_index] = 1
        else:
            # Simple compatibility incidence for the one-value normal form.
            for u in self.vertices:
                for v in self.vertices:
                    if u.block == v.block and self.graph[u.block][0] == "K":
                        M[u.global_index, v.global_index] = 1
        return M

    def getIncidenceMatrix(self):  # notebook compatibility
        self.Inc = self.get_incidence_matrix()
        return self.Inc

    def product_index(self, left: int, right: int) -> Optional[int]:
        """Product of two vertex basis indices in 0-based vertex numbering.

        For two-value graph magmas this is always a vertex.  For the minimal
        one-value compatibility mode, ``None`` means the external zero.
        """
        if self.value_number == 2:
            return left if self.Inc[left, right] == 1 else right
        return left if self.Inc[left, right] == 1 else None

    def get_multiplication_table(self):
        n = self.num_vertices
        M = matrix(SR, n, n)
        for i in range(n):
            for j in range(n):
                k = self.product_index(i, j)
                M[i, j] = self.generators[k] if k is not None else 0
        return M

    def getMultiplicationTable(self):  # notebook compatibility
        self.multiplication_table = self.get_multiplication_table()
        return self.multiplication_table

    def __repr__(self) -> str:
        return f"GraphMagma({self.graph}, value_number={self.value_number})"



def graph_magma_from_signature(
    signature: Sequence[int],
    *,
    prefix: str = "a",
    zero_kind: str = "K",
) -> GraphMagma:
    """Convenience constructor for ``GraphMagma.from_signature``."""
    return GraphMagma.from_signature(signature, prefix=prefix, zero_kind=zero_kind)


# Backwards-compatible class name used by the notebook.
graphMagma = GraphMagma
