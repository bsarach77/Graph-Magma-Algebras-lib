"""Two-value graph magma algebras as finite-dimensional algebras."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from ._sage import QQ, DiGraph, Matrix, identity_matrix, matrix, vector
from .elements import AlgebraElement
from .graph import GraphMagma, graphMagma
from .modules import GraphMagmaModule


@dataclass(frozen=True)
class QuiverData:
    """Quiver with multiplicities."""

    vertices: Tuple[int, ...]
    arrows: Tuple[Tuple[int, int, int, str], ...]

    def as_dict(self) -> Dict[int, Dict[int, int]]:
        d: Dict[int, Dict[int, int]] = {v: {} for v in self.vertices}
        for s, t, m, _ in self.arrows:
            d[s][t] = d[s].get(t, 0) + m
        return d

    def __repr__(self) -> str:
        return "QuiverData(" + ", ".join(
            f"{s}->{t} x{m} ({label})" for s, t, m, label in self.arrows
        ) + ")"


class GraphMagmaAlgebra:
    """Finite-dimensional algebra attached to a graph magma.

    The implementation avoids the fragile string parsing of the original
    notebook by using coefficient vectors.  It preserves the main notebook API
    through aliases such as ``getDecomposition`` and
    ``Indecomposable_Projective``.
    """

    def __init__(self, *args, base_ring=None, graph_magma: Optional[GraphMagma] = None, parametric: bool = False):
        # Supports both old style GraphMagmaAlg(QQ, GM) and new style
        # GraphMagmaAlgebra(GM, base_ring=QQ).
        if graph_magma is not None:
            GM = graph_magma
            R = base_ring or QQ
        elif len(args) == 1 and isinstance(args[0], GraphMagma):
            GM = args[0]
            R = base_ring or QQ
        elif len(args) >= 2:
            R, GM = args[0], args[1]
        else:
            raise TypeError("Use GraphMagmaAlgebra(GM, base_ring=QQ) or GraphMagmaAlgebra(QQ, GM).")
        if not isinstance(GM, GraphMagma):
            raise TypeError("GM must be a GraphMagma instance.")
        self.base_ring = R
        self.graph_magma = GM
        self.value_number = GM.value_number
        self.graph = list(GM.graph)
        self.parametric = parametric
        self.vertex_names = [v.name for v in GM.vertices]
        self.basis_names = ["1"] + self.vertex_names
        self._zero = AlgebraElement(self, [R(0)] * self.dimension())
        self._one = AlgebraElement(self, [R(1)] + [R(0)] * GM.num_vertices)
        self._vertex_elements = [self._basis_element(i + 1) for i in range(GM.num_vertices)]
        self.gens_nested = [
            [self._vertex_elements[j] for j in GM.block_indices(i)]
            for i in range(GM.num_blocks)
        ]
        self.gens = list(self._vertex_elements)
        self.generators = self.gens_nested  # notebook-like nested block list
        self.generators_dict = {name: self._vertex_elements[i] for i, name in enumerate(self.vertex_names)}
        self.local_decomposition = self.get_decomposition()
        self.simple_left_ideals = [self.get_simple_left_ideals(i) for i in range(len(self.graph) + 1)]
        self.simple_right_ideals = [self.get_simple_right_ideals(i) for i in range(len(self.graph) + 1)]
        self.Jacobson_radical = self.jacobson_radical_basis()
        self.quiver_data = self.compute_quiver_data()
        self.quiver = self.to_sage_quiver()

    def dimension(self) -> int:
        return 1 + self.graph_magma.num_vertices

    def _basis_element(self, idx: int) -> AlgebraElement:
        coeffs = [self.base_ring(0)] * self.dimension()
        coeffs[idx] = self.base_ring(1)
        return AlgebraElement(self, coeffs)

    def zero(self) -> AlgebraElement:
        return self._zero

    def one(self) -> AlgebraElement:
        return self._one

    def __call__(self, x) -> AlgebraElement:
        return self.element(x)

    def element(self, x) -> AlgebraElement:
        if isinstance(x, AlgebraElement):
            if x.parent is not self:
                raise TypeError("Element belongs to a different algebra.")
            return x
        if x == 0:
            return self._zero
        if x == 1:
            return self._one
        if isinstance(x, str):
            if x == "1":
                return self._one
            return self.generators_dict[x]
        if isinstance(x, (list, tuple)):
            return AlgebraElement(self, x)
        # scalar
        coeffs = [self.base_ring(x)] + [self.base_ring(0)] * self.graph_magma.num_vertices
        return AlgebraElement(self, coeffs)

    def basis(self) -> List[AlgebraElement]:
        return [self.one()] + list(self.gens)

    def __repr__(self) -> str:
        return f"GraphMagmaAlgebra({self.graph}, dim={self.dimension()})"

    def multiply(self, a: AlgebraElement, b: AlgebraElement) -> AlgebraElement:
        R = self.base_ring
        out = [R(0)] * self.dimension()
        # identity terms
        for j, bj in enumerate(b.coeffs):
            if a.coeffs[0] != 0 and bj != 0:
                out[j] += a.coeffs[0] * bj
        for i, ai in enumerate(a.coeffs[1:], start=1):
            if ai != 0 and b.coeffs[0] != 0:
                out[i] += ai * b.coeffs[0]
        # vertex-vertex terms
        for i, ai in enumerate(a.coeffs[1:]):
            if ai == 0:
                continue
            for j, bj in enumerate(b.coeffs[1:]):
                if bj == 0:
                    continue
                k = self.graph_magma.product_index(i, j)
                if k is not None:
                    out[k + 1] += ai * bj
        return AlgebraElement(self, out)

    def coordinate_vector(self, element: Any):
        return self.element(element).vector()

    def coordinates_in_basis(self, basis: Sequence[AlgebraElement], element: Any):
        B = matrix(self.base_ring, [b.coeffs for b in basis]).transpose()
        return B.solve_right(self.element(element).vector())

    def block_representative(self, i: int) -> AlgebraElement:
        return self._vertex_elements[self.graph_magma.representative_index(i)]

    def get_decomposition(self) -> List[AlgebraElement]:
        if self.value_number != 2:
            raise NotImplementedError("Local decomposition is implemented for two-value graph magma algebras.")
        if not self.graph:
            return [self.one()]
        reps = [self.block_representative(i) for i in range(len(self.graph))]
        return [reps[0]] + [reps[i] - reps[i - 1] for i in range(1, len(reps))] + [self.one() - reps[-1]]

    def getDecomposition(self):  # notebook compatibility
        return self.get_decomposition()

    def _block(self, n: int):
        return self.graph[n]

    def _L(self, n: int) -> List[AlgebraElement]:
        return self.gens_nested[n]

    def get_simple_left_ideals(self, n: int) -> List[AlgebraElement]:
        G = self.graph
        L = self.gens_nested
        r = len(G)
        if n < 0 or n > r:
            raise ValueError(f"n must be between 0 and {r}.")
        if n == 0:
            return [L[0][i] - L[0][0] for i in range(1, len(L[0]))] if G[0][0] == "K" and len(L[0]) > 1 else [L[0][0]]
        if n < r:
            left, right = G[n - 1], G[n]
            if left[0] == "K" and right[0] == "K":
                return [L[n][0] - L[n - 1][0]] if right[1] == 1 else [L[n][0] - L[n][i] for i in range(1, len(L[n]))]
            if left[0] == "K" and right[0] == "N":
                return [L[n][0] - L[n - 1][0]]
            if left[0] == "N" and right[0] == "K":
                out: List[AlgebraElement] = []
                if left[1] == 1 and right[1] == 1:
                    return [L[n][0] - L[n - 1][0]]
                if left[1] > 1:
                    out.extend(L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1])))
                if right[1] > 1:
                    out.extend(L[n][0] - L[n][i] for i in range(1, len(L[n])))
                return out
            if left[0] == "N" and right[0] == "N":
                return [L[n][0] - L[n - 1][0]] if left[1] == 1 else [L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1]))]
        # n == r
        return [L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1]))] if G[n - 1][0] == "N" and len(L[n - 1]) > 1 else [self.one() - L[n - 1][0]]

    def getSimpleLeftIdeals(self, n: int):
        return self.get_simple_left_ideals(n)

    def get_simple_right_ideals(self, n: int) -> List[AlgebraElement]:
        G = self.graph
        L = self.gens_nested
        r = len(G)
        if n < 0 or n > r:
            raise ValueError(f"n must be between 0 and {r}.")
        if n == 0:
            return [L[0][i] - L[0][0] for i in range(1, len(L[0]))] if G[0][0] == "N" and len(L[0]) > 1 else [L[0][0]]
        if n < r:
            left, right = G[n - 1], G[n]
            if left[0] == "K" and right[0] == "K":
                return [L[n][0] - L[n - 1][0]] if left[1] == 1 else [L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1]))]
            if left[0] == "K" and right[0] == "N":
                out: List[AlgebraElement] = []
                if left[1] == 1 and right[1] == 1:
                    return [L[n][0] - L[n - 1][0]]
                if left[1] > 1:
                    out.extend(L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1])))
                if right[1] > 1:
                    out.extend(L[n][0] - L[n][i] for i in range(1, len(L[n])))
                return out
            if left[0] == "N" and right[0] == "K":
                return [L[n][0] - L[n - 1][0]]
            if left[0] == "N" and right[0] == "N":
                return [L[n][0] - L[n - 1][0]] if right[1] == 1 else [L[n][0] - L[n][i] for i in range(1, len(L[n]))]
        # n == r
        return [L[n - 1][i] - L[n - 1][0] for i in range(1, len(L[n - 1]))] if G[n - 1][0] == "K" and len(L[n - 1]) > 1 else [self.one() - L[n - 1][0]]

    def getSimpleRightIdeals(self, n: int):
        return self.get_simple_right_ideals(n)

    def is_simple_projective(self, m: int, side: str = "left") -> bool:
        top = self.local_decomposition[m]
        simples = self.get_simple_left_ideals(m) if side == "left" else self.get_simple_right_ideals(m)
        return len(simples) == 1 and simples[0] == top

    def get_local_projective_basis(self, m: int, side: str = "left") -> List[AlgebraElement]:
        if side not in {"left", "right"}:
            raise ValueError("side must be 'left' or 'right'.")
        r = len(self.graph)
        if m < 0 or m > r:
            raise ValueError(f"m must be between 0 and {r}.")
        top = self.local_decomposition[m]
        simples = self.get_simple_left_ideals(m) if side == "left" else self.get_simple_right_ideals(m)
        # Fixed notebook weakness: when the radical has a single simple summand,
        # the old code sometimes omitted the top generator.  We include the top
        # unless the projective is actually simple.
        if len(simples) == 1 and simples[0] == top:
            return [top]
        return [top] + [s for s in simples if s != top]

    def getLocalProjectiveBasis(self, m: int, side: str = "left"):
        return self.get_local_projective_basis(m, side)

    def indecomposable_projective(self, m: int, side: str = "left", return_actions: bool = False):
        basis = self.get_local_projective_basis(m, side)
        actions: Dict[str, Any] = {}
        for g, name in zip(self.gens, self.vertex_names):
            cols = []
            for b in basis:
                prod = b * g if side == "right" else g * b
                cols.append(self.coordinates_in_basis(basis, prod))
            actions[name] = matrix(self.base_ring, cols).transpose()
        if return_actions:
            return actions
        return GraphMagmaModule(
            self,
            actions,
            right_module=(side == "right"),
            basis_labels=[str(b) for b in basis],
        )

    def Indecomposable_Projective(self, m: int, return_actions: bool = False, side: str = "left"):
        return self.indecomposable_projective(m, side=side, return_actions=return_actions)

    def indecomposable_injective(self, m: int, side: str = "left"):
        opposite = "right" if side == "left" else "left"
        return self.indecomposable_projective(m, side=opposite).dualize()

    def Indecomposable_Injective(self, m: int, side: str = "left"):
        return self.indecomposable_injective(m, side=side)

    def get_all_indecomposable_projectives(self, side: str = "left"):
        return [self.indecomposable_projective(i, side=side) for i in range(len(self.graph) + 1)]

    def get_all_indecomposable_injectives(self, side: str = "left"):
        return [self.indecomposable_injective(i, side=side) for i in range(len(self.graph) + 1)]

    def jacobson_radical_basis(self) -> List[AlgebraElement]:
        out: List[AlgebraElement] = []
        for i in range(len(self.graph) + 1):
            if not self.is_simple_projective(i, side="left"):
                for s in self.get_simple_left_ideals(i):
                    if s not in out:
                        out.append(s)
        return out

    def radical_square_is_zero(self) -> bool:
        J = self.jacobson_radical_basis()
        return all((x * y).is_zero() for x in J for y in J)

    def __get_Jacobson_radical(self):  # notebook compatibility
        return self.jacobson_radical_basis()

    def compute_quiver_data(self) -> QuiverData:
        vertices = tuple(range(len(self.graph) + 1))
        arrows: List[Tuple[int, int, int, str]] = []
        for i, (kind, size) in enumerate(self.graph):
            if size <= 1:
                continue
            if kind == "K":
                arrows.append((i, i + 1, size - 1, f"K_{size}"))
            else:
                arrows.append((i + 1, i, size - 1, f"N_{size}"))
        return QuiverData(vertices, tuple(arrows))

    def to_sage_quiver(self):
        try:
            G = DiGraph(multiedges=True, loops=True)
            G.add_vertices(list(self.quiver_data.vertices))
            for s, t, m, label in self.quiver_data.arrows:
                for k in range(m):
                    G.add_edge(s, t, f"{label}:{k + 1}")
            return G
        except Exception:
            return self.quiver_data.as_dict()

    def __get_Quiver(self):  # notebook compatibility
        return self.to_sage_quiver()


# Backwards-compatible class name used by the notebook.
GraphMagmaAlg = GraphMagmaAlgebra
