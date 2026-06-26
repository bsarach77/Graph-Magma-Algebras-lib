"""Block signatures, separated quivers, and representation type.

This module contains the combinatorial layer that is specific to block-line
two-value graph magma algebras.  The central object is the block signature

    eps_i =  p_i - 1   for a K_{p_i}-block,
    eps_i = -(q_i - 1) for an N_{q_i}-block.

For the associated radical-square-zero algebra k Q_eps / J^2, the separated
quiver is obtained by replacing every arrow s -> t in Q_eps by s^+ -> t^-.
The connected components of the separated quiver are read directly from maximal
alternating-sign strings in eps.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Sequence, Tuple

Block = Tuple[str, int]
Signature = Tuple[int, ...]


@dataclass(frozen=True)
class SeparatedQuiverData:
    """Combinatorial separated quiver with multiplicities.

    Vertices are pairs ``(i, sign)`` where ``i`` is an ordinary quiver vertex and
    ``sign`` is either ``"+"`` or ``"-"``.  Arrows are tuples

        ((source_vertex, "+"), (target_vertex, "-"), multiplicity, label).
    """

    vertices: Tuple[Tuple[int, str], ...]
    arrows: Tuple[Tuple[Tuple[int, str], Tuple[int, str], int, str], ...]

    def underlying_edges(self):
        """Return undirected edges of the separated quiver, with multiplicity."""
        return tuple((s, t, m) for s, t, m, _ in self.arrows)


def block_signature(blocks: Sequence[Block]) -> Signature:
    """Return the block signature of a sequence of ``K``/``N`` blocks."""
    eps: List[int] = []
    for kind, size in blocks:
        if kind not in {"K", "N"}:
            raise ValueError("Blocks must be of kind 'K' or 'N'.")
        if int(size) <= 0:
            raise ValueError("Block sizes must be positive.")
        val = int(size) - 1
        eps.append(val if kind == "K" else -val)
    return tuple(eps)


def dual_signature(eps: Sequence[int]) -> Signature:
    """Signature of the opposite/dual block-line algebra."""
    return tuple(-int(e) for e in reversed(tuple(eps)))




def blocks_from_signature(eps: Sequence[int], zero_kind: str = "K") -> Tuple[Block, ...]:
    """Return the canonical block decomposition attached to a signature.

    Parameters
    ----------
    eps:
        Block signature ``(eps_1,...,eps_r)``.
    zero_kind:
        Choice for entries ``eps_i=0``.  Since ``K_1`` and ``N_1`` give the same
        zero contribution to the quiver, the canonical default is ``"K"``.  Use
        ``zero_kind="N"`` if the original graph-level convention should remember
        singleton zero blocks as ``N_1``.

    Returns
    -------
    tuple
        A tuple of blocks ``("K", eps_i+1)`` for ``eps_i>0``,
        ``("N", -eps_i+1)`` for ``eps_i<0``, and ``(zero_kind, 1)`` for
        ``eps_i=0``.
    """
    zero_kind = str(zero_kind).upper()
    if zero_kind not in {"K", "N"}:
        raise ValueError("zero_kind must be either 'K' or 'N'.")

    blocks: List[Block] = []
    for e in eps:
        e = int(e)
        if e > 0:
            blocks.append(("K", e + 1))
        elif e < 0:
            blocks.append(("N", -e + 1))
        else:
            blocks.append((zero_kind, 1))
    return tuple(blocks)


def ordinary_quiver_arrows_from_signature(eps: Sequence[int]):
    """Return ordinary quiver arrows ``(s,t,m,label)`` from a signature."""
    arrows = []
    for i, e in enumerate(eps):
        e = int(e)
        if e == 0:
            continue
        if e > 0:
            arrows.append((i, i + 1, e, f"K_{e+1}"))
        else:
            arrows.append((i + 1, i, -e, f"N_{-e+1}"))
    return tuple(arrows)


def separated_quiver_from_signature(eps: Sequence[int]) -> SeparatedQuiverData:
    """Return separated quiver data attached to ``eps``.

    If the ordinary quiver has an arrow ``s -> t`` with multiplicity ``m``, the
    separated quiver has ``m`` arrows ``s^+ -> t^-``.
    """
    r = len(tuple(eps))
    vertices = tuple((i, sign) for i in range(r + 1) for sign in ("+", "-"))
    arrows = []
    for s, t, m, label in ordinary_quiver_arrows_from_signature(eps):
        arrows.append(((s, "+"), (t, "-"), m, label))
    return SeparatedQuiverData(vertices=vertices, arrows=tuple(arrows))


def alternating_components(eps: Sequence[int]) -> Tuple[Tuple[int, ...], ...]:
    """Maximal nonzero alternating-sign edge strings in the signature.

    The returned entries are tuples of edge indices.  A zero entry breaks a
    component.  Consecutive nonzero entries stay in the same separated-quiver
    component exactly when their signs are opposite.
    """
    eps = tuple(int(e) for e in eps)
    comps: List[Tuple[int, ...]] = []
    current: List[int] = []
    for i, e in enumerate(eps):
        if e == 0:
            if current:
                comps.append(tuple(current))
                current = []
            continue
        if not current:
            current = [i]
            continue
        prev = eps[current[-1]]
        if prev * e < 0:
            current.append(i)
        else:
            comps.append(tuple(current))
            current = [i]
    if current:
        comps.append(tuple(current))
    return tuple(comps)


def representation_type_from_signature(eps: Sequence[int]) -> str:
    """Return ``"finite"``, ``"tame"`` or ``"wild"``.

    This is the block-line form of the separated-quiver criterion for
    radical-square-zero algebras.  In this family the only Euclidean separated
    component that can occur is an isolated Kronecker component ``~A_1``.
    """
    eps = tuple(int(e) for e in eps)

    if all(abs(e) <= 1 for e in eps):
        return "finite"

    if any(abs(e) >= 3 for e in eps):
        return "wild"

    has_kronecker = False
    for comp in alternating_components(eps):
        weights = [abs(eps[i]) for i in comp]
        if len(comp) == 1 and weights[0] == 2:
            has_kronecker = True
            continue
        if any(w >= 2 for w in weights):
            return "wild"

    return "tame" if has_kronecker else "finite"


def representation_type_witness(eps: Sequence[int]) -> Dict[str, object]:
    """Return a small diagnostic dictionary for the representation type."""
    eps = tuple(int(e) for e in eps)
    comps = alternating_components(eps)
    rtype = representation_type_from_signature(eps)
    witnesses: List[str] = []

    for i, e in enumerate(eps):
        if abs(e) >= 3:
            witnesses.append(f"|eps[{i}]|={abs(e)} gives a wild multi-Kronecker component.")
    for comp in comps:
        weights = [abs(eps[i]) for i in comp]
        if len(comp) == 1 and weights[0] == 2:
            witnesses.append(f"edge {comp[0]} is an isolated Kronecker component (~A_1).")
        elif any(w >= 2 for w in weights):
            witnesses.append(f"alternating component {comp} has weights {weights}, hence is not Dynkin/Euclidean in this family.")
    if rtype == "finite" and not witnesses:
        witnesses.append("all alternating components are simply-laced Dynkin A strings.")

    return {
        "signature": eps,
        "type": rtype,
        "alternating_components": comps,
        "witnesses": tuple(witnesses),
    }


@dataclass(frozen=True)
class SeparatedComponent:
    """A connected component of the separated quiver supported by nonzero arrows.

    Attributes
    ----------
    edge_indices:
        Indices ``i`` of signature entries ``eps_i`` belonging to the component.
    vertices:
        Separated vertices ``(ordinary_vertex, '+'/'-')`` used by the component.
    edges:
        Separated arrows ``(source, target, multiplicity, label, edge_index)``.
    weights:
        Absolute values ``|eps_i|`` along the component.
    kind:
        One of ``"dynkin_A"``, ``"kronecker"``, ``"wild"``, or
        ``"isolated"``.  Only nonzero-arrow components are returned by
        ``separated_components_from_signature``; ``"isolated"`` is used by
        helper routines that explicitly include isolated separated vertices.
    """

    edge_indices: Tuple[int, ...]
    vertices: Tuple[Tuple[int, str], ...]
    edges: Tuple[Tuple[Tuple[int, str], Tuple[int, str], int, str, int], ...]
    weights: Tuple[int, ...]
    kind: str

    @property
    def is_dynkin(self) -> bool:
        return self.kind == "dynkin_A"

    @property
    def is_kronecker(self) -> bool:
        return self.kind == "kronecker"

    @property
    def is_wild(self) -> bool:
        return self.kind == "wild"

    def as_dict(self) -> Dict[str, object]:
        return {
            "edge_indices": self.edge_indices,
            "vertices": self.vertices,
            "edges": self.edges,
            "weights": self.weights,
            "kind": self.kind,
        }


@dataclass(frozen=True)
class IndecomposableFamilyDescriptor:
    """A symbolic descriptor for an indecomposable family.

    The package deliberately separates the combinatorial classification layer
    from explicit matrix generation.  These descriptors are stable, cheap to
    compute, and are intended to drive later construction routines such as
    uniserial or Kronecker-family generators.
    """

    kind: str
    support: Tuple[Tuple[int, str], ...] = ()
    component: Tuple[int, ...] = ()
    parameters: Tuple[str, ...] = ()
    dimension_vector: Dict[Tuple[int, str], str] = None
    notes: str = ""

    def as_dict(self) -> Dict[str, object]:
        return {
            "kind": self.kind,
            "support": self.support,
            "component": self.component,
            "parameters": self.parameters,
            "dimension_vector": dict(self.dimension_vector or {}),
            "notes": self.notes,
        }


@dataclass(frozen=True)
class SignatureAnalysis:
    """Full combinatorial analysis of a block signature."""

    signature: Signature
    separated_quiver: SeparatedQuiverData
    components: Tuple[SeparatedComponent, ...]
    representation_type: str
    families: Tuple[IndecomposableFamilyDescriptor, ...]
    witnesses: Tuple[str, ...]

    def as_dict(self) -> Dict[str, object]:
        return {
            "signature": self.signature,
            "separated_quiver": self.separated_quiver,
            "components": tuple(c.as_dict() for c in self.components),
            "representation_type": self.representation_type,
            "families": tuple(f.as_dict() for f in self.families),
            "witnesses": self.witnesses,
        }


def _separated_edge_for_signature_entry(i: int, e: int):
    """Return the separated edge attached to ``eps_i=e`` or ``None``."""
    e = int(e)
    if e == 0:
        return None
    if e > 0:
        return ((i, "+"), (i + 1, "-"), e, f"K_{e+1}", i)
    return ((i + 1, "+"), (i, "-"), -e, f"N_{-e+1}", i)


def separated_components_from_signature(eps: Sequence[int]) -> Tuple[SeparatedComponent, ...]:
    """Return nonzero-arrow connected components of the separated quiver.

    Components are read in ``O(r)`` time from maximal alternating-sign strings.
    In this block-line family each component is a weighted path.  A component is

    * ``dynkin_A`` iff all weights are ``1``;
    * ``kronecker`` iff it consists of a single edge of weight ``2``;
    * ``wild`` otherwise.
    """
    eps = tuple(int(e) for e in eps)
    comps: List[SeparatedComponent] = []
    for comp in alternating_components(eps):
        edges = []
        verts = []
        weights = []
        for i in comp:
            edge = _separated_edge_for_signature_entry(i, eps[i])
            if edge is None:
                continue
            s, t, m, label, idx = edge
            edges.append(edge)
            weights.append(m)
            if s not in verts:
                verts.append(s)
            if t not in verts:
                verts.append(t)
        if not edges:
            continue
        if all(w == 1 for w in weights):
            kind = "dynkin_A"
        elif len(weights) == 1 and weights[0] == 2:
            kind = "kronecker"
        else:
            kind = "wild"
        comps.append(SeparatedComponent(
            edge_indices=tuple(comp),
            vertices=tuple(verts),
            edges=tuple(edges),
            weights=tuple(weights),
            kind=kind,
        ))
    return tuple(comps)


def projective_radical_multiplicities(eps: Sequence[int], vertex: int) -> Dict[int, int]:
    """Composition factors of ``rad P_vertex`` for the left projective.

    For ``A=kQ_eps/J^2`` and left projectives, an arrow ``vertex -> j``
    contributes one copy of ``S_j`` to ``rad P_vertex``.  In signature form,

    ``rad P_i = S_{i+1}^{max(eps_i,0)} + S_{i-1}^{max(-eps_{i-1},0)}``.
    """
    eps = tuple(int(e) for e in eps)
    r = len(eps)
    if vertex < 0 or vertex > r:
        raise ValueError(f"vertex must be between 0 and {r}.")
    out: Dict[int, int] = {}
    if vertex < r and eps[vertex] > 0:
        out[vertex + 1] = out.get(vertex + 1, 0) + eps[vertex]
    if vertex > 0 and eps[vertex - 1] < 0:
        out[vertex - 1] = out.get(vertex - 1, 0) + (-eps[vertex - 1])
    return out


def injective_coradical_multiplicities(eps: Sequence[int], vertex: int) -> Dict[int, int]:
    """Composition factors of ``I_vertex/S_vertex`` for the left injective.

    Dually, arrows ``j -> vertex`` contribute copies of ``S_j``.
    In signature form,

    ``I_i/S_i = S_{i-1}^{max(eps_{i-1},0)} + S_{i+1}^{max(-eps_i,0)}``.
    """
    eps = tuple(int(e) for e in eps)
    r = len(eps)
    if vertex < 0 or vertex > r:
        raise ValueError(f"vertex must be between 0 and {r}.")
    out: Dict[int, int] = {}
    if vertex > 0 and eps[vertex - 1] > 0:
        out[vertex - 1] = out.get(vertex - 1, 0) + eps[vertex - 1]
    if vertex < r and eps[vertex] < 0:
        out[vertex + 1] = out.get(vertex + 1, 0) + (-eps[vertex])
    return out


def projective_layer_table(eps: Sequence[int]) -> Tuple[Dict[str, object], ...]:
    """Return top/radical layer data for all left projectives."""
    eps = tuple(int(e) for e in eps)
    return tuple({
        "projective": f"P_{i}",
        "top": i,
        "radical": projective_radical_multiplicities(eps, i),
        "is_simple": not bool(projective_radical_multiplicities(eps, i)),
    } for i in range(len(eps) + 1))


def injective_layer_table(eps: Sequence[int]) -> Tuple[Dict[str, object], ...]:
    """Return socle/coradical layer data for all left injectives."""
    eps = tuple(int(e) for e in eps)
    return tuple({
        "injective": f"I_{i}",
        "socle": i,
        "quotient_by_socle": injective_coradical_multiplicities(eps, i),
        "is_simple": not bool(injective_coradical_multiplicities(eps, i)),
    } for i in range(len(eps) + 1))


def _component_path_order(component: SeparatedComponent) -> Tuple[Tuple[int, str], ...]:
    """Order vertices of a weighted path component by walking the underlying path."""
    # Build an undirected adjacency list.  Multiplicity is irrelevant for order.
    adj: Dict[Tuple[int, str], List[Tuple[int, str]]] = {v: [] for v in component.vertices}
    for s, t, *_ in component.edges:
        if t not in adj[s]:
            adj[s].append(t)
        if s not in adj[t]:
            adj[t].append(s)
    endpoints = [v for v, ns in adj.items() if len(ns) <= 1]
    if not endpoints:
        return component.vertices
    start = endpoints[0]
    order = [start]
    prev = None
    cur = start
    while True:
        nxts = [v for v in adj[cur] if v != prev]
        if not nxts:
            break
        nxt = nxts[0]
        order.append(nxt)
        prev, cur = cur, nxt
    return tuple(order)


def indecomposable_family_blueprint(eps: Sequence[int]) -> Tuple[IndecomposableFamilyDescriptor, ...]:
    """Return symbolic indecomposable-family descriptors.

    The output is intentionally a blueprint, not an exhaustive concrete list of
    matrices.  For finite type it lists interval modules over Dynkin ``A``
    separated components.  For tame type it adds Kronecker preprojective,
    regular, and preinjective families for each isolated Kronecker component.
    For wild type it records finite-type pieces and wild witnesses, but does not
    attempt classification.
    """
    eps = tuple(int(e) for e in eps)
    families: List[IndecomposableFamilyDescriptor] = []

    # Projectives are always honest indecomposable A-modules.
    for row in projective_layer_table(eps):
        i = int(row["top"])
        rad = row["radical"]
        families.append(IndecomposableFamilyDescriptor(
            kind="projective",
            support=((i, "+"),),
            component=(),
            parameters=(),
            dimension_vector={(i, "+"): "1", **{(j, "-"): str(m) for j, m in rad.items()}},
            notes=f"{row['projective']}: top S_{i}, rad {rad}",
        ))

    for comp in separated_components_from_signature(eps):
        if comp.kind == "dynkin_A":
            order = _component_path_order(comp)
            n = len(order)
            for a in range(n):
                for b in range(a, n):
                    support = tuple(order[a:b + 1])
                    families.append(IndecomposableFamilyDescriptor(
                        kind="separated_interval",
                        support=support,
                        component=comp.edge_indices,
                        parameters=(),
                        dimension_vector={v: "1" for v in support},
                        notes="Stable indecomposable corresponding to an interval representation of a Dynkin A separated component.",
                    ))
        elif comp.kind == "kronecker":
            s, t, m, label, idx = comp.edges[0]
            families.extend([
                IndecomposableFamilyDescriptor(
                    kind="kronecker_preprojective",
                    support=(s, t),
                    component=comp.edge_indices,
                    parameters=("n>=0",),
                    dimension_vector={s: "n+1", t: "n"},
                    notes="Tame Kronecker family in the separated quiver; pull back through the radical-square-zero stable functor.",
                ),
                IndecomposableFamilyDescriptor(
                    kind="kronecker_regular",
                    support=(s, t),
                    component=comp.edge_indices,
                    parameters=("lambda in P^1(k)", "n>=1"),
                    dimension_vector={s: "n", t: "n"},
                    notes="Homogeneous/non-homogeneous regular Kronecker family depending on the base field.",
                ),
                IndecomposableFamilyDescriptor(
                    kind="kronecker_preinjective",
                    support=(s, t),
                    component=comp.edge_indices,
                    parameters=("n>=0",),
                    dimension_vector={s: "n", t: "n+1"},
                    notes="Tame Kronecker family in the separated quiver; pull back through the radical-square-zero stable functor.",
                ),
            ])
        else:
            families.append(IndecomposableFamilyDescriptor(
                kind="wild_witness",
                support=comp.vertices,
                component=comp.edge_indices,
                parameters=(),
                dimension_vector={v: "*" for v in comp.vertices},
                notes=f"Weighted separated path with weights {comp.weights}; classification is wild.",
            ))
    return tuple(families)


def analyze_signature(eps: Sequence[int]) -> SignatureAnalysis:
    """Run the pipeline ``signature -> separated quiver -> type -> families``."""
    eps = tuple(int(e) for e in eps)
    comps = separated_components_from_signature(eps)
    rtype = representation_type_from_signature(eps)
    info = representation_type_witness(eps)
    return SignatureAnalysis(
        signature=eps,
        separated_quiver=separated_quiver_from_signature(eps),
        components=comps,
        representation_type=rtype,
        families=indecomposable_family_blueprint(eps),
        witnesses=tuple(info.get("witnesses", ())),
    )
