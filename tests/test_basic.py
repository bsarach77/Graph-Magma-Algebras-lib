from sage.all import GF, QQ
from graph_magma_algebras import (
    GMM_Morph,
    GraphMagma,
    GraphMagmaAlgebra,
    graph_magma_from_signature,
    block_signature,
    blocks_from_signature,
    algebra_from_signature,
    representation_type_from_signature,
)


def test_dimension_and_radical_square_zero():
    G = GraphMagma([("K", 2), ("N", 3)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    assert A.dimension() == 1 + 2 + 3
    assert A.radical_square_is_zero()


def test_signature_quiver_and_rep_type():
    G = GraphMagma([("K", 3), ("N", 2), ("K", 1)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    assert A.block_signature() == (2, -1, 0)
    assert A.quiver_data.as_dict()[0][1] == 2
    assert A.quiver_data.as_dict()[2][1] == 1
    assert representation_type_from_signature((1, -1, 1)) == "finite"
    assert representation_type_from_signature((2,)) == "tame"
    assert representation_type_from_signature((2, -1)) == "wild"


def test_projective_side_is_preserved_and_valid():
    G = GraphMagma([("N", 2), ("K", 2)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    P = A.indecomposable_projective(1, side="right")
    assert P.right_module is True
    assert P.validate_action()
    assert P.dualize().right_module is False


def test_hom_space_and_generic_isomorphism_runs():
    G = GraphMagma([("K", 2), ("N", 2)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    P = A.indecomposable_projective(1, side="left")
    H = GMM_Morph(P, P)
    assert len(H.basis) >= 1
    assert H.has_isomorphism()


def test_empty_graph_field_algebra():
    G = GraphMagma([])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    assert A.dimension() == 1
    assert A.block_signature() == ()
    assert A.representation_type() == "finite"
    P = A.indecomposable_projective(0, side="left")
    assert P.dimension == 1
    assert P.is_indecomposable()


def test_finite_field_idempotent_enumeration():
    G = GraphMagma([("K", 2)])
    A = GraphMagmaAlgebra(G, base_ring=GF(3))
    P = A.indecomposable_projective(0, side="left")
    assert P.is_indecomposable(absolute=False)


def test_construct_from_signature_and_base_ring():
    G0 = graph_magma_from_signature((1, -2, 0))
    assert G0.graph == [("K", 2), ("N", 3), ("K", 1)]
    A = GraphMagmaAlgebra.from_signature((1, -2, 0), base_ring=QQ)
    assert A.graph == [("K", 2), ("N", 3), ("K", 1)]
    assert A.block_signature() == (1, -2, 0)
    assert A.dimension() == 1 + 2 + 3 + 1
    assert A.base_ring is QQ or A.base_ring == QQ

    B = algebra_from_signature((-1, 2), base_ring=GF(5), zero_kind="N")
    assert B.graph == [("N", 2), ("K", 3)]
    assert B.block_signature() == (-1, 2)
    assert B.base_ring == GF(5)

    assert blocks_from_signature((0, 2, -1), zero_kind="N") == (("N", 1), ("K", 3), ("N", 2))


def test_signature_pipeline_layers():
    from graph_magma_algebras import (
        analyze_signature,
        separated_components_from_signature,
        projective_radical_multiplicities,
        injective_coradical_multiplicities,
        projective_layer_table,
        injective_layer_table,
        indecomposable_family_blueprint,
    )

    eps = (1, -1, 2, 2)
    comps = separated_components_from_signature(eps)
    assert comps[0].kind == "dynkin_A"
    assert comps[1].kind == "kronecker"
    assert comps[2].kind == "kronecker"
    assert projective_radical_multiplicities(eps, 2) == {1: 1, 3: 2}
    assert injective_coradical_multiplicities(eps, 1) == {0: 1}
    assert len(projective_layer_table(eps)) == len(eps) + 1
    assert len(injective_layer_table(eps)) == len(eps) + 1

    analysis = analyze_signature(eps)
    assert analysis.representation_type == "tame"
    assert any(f.kind == "kronecker_regular" for f in indecomposable_family_blueprint(eps))


def test_algebra_signature_pipeline_methods():
    from graph_magma_algebras import LoewyTwoModuleData

    A = GraphMagmaAlgebra.from_signature((1, -1), base_ring=QQ)
    assert A.projective_radical_multiplicities(0) == {1: 1}
    assert A.injective_coradical_multiplicities(1) == {0: 1, 2: 1}
    assert A.separated_components()[0].kind == "dynkin_A"
    assert A.analyze_signature().representation_type == "finite"

    # Build a thin separated interval and translate it back to a module.
    support = A.separated_components()[0].vertices
    L = LoewyTwoModuleData.from_interval_support(A, support)
    M = L.to_graph_magma_module()
    assert M.validate_action()
