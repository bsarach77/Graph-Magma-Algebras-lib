from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra, GMM_Morph


def test_dimension_and_radical_square_zero():
    G = GraphMagma([('K', 2), ('N', 3)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    assert A.dimension() == 1 + 2 + 3
    assert A.radical_square_is_zero()


def test_quiver_multiplicities():
    G = GraphMagma([('K', 3), ('N', 2), ('K', 1)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    assert A.quiver_data.as_dict()[0][1] == 2
    assert A.quiver_data.as_dict()[2][1] == 1


def test_projective_side_is_preserved():
    G = GraphMagma([('N', 2), ('K', 2)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    P = A.indecomposable_projective(1, side='right')
    assert P.right_module is True
    assert P.dualize().right_module is False


def test_hom_space_runs():
    G = GraphMagma([('K', 2), ('N', 2)])
    A = GraphMagmaAlgebra(G, base_ring=QQ)
    P = A.indecomposable_projective(1, side='left')
    H = GMM_Morph(P, P)
    assert len(H.basis) >= 1
