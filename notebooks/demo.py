from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('K', 2), ('N', 3), ('K', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)
print(A)
print('local decomposition:', A.local_decomposition)
print('left simples:', A.simple_left_ideals)
print('right simples:', A.simple_right_ideals)
print('quiver:', A.quiver_data)
print('J^2=0:', A.radical_square_is_zero())
