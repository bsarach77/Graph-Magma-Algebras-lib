# Graph Magma Algebras

This is a SageMath-based callable library extracted and refactored from the original `graphMagmaAlgebras.ipynb` research notebook.

The package focuses on two-value graph magma algebras attached to finite block-decomposed directed graphs

\[
G = U_1 \oplus \cdots \oplus U_r, \qquad U_i \cong K_p \text{ or } N_q.
\]

## Installation

This package requires SageMath. Install it inside a Sage Python environment:

```bash
sage -python -m pip install -e .
```

or, from an unpacked source directory:

```bash
cd graph-magma-algebras-lib
sage -python -m pip install -e .
```

Do **not** use `pip install sage`; the original notebook cell doing that has been removed.

## Quick start

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([('K', 2), ('N', 3), ('K', 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A.local_decomposition)
print(A.simple_left_ideals)
print(A.simple_right_ideals)
print(A.quiver_data)
print(A.radical_square_is_zero())

P1 = A.indecomposable_projective(1, side='left')
I1 = A.indecomposable_injective(1, side='left')
print(P1.get_socle())
```

The old notebook-style API is also available:

```python
from sage.all import QQ
from graph_magma_algebras import graphMagma, GraphMagmaAlg

M = graphMagma([('N', 2), ('N', 2)])
A = GraphMagmaAlg(QQ, M)
P = A.Indecomposable_Projective(1, side='right')
```

## Main improvements over the notebook

- The code is split into importable modules instead of notebook cells.
- Algebra elements are stored by coefficient vectors, not by string parsing.
- `QQ` is no longer hard-coded in core coordinate computations; the algebra base ring is used.
- The broken `target.scalar_mult_dict` typo in the morphism code is removed.
- Left/right module side information is preserved under projective construction, direct sums and duality.
- The local projective basis routine now includes the top generator when the radical has exactly one simple summand.
- The quiver is computed directly from the block data with multiplicities.
- Socles of modules are computed as annihilators of the Jacobson radical, rather than by checking only coordinate basis vectors.

## Scope

The library stabilizes the core functionality needed for finite two-value graph magma algebras:

- construction from `K/N` block data;
- multiplication and coefficient-vector arithmetic;
- local projective decomposition;
- simple left/right ideals of local projectives;
- indecomposable projective and injective modules;
- radical-square-zero verification;
- quiver with arrow multiplicities;
- Hom-space computation between modules.

The more experimental notebook sections on fully automatic parametric module classification and Auslander--Reiten translation were not promoted to stable API in version `0.1.0`. They should be reintroduced only after dedicated mathematical and computational tests are added.
