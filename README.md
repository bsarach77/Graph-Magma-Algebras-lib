# Graph Magma Algebras

SageMath package for two-value graph magma algebras attached to finite
block-decomposed graphs

\[
G = U_1\oplus\cdots\oplus U_r,\qquad U_i\simeq K_p \text{ or } N_q.
\]

This package was repackaged from the research notebook
`graphMagmaAlgebras.ipynb`.  The notebook is treated as the mathematical source:
in particular the indecomposability criterion is the local endomorphism-ring
criterion, not the weaker Schurian shortcut.

## Installation

Use a SageMath Python environment:

```bash
sage -python -m pip install -e .
```

Do not use `pip install sage`.

## Quick start

```python
from sage.all import QQ
from graph_magma_algebras import GraphMagma, GraphMagmaAlgebra

G = GraphMagma([("K", 2), ("N", 3), ("K", 2)])
A = GraphMagmaAlgebra(G, base_ring=QQ)

print(A.block_signature())          # (1, -2, 1)
print(A.quiver_data)                # ordinary quiver of kQ/J^2
print(A.separated_quiver_data())    # separated quiver
print(A.representation_type())      # finite / tame / wild
print(A.radical_square_is_zero())

P1 = A.indecomposable_projective(1, side="left")
I1 = A.indecomposable_injective(1, side="left")

print(P1.socle_basis())
print(P1.is_indecomposable())       # local End-ring idempotent test
```

Notebook-style aliases are still available:

```python
from graph_magma_algebras import graphMagma, GraphMagmaAlg

M = graphMagma([("N", 2), ("N", 2)])
A = GraphMagmaAlg(QQ, M)
P = A.Indecomposable_Projective(1, side="right")
```


## Constructing directly from a block signature

You can construct the canonical two-value graph magma algebra directly from
the block signature and the base field:

```python
from sage.all import QQ, GF
from graph_magma_algebras import GraphMagmaAlgebra, algebra_from_signature

A = GraphMagmaAlgebra.from_signature((1, -2, 0), base_ring=QQ)
# canonical graph: K_2 \oplus N_3 \oplus K_1

B = algebra_from_signature((-1, 2), base_ring=GF(5))
# canonical graph: N_2 \oplus K_3
```

The entry \(0\) is realised canonically as a singleton \(K_1\)-block.  Since
\(K_1\) and \(N_1\) have the same signature contribution, this convention can be
changed:

```python
A = GraphMagmaAlgebra.from_signature((0, 2, -1), base_ring=QQ, zero_kind="N")
```

At graph level the matching constructor is:

```python
from graph_magma_algebras import GraphMagma, graph_magma_from_signature

G = GraphMagma.from_signature((1, -2, 0))
G2 = graph_magma_from_signature((1, -2, 0))
```

## Main modules

```text
graph_magma_algebras/
  graph.py        GraphMagma and block data
  elements.py     coefficient-vector algebra elements
  algebra.py      GraphMagmaAlgebra, projectives, injectives, quiver data
  modules.py      modules, Hom/End, socle, indecomposability
  morphisms.py    Hom-space computation and generic rank tests
  signature.py    block signatures, separated quivers, representation type
  utils.py        coordinate and direct-sum helpers
```

## Theoretical layer

The block signature is

\[
\epsilon_i =
\begin{cases}
p_i-1,& U_i\simeq K_{p_i},\\
-(q_i-1),& U_i\simeq N_{q_i}.
\end{cases}
\]

The ordinary quiver has \(|\epsilon_i|\) arrows between \(i\) and \(i+1\),
oriented \(i\to i+1\) when \(\epsilon_i>0\), and \(i+1\to i\) when
\(\epsilon_i<0\).  The algebra is treated as a radical-square-zero algebra

\[
A(G)\cong kQ_\epsilon/J^2.
\]

The package also implements the block-line version of the separated-quiver
representation type criterion:

```python
from graph_magma_algebras import representation_type_from_signature

representation_type_from_signature((1, -1, 1))  # "finite"
representation_type_from_signature((2,))        # "tame"
representation_type_from_signature((2, -1))     # "wild"
```

In this family the only tame-infinite separated component is an isolated
Kronecker component \(\widetilde A_1\).

## Important fix: indecomposability

The notebook used the correct criterion

\[
M\text{ indecomposable}\quad\Longleftrightarrow\quad
\operatorname{End}_A(M)\text{ has no non-trivial idempotents}.
\]

This repackaged version restores that criterion:

```python
M.is_indecomposable()
M.is_Indecomposable()  # notebook-compatible alias
```

The weaker test

\[
\dim_k\operatorname{End}_A(M)=1
\]

is retained only as

```python
M.is_schurian()
```

because Schurian implies indecomposable, but the converse is false.

## Morphisms

`GMM_Morph(M,N)` computes a basis of \(\operatorname{Hom}_A(M,N)\).  For
existence questions, use the generic rank methods rather than only the basis
morphisms:

```python
H = GMM_Morph(M, N)
H.has_embedding()
H.has_surjection()
H.has_isomorphism()
```

The legacy lists `H.embeddings`, `H.surjectives`, and `H.isomorphisms` contain
basis morphisms only and are kept for backward compatibility.

## Running tests

```bash
sage -python -m pytest
```

## Packaging notes

This zip intentionally omits `.git/`, `__MACOSX/`, `.DS_Store`,
`__pycache__/`, and generated egg-info files.


## Signature analysis pipeline

Version 3 adds a combinatorial layer for the main research pipeline

\[
\bsgn(G)\ \longrightarrow\ Q_\epsilon^s\ \longrightarrow\
\text{finite/tame/wild}\ \longrightarrow\ \text{indecomposable-family blueprint}.
\]

```python
from sage.all import QQ
from graph_magma_algebras import (
    GraphMagmaAlgebra,
    analyze_signature,
    representation_type_from_signature,
)

eps = (1, -1, 2)
A = GraphMagmaAlgebra.from_signature(eps, base_ring=QQ)

A.separated_components()
A.representation_type()
A.projective_layer_table()
A.injective_layer_table()
A.indecomposable_family_blueprint()

analysis = analyze_signature(eps)
analysis.as_dict()
```

The representation type test is computed directly from the signature in
linear time.  In this block-line family the tame infinite case is exactly the
case where isolated Kronecker components occur in the separated quiver; all
other non-Dynkin/non-Kronecker weighted separated paths are marked wild.

The new `LoewyTwoModuleData` class stores modules over \(kQ/J^2\) by top
spaces, radical spaces and arrow maps.  It can translate this data back into
`GraphMagmaModule` action matrices:

```python
from graph_magma_algebras import LoewyTwoModuleData

C = A.separated_components()[0]
L = LoewyTwoModuleData.from_interval_support(A, C.vertices)
M = L.to_graph_magma_module()
```

This is the intended bridge for later explicit construction of uniserial
modules and Kronecker families.
