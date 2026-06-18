"""SageMath import helpers.

The package is designed to be used from a SageMath Python process, for example

    sage -python -m pip install -e .

This module centralizes Sage imports and provides a clear error message when the
package is imported in an ordinary Python interpreter.
"""

from __future__ import annotations


def require_sage():
    try:
        import sage.all as sage_all  # type: ignore
        return sage_all
    except Exception as exc:  # pragma: no cover - only hit outside Sage
        raise ImportError(
            "graph_magma_algebras requires SageMath. Install and run it with "
            "`sage -python`, for example: `sage -python -m pip install -e .`."
        ) from exc


sage = require_sage()

# Re-export the Sage objects used in the code. Keeping them here avoids repeated
# fragile imports from low-level Sage modules.
QQ = sage.QQ
SR = sage.SR
ZZ = sage.ZZ
Matrix = sage.Matrix
matrix = sage.matrix
vector = sage.vector
identity_matrix = sage.identity_matrix
zero_matrix = sage.zero_matrix
block_matrix = sage.block_matrix
block_diagonal_matrix = sage.block_diagonal_matrix
VectorSpace = sage.VectorSpace
PolynomialRing = sage.PolynomialRing
DiGraph = sage.DiGraph
var = sage.var
flatten = sage.flatten
latex = sage.latex
solve = sage.solve
