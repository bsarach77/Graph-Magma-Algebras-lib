"""Graph magma algebras over finite block-decomposed graphs.

Main classes
------------
``GraphMagma``
    Graph magma induced by a sequence of ``K`` and ``N`` blocks.
``GraphMagmaAlgebra``
    Finite-dimensional two-value graph magma algebra.
``GraphMagmaModule``
    Finite-dimensional module via action matrices.
``GraphMagmaModuleMorphismSpace``
    Hom-space computation between modules.

Notebook compatibility aliases ``graphMagma``, ``GraphMagmaAlg`` and
``GMM_Morph`` are also exported.
"""

from .graph import GraphMagma, graphMagma
from .algebra import GraphMagmaAlgebra, GraphMagmaAlg, QuiverData
from .modules import GraphMagmaModule
from .morphisms import GraphMagmaModuleMorphismSpace, GMM_Morph
from .utils import get_coordinates, direct_sum_of_modules, get_direct_sum_of_list

__all__ = [
    "GraphMagma",
    "graphMagma",
    "GraphMagmaAlgebra",
    "GraphMagmaAlg",
    "GraphMagmaModule",
    "GraphMagmaModuleMorphismSpace",
    "GMM_Morph",
    "QuiverData",
    "get_coordinates",
    "direct_sum_of_modules",
    "get_direct_sum_of_list",
]
