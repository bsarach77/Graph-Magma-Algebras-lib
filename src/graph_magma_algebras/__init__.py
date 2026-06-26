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

from .graph import GraphMagma, graphMagma, graph_magma_from_signature
from .algebra import GraphMagmaAlgebra, GraphMagmaAlg, QuiverData, algebra_from_signature, two_value_magma_algebra_from_signature
from .modules import GraphMagmaModule
from .morphisms import GraphMagmaModuleMorphismSpace, GMM_Morph
from .utils import get_coordinates, direct_sum_of_modules, get_direct_sum_of_list
from .loewy import LoewyTwoModuleData, SeparatedQuiverRepresentation
from .signature import (
    IndecomposableFamilyDescriptor,
    SeparatedComponent,
    SeparatedQuiverData,
    SignatureAnalysis,
    analyze_signature,
    alternating_components,
    block_signature,
    blocks_from_signature,
    dual_signature,
    indecomposable_family_blueprint,
    injective_coradical_multiplicities,
    injective_layer_table,
    projective_layer_table,
    projective_radical_multiplicities,
    representation_type_from_signature,
    representation_type_witness,
    separated_components_from_signature,
    separated_quiver_from_signature,
)

__all__ = [
    "GraphMagma",
    "graphMagma",
    "graph_magma_from_signature",
    "GraphMagmaAlgebra",
    "GraphMagmaAlg",
    "GraphMagmaModule",
    "GraphMagmaModuleMorphismSpace",
    "GMM_Morph",
    "QuiverData",
    "get_coordinates",
    "direct_sum_of_modules",
    "get_direct_sum_of_list",
    "LoewyTwoModuleData",
    "SeparatedQuiverRepresentation",
    "IndecomposableFamilyDescriptor",
    "SeparatedComponent",
    "SeparatedQuiverData",
    "SignatureAnalysis",
    "block_signature",
    "dual_signature",
    "alternating_components",
    "separated_quiver_from_signature",
    "separated_components_from_signature",
    "representation_type_from_signature",
    "algebra_from_signature",
    "two_value_magma_algebra_from_signature",
    "blocks_from_signature",
    "representation_type_witness",
    "projective_radical_multiplicities",
    "injective_coradical_multiplicities",
    "projective_layer_table",
    "injective_layer_table",
    "indecomposable_family_blueprint",
    "analyze_signature",
]
