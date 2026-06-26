# Repackaging notes

This version was repackaged from `graphMagmaAlgebras.ipynb` with the notebook as
the mathematical source of truth.

## Restored / corrected

- Restored the local endomorphism-ring criterion for indecomposability:
  `M.is_indecomposable()` now tests for non-trivial idempotents in `End_A(M)`.
- Renamed the old one-dimensional endomorphism-space shortcut conceptually:
  `M.is_schurian()` is the quick Schurian certificate.
- Added module-action validation via generator relations.
- Added empty-graph / ground-field algebra support.
- Added block signature, separated quiver, alternating components, and
  finite/tame/wild representation type helpers.
- Added generic-rank Hom-space tests:
  `has_embedding`, `has_surjection`, and `has_isomorphism`.

## Still Sage-dependent

The package should be installed and tested under SageMath:

```bash
sage -python -m pip install -e .
sage -python -m pytest
```

The current execution environment used for this repackaging did not contain
SageMath, so only static Python syntax checks were performed here.


## Signature constructors

- Added `blocks_from_signature(eps, zero_kind="K")`.
- Added `GraphMagma.from_signature(eps, prefix="a", zero_kind="K")` and `graph_magma_from_signature(...)`.
- Added `GraphMagmaAlgebra.from_signature(eps, base_ring=..., zero_kind="K")`.
- Added convenience aliases `algebra_from_signature(...)` and
  `two_value_magma_algebra_from_signature(...)`.


## v3 additions

- Added the full pipeline
  `block signature -> separated quiver -> finite/tame/wild -> indecomposable-family blueprint`.
- Added `SeparatedComponent`, `IndecomposableFamilyDescriptor`, and
  `SignatureAnalysis` dataclasses.
- Added `separated_components_from_signature`, `analyze_signature`,
  `projective_layer_table`, `injective_layer_table`,
  `projective_radical_multiplicities`, and
  `injective_coradical_multiplicities`.
- Added `LoewyTwoModuleData` / `SeparatedQuiverRepresentation`, a top/radical
  arrow-map model for modules over `kQ/J^2`, with translation back to
  `GraphMagmaModule`.
- Added `GraphMagmaAlgebra` methods exposing the new pipeline:
  `separated_components`, `analyze_signature`,
  `indecomposable_family_blueprint`, `projective_layer_table`,
  and `injective_layer_table`.
