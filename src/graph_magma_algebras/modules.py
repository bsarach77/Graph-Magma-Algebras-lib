"""Modules over graph magma algebras.

The notebook version used the correct mathematical criterion

    M indecomposable  <=>  End_A(M) has no non-trivial idempotents.

This module keeps that criterion as the default.  The previous package-level
Schurian shortcut is retained only as ``is_schurian``.
"""

from __future__ import annotations

from itertools import product
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from ._sage import (
    Matrix,
    PolynomialRing,
    SR,
    VectorSpace,
    block_diagonal_matrix,
    block_matrix,
    identity_matrix,
    matrix,
    solve,
    vector,
    zero_matrix,
)
from .elements import AlgebraElement


class GraphMagmaModule:
    """Finite-dimensional left or right module over a graph magma algebra.

    The action is stored by matrices for the vertex generators.  Vectors are
    column vectors.  In the left-module case the matrix for a generator ``g`` is
    the map ``m |-> g m``; in the right-module case it is ``m |-> m g``.
    """

    def __init__(
        self,
        algebra: Any,
        scalar_mults: Dict[str, Any],
        right_module: bool = False,
        basis_labels: Optional[Sequence[str]] = None,
        dimension: Optional[int] = None,
        validate: bool = False,
    ):
        self.algebra = algebra
        self.right_module = bool(right_module)

        if scalar_mults:
            dims = {(A.nrows(), A.ncols()) for A in scalar_mults.values()}
            if len(dims) != 1:
                raise ValueError("All action matrices must have the same dimensions.")
            nrows, ncols = next(iter(dims))
            if nrows != ncols:
                raise ValueError("Action matrices must be square.")
            self.dimension = int(nrows)
        else:
            # This occurs for the field algebra attached to the empty graph.
            if dimension is not None:
                self.dimension = int(dimension)
            elif basis_labels is not None:
                self.dimension = len(basis_labels)
            else:
                raise ValueError(
                    "scalar_mults is empty; provide dimension or basis_labels."
                )

        self.vector_space = VectorSpace(algebra.base_ring, self.dimension)

        # Fill missing generator actions with zero matrices.  This makes module
        # construction robust for isolated or empty generator lists.
        self.scalar_mults: Dict[str, Any] = {}
        for name in algebra.vertex_names:
            if name in scalar_mults:
                self.scalar_mults[name] = scalar_mults[name].change_ring(algebra.base_ring)
            else:
                self.scalar_mults[name] = zero_matrix(algebra.base_ring, self.dimension, self.dimension)

        self.basis = list(self.vector_space.basis())
        self.basis_labels = list(basis_labels or [f"u{i}" for i in range(self.dimension)])

        if validate:
            self.validate_action(raise_on_error=True)

    def __repr__(self) -> str:
        side = "right" if self.right_module else "left"
        return f"GraphMagmaModule(dim={self.dimension}, side='{side}')"

    # ------------------------------------------------------------------
    # Basic action and validation
    # ------------------------------------------------------------------
    def action_matrix(self, algebra_element: Any):
        """Matrix of the action of an arbitrary algebra element."""
        e = self.algebra.element(algebra_element)
        R = self.algebra.base_ring
        A = e.coeffs[0] * identity_matrix(R, self.dimension)
        for i, coeff in enumerate(e.coeffs[1:]):
            if coeff != 0:
                A += coeff * self.scalar_mults[self.algebra.vertex_names[i]]
        return A

    def act_on(self, algebra_element: Any, v):
        return self.action_matrix(algebra_element) * self.vector_space(v)

    def validate_action(self, raise_on_error: bool = False) -> bool:
        """Check the generator relations ``A_u A_v = A_{uv}``.

        For right modules the order of composition is reversed:

            (m u) v = m (uv).

        Hence the checked relation is ``A_v A_u = A_{uv}`` in the right-module
        case and ``A_u A_v = A_{uv}`` in the left-module case.
        """
        names = self.algebra.vertex_names
        ok = True
        errors: List[str] = []
        for i, left in enumerate(names):
            for j, right in enumerate(names):
                prod_index = self.algebra.graph_magma.product_index(i, j)
                if prod_index is None:
                    expected = zero_matrix(self.algebra.base_ring, self.dimension, self.dimension)
                else:
                    prod_name = names[prod_index]
                    expected = self.scalar_mults[prod_name]
                if self.right_module:
                    actual = self.scalar_mults[right] * self.scalar_mults[left]
                else:
                    actual = self.scalar_mults[left] * self.scalar_mults[right]
                if actual != expected:
                    ok = False
                    errors.append(f"relation failed for {left}*{right}={prod_name}")
        if raise_on_error and not ok:
            raise ValueError("Invalid module action: " + "; ".join(errors[:5]))
        return ok

    # ------------------------------------------------------------------
    # Standard constructions
    # ------------------------------------------------------------------
    def dualize(self):
        """Return the vector-space dual module.

        The side is flipped: the dual of a right module is a left module and
        conversely.
        """
        dual_actions = {name: A.transpose() for name, A in self.scalar_mults.items()}
        return GraphMagmaModule(
            self.algebra,
            dual_actions,
            right_module=not self.right_module,
            basis_labels=[f"d{i}" for i in range(self.dimension)],
        )

    def direct_sum(self, other: "GraphMagmaModule"):
        if self.algebra is not other.algebra:
            raise TypeError("Direct sums require modules over the same algebra object.")
        if self.right_module != other.right_module:
            raise TypeError("Cannot directly sum a left module with a right module.")
        actions = {}
        for name in self.algebra.vertex_names:
            actions[name] = block_diagonal_matrix([self.scalar_mults[name], other.scalar_mults[name]])
        return GraphMagmaModule(
            self.algebra,
            actions,
            right_module=self.right_module,
            basis_labels=self.basis_labels + other.basis_labels,
        )

    def submodule(self, generators: Sequence[Any]):
        """Return the submodule generated by the given ambient vectors."""
        if not generators:
            raise ValueError("At least one generator is required for a nonzero submodule.")
        V = self.vector_space
        gens = [V(g) for g in generators]
        W = V.span(gens)
        changed = True
        while changed:
            new_gens = list(W.basis())
            for v in W.basis():
                for A in self.scalar_mults.values():
                    new_gens.append(A * v)
            W_new = V.span(new_gens)
            changed = W_new.dimension() != W.dimension()
            W = W_new

        B = list(W.basis())
        C = matrix(self.algebra.base_ring, B).transpose()
        actions = {}
        for name, A in self.scalar_mults.items():
            cols = [C.solve_right(A * b) for b in B]
            actions[name] = matrix(self.algebra.base_ring, cols).transpose()
        return GraphMagmaModule(
            self.algebra,
            actions,
            right_module=self.right_module,
            basis_labels=[f"w{i}" for i in range(len(B))],
        )

    def socle_basis(self) -> List[Any]:
        """Basis for the socle as the annihilator of the Jacobson radical."""
        J = self.algebra.jacobson_radical_basis()
        if not J:
            return list(self.vector_space.basis())
        mats = [self.action_matrix(x) for x in J]
        stacked = block_matrix([[A] for A in mats])
        return list(stacked.right_kernel().basis())

    def get_socle(self, info: bool = True):  # notebook compatibility
        soc = self.socle_basis()
        if info:
            print("The socle is spanned by:", soc)
        return soc

    def multiplication_table(self) -> List[List[str]]:
        rows = [["*"] + self.basis_labels]
        for name in self.algebra.vertex_names:
            row = [name]
            A = self.scalar_mults[name]
            for i in range(self.dimension):
                row.append(str(A.column(i)))
            rows.append(row)
        return rows

    def getMultiplicationTable(self, return_table: bool = False):  # notebook compatibility
        rows = self.multiplication_table()
        if not rows:
            return [] if return_table else None
        widths = [max(len(str(row[i])) for row in rows) for i in range(len(rows[0]))]
        for row in rows:
            print(" | ".join(str(x).ljust(widths[i]) for i, x in enumerate(row)))
        if return_table:
            return rows

    # ------------------------------------------------------------------
    # Hom and endomorphism algebra
    # ------------------------------------------------------------------
    def hom_basis_to(self, target: "GraphMagmaModule") -> List[Any]:
        from .morphisms import GraphMagmaModuleMorphismSpace

        return GraphMagmaModuleMorphismSpace(self, target).basis

    def endomorphism_basis(self) -> List[Any]:
        return self.hom_basis_to(self)

    def getEndoBasis(self):  # notebook compatibility
        return self.endomorphism_basis()

    def _matrix_coordinates_in_end_basis(self, M, end_basis=None):
        R = self.algebra.base_ring
        E = list(end_basis or self.endomorphism_basis())
        if not E:
            raise ValueError("Endomorphism basis is empty.")
        V = VectorSpace(R, self.dimension * self.dimension)
        W = V.subspace([V(e.list()) for e in E])
        return W.coordinate_vector(V(M.list()))

    def identity_endomorphism_coordinates(self, end_basis=None):
        I = identity_matrix(self.algebra.base_ring, self.dimension)
        return self._matrix_coordinates_in_end_basis(I, end_basis=end_basis)

    def endomorphism_structure_constants(self):
        """Return structure constants of ``End_A(M)`` in the computed basis.

        Output ``c`` satisfies

            E_i E_j = sum_k c[i][j][k] E_k.
        """
        E = self.endomorphism_basis()
        c = []
        for Ei in E:
            row = []
            for Ej in E:
                row.append(self._matrix_coordinates_in_end_basis(Ei * Ej, end_basis=E))
            c.append(row)
        return E, c

    def generic_endomorphism_matrix(self, var_name: str = "t"):
        """Return the generic endomorphism ``sum t_i E_i`` over a polynomial ring."""
        E = self.endomorphism_basis()
        n = len(E)
        P = PolynomialRing(self.algebra.base_ring, n, var_name)
        gens = P.gens()
        M = zero_matrix(P, self.dimension, self.dimension)
        for t, e in zip(gens, E):
            M += t * e.change_ring(P)
        return P, M

    def Endomorphism_Ring(self, symbolic: bool = False):  # notebook compatibility
        """Return the generic matrix of the endomorphism algebra.

        The original notebook printed this object.  The package returns it so it
        can be used in tests and further computations.
        """
        P, M = self.generic_endomorphism_matrix("t")
        if symbolic:
            return M.change_ring(SR)
        return M

    def idempotent_equations(self, var_name: str = "t"):
        """Polynomial equations for idempotents in ``End_A(M)``.

        If ``e=sum t_i E_i``, the equations are the coordinates of ``e^2-e``.
        """
        E, c = self.endomorphism_structure_constants()
        n = len(E)
        P = PolynomialRing(self.algebra.base_ring, n, var_name)
        t = P.gens()
        eqs = []
        for k in range(n):
            sq = P(0)
            for i in range(n):
                for j in range(n):
                    sq += t[i] * t[j] * P(c[i][j][k])
            eqs.append(sq - t[k])
        return P, tuple(eqs)

    @staticmethod
    def _ideal_is_unit(I) -> bool:
        try:
            return bool(I.is_one())
        except Exception:
            pass
        try:
            gb = list(I.groebner_basis())
            return len(gb) == 1 and gb[0].is_one()
        except Exception:
            return False

    def has_nontrivial_idempotent_absolute(self) -> bool:
        """Detect nontrivial idempotents over the algebraic closure.

        This uses Rabinowitsch-style inequations.  It returns ``True`` iff the
        polynomial system ``e^2=e, e!=0, e!=1`` is nonempty over an algebraic
        closure of the base field.  For algebraically closed base fields this is
        the desired indecomposability test.
        """
        E, c = self.endomorphism_structure_constants()
        n = len(E)
        if n <= 1:
            return False

        id_coords = list(self.identity_endomorphism_coordinates(end_basis=E))

        # For e != 0 and e != 1, some coordinate t_j is nonzero and some
        # coordinate t_l-id_l is nonzero.  We check all pairs (j,l).
        for j in range(n):
            for l in range(n):
                names = [f"t{i}" for i in range(n)] + ["u", "v"]
                P = PolynomialRing(self.algebra.base_ring, names)
                gens = P.gens()
                t = gens[:n]
                u, v = gens[n], gens[n + 1]
                eqs = []
                for k in range(n):
                    sq = P(0)
                    for a in range(n):
                        for b in range(n):
                            sq += t[a] * t[b] * P(c[a][b][k])
                    eqs.append(sq - t[k])
                eqs.append(u * t[j] - 1)
                eqs.append(v * (t[l] - P(id_coords[l])) - 1)
                I = P.ideal(eqs)
                if not self._ideal_is_unit(I):
                    return True
        return False

    def idempotents_by_enumeration(self, max_elements: int = 100000):
        """Enumerate idempotents when the base field is finite and small."""
        R = self.algebra.base_ring
        try:
            is_finite = bool(R.is_finite())
        except Exception:
            is_finite = False
        if not is_finite:
            raise NotImplementedError("Enumeration is only available over finite fields.")

        E = self.endomorphism_basis()
        q = int(R.cardinality())
        total = q ** len(E)
        if total > max_elements:
            raise ValueError(f"Enumeration would require {total} elements.")

        zero = zero_matrix(R, self.dimension, self.dimension)
        out = []
        elements = list(R)
        for coeffs in product(elements, repeat=len(E)):
            M = zero
            for a, e in zip(coeffs, E):
                if a != 0:
                    M = M + a * e
            if M * M == M:
                out.append(M)
        return out

    def is_schurian(self) -> bool:
        """Return whether ``dim End_A(M)=1``.

        This is only a sufficient certificate for indecomposability, not the
        definition.
        """
        return len(self.endomorphism_basis()) == 1

    def is_absolutely_indecomposable(self) -> bool:
        """Return indecomposability after extension to an algebraic closure."""
        return self.is_indecomposable(absolute=True)

    def is_indecomposable_by_endomorphism_rank(self) -> bool:
        """Backward-compatible Schurian shortcut.

        Deprecated for mathematical decisions; use ``is_indecomposable``.
        """
        return self.is_schurian()

    def is_indecomposable(
        self,
        absolute: bool = True,
        method: str = "idempotents",
        max_enumerate: int = 100000,
    ) -> bool:
        """Return whether the module is indecomposable.

        Parameters
        ----------
        absolute:
            If ``True`` use the algebraic-closure idempotent test.  This matches
            the usual algebraically closed field setting.  If ``False`` and the
            base field is finite, enumerate base-field idempotents.
        method:
            ``"idempotents"`` for the local endomorphism criterion or
            ``"schur"`` for the quick Schurian certificate.
        """
        if method == "schur":
            return self.is_schurian()
        if self.is_schurian():
            return True
        if not absolute:
            try:
                idem = self.idempotents_by_enumeration(max_elements=max_enumerate)
                Z = zero_matrix(self.algebra.base_ring, self.dimension, self.dimension)
                I = identity_matrix(self.algebra.base_ring, self.dimension)
                return all(E == Z or E == I for E in idem)
            except NotImplementedError:
                raise NotImplementedError(
                    "Base-field idempotent solving is implemented by enumeration only "
                    "for finite fields.  Use absolute=True for the Groebner test."
                )
        return not self.has_nontrivial_idempotent_absolute()

    def is_Indecomposable(self, reason: bool = False, get_info: bool = False, symbolic: bool = False):
        """Notebook-compatible wrapper for ``is_indecomposable``.

        Unlike the earlier packaged version, this uses the local endomorphism
        criterion, not merely ``dim End=1``.
        """
        result = self.is_indecomposable(absolute=True)
        if reason:
            if result:
                print("The module is indecomposable: End_A(M) has no non-trivial idempotent.")
            else:
                print("The module is decomposable: End_A(M) has a non-trivial idempotent over the algebraic closure.")
        if get_info:
            P, eqs = self.idempotent_equations()
            return {
                "indecomposable": result,
                "endomorphism_basis": self.endomorphism_basis(),
                "idempotent_ring": P,
                "idempotent_equations": eqs,
            }
        return result

    def getProjectionRelations(self, printable: bool = False):
        P, eqs = self.idempotent_equations()
        if printable:
            print("Idempotent equations in", P)
            for e in eqs:
                print(e)
        return list(eqs)

    def projections(self, printable: bool = False, max_elements: int = 100000):
        """Return idempotents when they can be enumerated exactly."""
        idem = self.idempotents_by_enumeration(max_elements=max_elements)
        if printable:
            for E in idem:
                print(E)
        return idem

    def symbolic_matrix(self, m, n, var_name: str = "x"):
        var_list = [f"{var_name}{i}{j}" for i in range(m) for j in range(n)]
        variables = SR.var(var_list)
        return Matrix(SR, m, n, variables)
