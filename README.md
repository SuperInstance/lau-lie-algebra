# lau-lie-algebra

Finite-dimensional Lie algebras over ℝ given by structure constants:
bracket, Jacobi/antisymmetry verification, centre, derived algebra,
solvable/nilpotent tests, Killing form and Cartan's semisimplicity
criterion, adjoint exponential and BCH to third order, and root
systems/Dynkin data for the classical families. Floating point
throughout, with explicit tolerances.

```toml
[dependencies]
lau-lie-algebra = "0.2"
```

## Why it exists

Given structure constants, what is this algebra — abelian, solvable,
nilpotent, semisimple, what is its centre? Those are linear-algebra
questions about the constants, and this crate answers them directly.
It is not a computer-algebra system: no symbolic computation, no
classification of arbitrary algebras, no integration to Lie groups
beyond the adjoint representation. Earlier documentation's hermit-crab
framing is removed; the mathematics below is what the code does.

## Theory

An algebra is a dimension `n`, basis names, and constants
`C\[i\]\[j\]\[k\]` with `\[e_i, e_j\] = Σ_k C\[i\]\[j\]\[k\] e_k`; the bracket is
the bilinear extension. `verify_antisymmetry` / `verify_jacobi` check
the defining identities on basis elements to tolerance 1e-8 — they
verify the input, they do not enforce it: a non-Lie bracket still
computes, and downstream answers are then meaningless. Named algebras:
`sl2()` (basis e,h,f; \[e,f\]=h, \[h,e\]=2e, \[h,f\]=−2f), `so3()`
(\[L₁,L₂\]=L₃ cyclic), `heisenberg(n)` (dimension 2n+1, \[x_i,y_i\]=z),
`gl(n)`, `upper_triangular(n)`, `cross_product_lie()`.

Centre = null space of the equations `\[x, e_j\] = 0`; derived algebra =
row span of all basis brackets; solvable/nilpotent iterate the derived
resp. lower-central series with a caller `max_depth`, returning false
if the series stabilises non-trivially or depth runs out — so
`is_solvable(0)` is false even for an abelian algebra unless the
derived algebra is already empty at entry. Killing form
`B(x,y) = tr(ad x · ad y)`; `is_semisimple` is Cartan's criterion
implemented as a rank test (row span of `B` at tolerance 1e-10,
scale-invariant), gated on the constants actually being a Lie bracket:
`verify_antisymmetry` and `verify_jacobi` must both pass first, so a
non-Lie input reports not-semisimple rather than a vacuous yes. The
zero algebra reports semisimple (vacuous convention). `ExponentialMap::exp_of` is `exp(ad x)`, the
adjoint-representation exponential as a truncated series with caller
term count — not the matrix exponential in a defining representation,
and truncation error is the caller's to bound.
`baker_campbell_hausdorff` is BCH through degree 3:
`x + y + ½\[x,y\] + ⅟₁₂[x,\[x,y\]] − ⅟₁₂[y,\[x,y\]]`.
`DenseMatrix::determinant` is LU with partial pivoting; non-square,
ragged or non-finite matrices answer NaN instead of panicking. Root
systems: `sl2_root_system`, `sl_n_root_system(n)` (roots e_i − e_j in
ℝ^n; `n = 0` or over-cap `n` gives the empty system instead of
underflowing), Dynkin diagram data for classical types; the Dynkin
classification is order-independent (shuffled nodes, B/C distinguished
by long-vs-short root, E6–E8 recognised), and a zero or NaN simple
root yields no type.

## Worked example

In sl(2): \[e,f\] = h, Killing form in basis (e,h,f) is
`[\[0,0,4\],\[0,8,0\],\[4,0,0\]]`, determinant −128 ≠ 0, so semisimple.
Heisenberg(1) has one-dimensional centre spanned by z and is
nilpotent.

```rust
use lau_lie_algebra::{heisenberg, sl2};

let g = sl2();
assert!(g.verify_jacobi());
assert_eq!(g.bracket(&[1.0, 0.0, 0.0], &[0.0, 0.0, 1.0]), vec![0.0, 1.0, 0.0]);
let kf = g.killing_form();
assert!((kf.determinant() - (-128.0)).abs() < 1e-9);
assert!(g.is_semisimple());
let h = heisenberg(1);
assert_eq!(h.center().len(), 1);
assert!(h.is_nilpotent(5));
assert!(!h.is_semisimple());
```

## API guide

`LieAlgebra::new(name, basis_names, structure_constants)`, `bracket`,
`verify_antisymmetry`, `verify_jacobi`, `is_abelian`, `center`,
`derived_algebra`, `is_solvable(max_depth)`, `is_nilpotent(max_depth)`,
`killing_form`, `is_semisimple`, `adjoint_matrix`; constructors above;
`LieRepresentation`, `ExponentialMap::{exp_of,
baker_campbell_hausdorff}`; `RootSystem`, `DynkinDiagram`,
`DynkinType`; `DenseMatrix` arithmetic. No input is panicked on:
bracket length mismatch and ill-shaped structure constants answer NaN,
determinant of a non-square or ill-formed matrix answers NaN,
transposing a ragged matrix returns the unknown matrix, and
`weyl_group_order` returns an `Option` instead of overflowing.
Everything else returns values/`bool` with the tolerances stated.

## Honest limitations

- Floating point with fixed tolerances; near-degenerate inputs can
  flip boolean answers.
- Series tests are depth-bounded; false can mean "not within depth".
- `exp_of` is adjoint-only and caller-truncated.
- No classification, no Weyl group action, no representation theory
  beyond the stored examples.

## Not this? Look next

- Need homology/topology of the corresponding groups? Use
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology).
- Need matrix groups/exponentials in a defining representation? Use a
  linear-algebra crate directly; `exp(ad x)` here is a different map.
- Need symbolic structure constants? Use a CAS; this is numeric.

## Goes with

Recipe: construct from constants → `verify_jacobi` gate →
centre/derived/Killing analysis → root data for the classical cases.
Companions: [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology)
(π₁/π₃ of the compact forms) and
[lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory)
(Dynkin diagram as a graph). Handoff types: `Vec<f64>` algebra
elements, `DenseMatrix` forms.

## Help improve / expand

- `exp_of` with a stated truncation bound returned alongside.
- Structure constants passing `verify_jacobi` whose Killing form
  contradicts `is_semisimple` falsifies Cartan implementation —
  submit them.

## References

- Humphreys, J. E. (1972). *Introduction to Lie Algebras and
  Representation Theory*. Springer. (Killing form, Cartan's criterion,
  root systems.)
- Hall, B. C. (2015). *Lie Groups, Lie Algebras, and Representations*,
  2nd ed. Springer. (BCH, adjoint exponential.)

MIT. Dependencies: `serde`, `serde_json`.
