# SurgeryLab

Computational tools for simply connected surgery theory and high-dimensional manifold topology. SurgeryLab implements the algorithms behind the classification of homotopy spheres: the algebra of quadratic forms, the surgery obstruction, Hirzebruch genera, the Eells–Kuiper invariant and the order of the Kervaire–Milnor groups `bP_k`. It is a single Python module using only the standard library and exact arithmetic (`int` and `Fraction`).

Author: [Qaws320](https://github.com/Qaws320)

## Contents

1. [Quick start](#quick-start)
2. [The mathematics in brief](#the-mathematics-in-brief)
3. [What is implemented](#what-is-implemented)
4. [Worked examples](#worked-examples)
5. [Scope and limitations](#scope-and-limitations)
6. [Tests](#tests)
7. [References](#references)
8. [License](#license)

## Quick start

Requires Python 3.8 or newer. Put `surgerylab.py` in a folder and run:

```bash
python surgerylab.py bp 8                  # order of bP_8
python surgerylab.py theta7 2              # class of a Milnor sphere in Theta_7
python surgerylab.py L 3                   # Hirzebruch L-polynomials up to L_3
python surgerylab.py A 2                   # A-hat polynomials up to degree 2
python surgerylab.py sig "0 1; 1 0"        # determinant, inertia, signature
python surgerylab.py arf "0 1 0 0; 1 0 0 0; 0 0 0 1; 0 0 1 0" "1 1 1 1"
```

From Python:

```python
from surgerylab import *
signature(E8)                         # 8
arf(B, qb)                            # Arf invariant of a quadratic form over F_2
bP_order(16)                          # 8128
```

## The mathematics in brief

**Surgery.** Let `f: M -> X` be a degree-one normal map between closed manifolds of dimension `n >= 5`, with `X` simply connected. Surgery below the middle dimension makes `f` highly connected, leaving a kernel `K` in the middle homology. For `n = 2k`, `K` carries a `(-1)^k`-symmetric form with a quadratic refinement. The **surgery obstruction** `theta(f)` lies in `L_n(1)`:

| `n mod 4` | `L_n(1)` | Obstruction |
|---|---|---|
| 0 | `Z` | `(sigma(M) - sigma(X)) / 8`, the signature of the even unimodular kernel form divided by 8 |
| 2 | `Z/2` | Arf invariant of the quadratic form on the kernel |
| 1, 3 | `0` | none |

`theta(f) = 0` if and only if `f` is normally bordant to a homotopy equivalence (Kervaire–Milnor, Browder; Wall in general). Geometrically, when the Arf invariant vanishes there is a half-rank subspace of the middle homology on which the form and its refinement are zero. Its classes are represented by embedded spheres with trivial normal bundle, and surgery on them finishes the job.

**Homotopy spheres.** The group `Theta_n` of h-cobordism classes of homotopy `n`-spheres contains the subgroup `bP_{n+1}` of spheres bounding parallelizable manifolds, and `Theta_n / bP_{n+1}` embeds in the cokernel of the stable J-homomorphism. SurgeryLab computes `|bP_k|`:

- `k = 4m >= 8`: `|bP_{4m}| = 2^(2m-2) (2^(2m-1) - 1) * numerator(4 |B_(2m)| / m)`, where `B_n` are Bernoulli numbers. This is `sigma_m / 8`, where `sigma_m` is the least signature of a closed almost parallelizable `4m`-manifold. The Bernoulli numbers come from the `L`-genus and the order of the image of J.
- `k = 4m + 2`: `bP_k = 0` if there is a framed manifold of Kervaire invariant one in dimension `k`, that is `k` in `{2, 6, 14, 30, 62, 126}`, and `Z/2` otherwise.
- `k = 4`: trivial, since `Theta_3 = 0`. Odd `k`: trivial.

**Eells–Kuiper invariant.** If a homotopy 7-sphere `M` bounds a spin 8-manifold `W`, then `mu(M) = (p_1^2 - 4 sigma) / 896 mod 1` depends only on `M`. It is well defined because for closed spin `W` the quantity `(p_1^2 - 4 sigma) / 896` equals the integer `A-hat(W)`. It detects `Theta_7 = Z/28`. The unit sphere bundles of rank-4 vector bundles over `S^4` with Euler number `h + j = 1` and `p_1 = 2(h - j)` are homotopy spheres (Milnor 1956), with `mu = h(h-1)/56`. The boundary of the `E8` plumbing has `mu = -1/28` and generates `Theta_7`.

## What is implemented

| Area | Functions |
|---|---|
| Integral forms | `det` (Bareiss, exact), `inertia`, `signature`, `is_unimodular`, `is_even`, `direct_sum`, `E8`, `HYPERBOLIC`, `classify_unimodular` |
| Forms over `F_2` | `bil`, `qval`, `symplectic_basis`, `arf`, `arf_bruteforce`, `singular_lagrangian` |
| Genera | `bernoulli`, `genus`, `L_genus`, `A_genus`, `evaluate`, `format_poly` |
| Invariants | `eells_kuiper`, `milnor_sphere_mu`, `theta7_class` |
| Surgery | `bP_order`, `surgery_obstruction` |

**Algorithms in some detail.**

- *Inertia.* Congruence diagonalization over `Q`. When every remaining diagonal entry is zero, the basis change `e_i -> e_i + e_j` produces a pivot. By Sylvester's law of inertia the signs of the pivots give `(n_+, n_-)`, and the leftover vectors give the radical.
- *Classification.* An indefinite unimodular lattice is determined by its rank, signature and type (Milnor–Husemoller, Ch. II): odd means `p<1> + q<-1>`, even means `k E8 + l H` with `sigma = 8k`. Definite lattices (such as `E8` itself) are not determined by these invariants, and the code says so.
- *Arf invariant.* Build a symplectic basis `(a_i, b_i)` by Gram–Schmidt over `F_2`, then `Arf(q) = sum q(a_i) q(b_i) mod 2`. `arf_bruteforce` computes it independently as the majority value of `q`.
- *Singular Lagrangian.* Pairs with `q(a) q(b) = 0` contribute one isotropic vector. Pairs with `q(a) = q(b) = 1` are combined two at a time into `a_1 + a_2` and `b_1 + b_2`, which satisfy `q = 0` and are orthogonal. The count of bad pairs has the parity of the Arf invariant, so the procedure succeeds exactly when `Arf = 0`.
- *Genera.* For a characteristic series `Q(z) = sum q_n z^n`, the multiplicative sequence is `prod Q(z_i)` in the elementary symmetric functions `p_i = e_i(z)`. The code computes `log Q`, rewrites the power sums `P_n` in terms of `p_i` by Newton's identities, and exponentiates in the graded ring `Q[p_1, ..., p_K]`. `L` uses `sqrt(z)/tanh(sqrt(z))` and `A-hat` uses `(sqrt(z)/2)/sinh(sqrt(z)/2)`.

## Worked examples

All outputs are from the shipped code.

```
$ python surgerylab.py bp 8
28
$ python surgerylab.py bp 12
992
$ python surgerylab.py bp 16
8128
$ python surgerylab.py bp 20
261632
$ python surgerylab.py bp 10
2
```

These match the known orders of `bP_8, bP_12, bP_16, bP_20` and `bP_10`.

```
$ python surgerylab.py L 3
L_1 = 1/3*p1
L_2 = -1/45*p1^2 + 7/45*p2
L_3 = 2/945*p1^3 + -13/945*p1*p2 + 62/945*p3

$ python surgerylab.py A 2
A_2 = 7/5760*p1^2 + -1/1440*p2
```

The test suite checks that `A-hat_2 = (p_1^2 - 4 L_2) / 896`, the identity that makes the Eells–Kuiper invariant well defined.

```
$ python surgerylab.py arf "0 1 0 0; 1 0 0 0; 0 0 0 1; 0 0 1 0" "1 1 1 1"
Arf = 0 | Lagrangian: [10, 5]
$ python surgerylab.py arf "0 1 0 0; 1 0 0 0; 0 0 0 1; 0 0 1 0" "1 1 0 0"
Arf = 1 | Lagrangian: None
```

In the first form both hyperbolic planes have `q = 1` on both basis vectors, so each has Arf invariant 1, and together they have Arf invariant 0. The two Lagrangian vectors are `e_1 + e_3` and `e_0 + e_2` (bitmasks 10 and 5).

**Exotic spheres.** `theta7_class(h)` returns `h(h-1)/2 mod 28`, the class of the Milnor sphere with parameter `h`. Only 16 of the 28 classes arise this way, which agrees with a result of Eells and Kuiper. The `E8` plumbing, via `eells_kuiper(0, 8)`, gives `27/28` of order 28 (equal to `bP_order(8)`), and so generates all of `Theta_7`.

**Surgery obstruction.** `surgery_obstruction(8, direct_sum(E8, E8))` returns `2`, and a kernel form isometric to `E8 + 2H` returns `1`. In dimension `4m + 2`, a Kervaire form with Arf invariant 1 gives `1`, and `singular_lagrangian` returns `None` for it.

## Scope and limitations

- **Simply connected only.** Wall's groups `L_n(Z[pi])` for nontrivial fundamental groups are not implemented. The simply connected case reduces to signatures and Arf invariants, which is what the code computes.
- **The kernel form is an input.** SurgeryLab does not compute it from a manifold, since that needs a geometric model. It takes the kernel form (or `(B, q)` over `F_2`) and performs the algebra.
- **`Theta_n` itself is not computed.** Only the subgroup `bP_{n+1}` is, because `Theta_n / bP_{n+1}` depends on the stable homotopy groups of spheres and the image of J.
- **Dimension 126.** Browder showed that a framed manifold of Kervaire invariant one can only exist in dimensions `2^j - 2`. Hill, Hopkins and Ravenel excluded `j >= 8`, which left 126 as the last open case. `KERVAIRE_DIMS` includes 126 on the strength of the 2024 announcement by Lin, Wang and Xu. Please check the paper.
- **Smooth category, dimensions `>= 5`.** Dimension 4 and the exotic `R^4` phenomena are out of scope.
- **Performance.** `arf_bruteforce` is exponential in the dimension and exists only to cross-check `arf`.

## Tests

```bash
pip install pytest
pytest -q
```

Eleven tests cover: the `E8` lattice, congruence invariance of inertia and determinant under random unimodular changes of basis, the classification of indefinite lattices, agreement of `arf` with brute force and the vanishing of `q` on the Lagrangian for random forms, the known `L` and `A-hat` polynomials, the closed formula for the leading coefficient of `L_k`, the `A-hat` identity above, the orders of `bP_k`, the Milnor spheres in `Theta_7`, and the surgery obstruction.

## References

1. M. Kervaire and J. Milnor, *Groups of homotopy spheres: I*, Annals of Mathematics 77 (1963), 504–537.
2. J. Milnor, *On manifolds homeomorphic to the 7-sphere*, Annals of Mathematics 64 (1956), 399–405.
3. J. Eells and N. Kuiper, *An invariant for certain smooth manifolds*, Annali di Matematica Pura ed Applicata 60 (1962), 93–110.
4. W. Browder, *The Kervaire invariant of framed manifolds and its generalization*, Annals of Mathematics 90 (1969), 157–186.
5. C. T. C. Wall, *Surgery on Compact Manifolds*, 2nd edition, AMS Mathematical Surveys and Monographs 69 (1999).
6. A. Ranicki, *Algebraic and Geometric Surgery*, Oxford University Press (2002).
7. J. Milnor and D. Husemoller, *Symmetric Bilinear Forms*, Springer (1973).
8. J. Milnor and J. Stasheff, *Characteristic Classes*, Princeton University Press (1974).
9. F. Hirzebruch, *Topological Methods in Algebraic Geometry*, Springer (3rd edition, 1966).
10. M. Hill, M. Hopkins and D. Ravenel, *On the nonexistence of elements of Kervaire invariant one*, Annals of Mathematics 184 (2016), 1–262.
11. W. Lin, G. Wang and Z. Xu, *On the last Kervaire invariant problem*, arXiv (2024).

Check titles, years and page numbers before citing in academic work.

## License

MIT License (see `LICENSE`). Copyright (c) 2026 Qaws320.
