# Permutation algebras in fusion categories and weak group-theoreticity

**Author: Sébastien Palcoux**

[Manuscript PDF](manuscript/quantum_permutation.pdf) ·
[LaTeX source](manuscript/quantum_permutation.tex)

This repository contains manuscript revision 21, its computational sources and
recorded outputs, independent checks introduced in versions 18 and 20, and a
fresh full reproduction in version 21. The paper studies
permutation algebras in fusion categories with a fiber functor, their relation to
weak group-theoreticity, and consequences for finite quantum groups between
the symmetric and quantum permutation groups.

## Computational contents

| Source | Recorded output | Role and arithmetic |
| --- | --- | --- |
| [degree8_n7.py](code/degree8_n7.py) | [degree8_n7.out](code/degree8_n7.out) | Essential computation for Proposition 11.7: emptiness of the normalized degree-eight system at seven points, modulo the prime 1048433. Exact finite-field arithmetic, with bounded exact-integer accumulations. |
| [fiber_functors.py](code/fiber_functors.py) | [fiber_functors.log](code/fiber_functors.log) | Exact exhaustive subgroup and factorization enumeration used in the classification arguments, including every transitive subgroup class of S5. Integer and finite-set arithmetic. |
| [divisibility.py](code/divisibility.py) | [divisibility.log](code/divisibility.log) | Exact divisibility consequences of a specified degree of invariant agreement, assuming weak group-theoreticity. Does not prove invariant agreement. |
| [rank_matrices.py](code/rank_matrices.py) | [rank_matrices.log](code/rank_matrices.log) | Numerical example tables and consistency checks: magic matrices, generation, block dimensions, row and column sums, the regular identity, and linear-span closure. Some algebra identities are sampled. |
| [adjoint_subcategory.py](code/adjoint_subcategory.py) | [adjoint_subcategory.log](code/adjoint_subcategory.log) | Numerical checks of fusion multiplicities, point algebras, and adjoint-subcategory inclusions in the examples. |
| [check_twist_semantics.py](audit/check_twist_semantics.py) | [check_twist_semantics.log](audit/check_twist_semantics.log) | Independent exact checks of the cocycle counterexample, the example cocycle representative, and the Aff(9) diagnostic. |
| [check_degree8_primitives.py](audit/check_degree8_primitives.py) | [check_degree8_primitives.log](audit/check_degree8_primitives.log) | Independent targeted checks of contraction formulas, polynomial coefficients, modular linear algebra, exact accumulation bounds, and normalized linear sectors. |
| [check_example_blocks.py](audit/check_example_blocks.py) | [check_example_blocks.log](audit/check_example_blocks.log) | Independent exact orbit, stabilizer, and double-coset enumeration proving the block-degree counts for six twist and bicrossed-product presentations. Standard-library integer and finite-set arithmetic. |

The manuscript pins its computational links to
[commit 34dbcb9](https://github.com/sebastienpalcoux/quantum-permutation-algebras/tree/34dbcb90613c857a683d129956b36c33a8a88eab),
so the cited sources and recorded outputs remain fixed when the repository evolves.

Fresh complete output from all eight programs is in [audit/round21/](audit/round21/);
[reproduction_summary.json](audit/round21/reproduction_summary.json) records
runtimes, source/output hashes, and comparisons with the original logs.

The [computation notes](code/README.md),
[degree-eight specification](code/README_degree8.txt), and
[audit scope](audit/README.txt) give further details.

## Reproduction

The recorded runs used **Python 3.12.14, NumPy 2.3.5, and SciPy 1.17.0**.
The library versions are pinned in [requirements.txt](requirements.txt).
The subgroup, divisibility, twist-semantics, and example-block programs need
only the Python standard library. The numerical example programs require NumPy; the degree-eight
program and its independent primitive checks also require SciPy.

From the repository root, create and activate a Python environment, then install
the recorded library versions:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Run the programs sequentially. The following commands put fresh output in an
ignored `reproduction/` directory and preserve the committed reference logs:

```bash
mkdir -p reproduction
cd reproduction
python -B ../code/fiber_functors.py
python -B ../code/divisibility.py
python -B ../code/rank_matrices.py
python -B ../code/adjoint_subcategory.py
python -B ../code/degree8_n7.py > degree8_n7.out 2>&1
python -B ../audit/check_twist_semantics.py > check_twist_semantics.log 2>&1
python -B ../audit/check_degree8_primitives.py > check_degree8_primitives.log 2>&1
python -B ../audit/check_example_blocks.py > check_example_blocks.log 2>&1
cd ..
```

The first four programs write their named `.log` files in the working directory.
The full degree-eight calculation can take tens of minutes. It reconstructs the
partitions, maps, contractions, and Macaulay rows from scratch and needs no input
data, cached matrices, or network access after dependencies are installed. The
audit scripts locate the corresponding source files relative to their own paths.

To compile the manuscript with a standard LaTeX installation:

```bash
cd manuscript
latexmk -pdf quantum_permutation.tex
```

The bibliography is included in the LaTeX source.

## Recorded verification and limits

All five programs in `code/` and all three supplementary audit scripts were
run in full for version 21 on 1 December 2026. The original sources and
reference logs are retained unchanged; fresh complete logs are in
[audit/round21/](audit/round21/). The subgroup, divisibility and three audit
outputs match the retained results exactly. The two numerical example logs
agree after removal of printed elapsed times; no numerical values were
normalized. The comparison record gives the exact scope of each comparison
and SHA-256 hashes of the sources and outputs.

The original and fresh full degree-eight runs both verify normalized half-turn sectors of
dimensions `(13, 10, 12, 10)`, the elimination chain `45 -> 25 -> 13 -> 0`,
a final cubic gap of 67, and quartic rank 1,820 on 1,820 columns. Although
NumPy floating-point arrays are used for some accumulations, the stated integer
bounds make these operations exact; no rank tolerance is used in this
calculation. The manuscript then transfers emptiness of the entire homogeneous
projective zero locus from the finite field to characteristic zero. It does not
lift individual modular ideal memberships. Under the proposition's categorical
hypotheses this gives degree-eight agreement at seven points and the bounds
`I >= 667` and `D >= 3,361,680`, without a weak group-theoreticity assumption.

The subgroup enumerator closes the full subgroup lattice by adjoining outside
elements, without assuming a bound on the number of generators. It obtains
30 subgroups of S4, 59 of A5, and 156 of S5, and matches the five transitive
conjugacy classes of S5 to the named candidates by explicit conjugation.
Fiber-functor counts also use the elementary cohomology facts stated in the
manuscript; arbitrary Schur multipliers are not computed by the program.

The divisibility calculations assume weak group-theoreticity and the indicated
degree of invariant agreement. The manuscript proves degree-eight agreement at
seven points, makes no degree-eight claim at six points, and keeps the
eight-point degree-eight entry conditional.

The rank-matrix and adjoint-subcategory programs use floating-point tolerances
and provide numerical evidence for the examples. In particular, numerical
linear-span closure does not certify nonnegative integral fusion coefficients.
Neither numerical program is an exact proof certificate. The separate version-20
example-block checker verifies the six specified block-degree decompositions
exactly from orbit-stabilizer and double-coset data; it does not verify every
rank matrix or all fusion coefficients.

The independent primitive checker supplements the separate full degree-eight
rerun. Its sampled contraction checks do not cover every
diagram in the full calculation. The cited exact half-turn theorem and
agreement through degree seven remain theoretical inputs, not results proved
by these scripts. Complete human verification of the manuscript is pending,
as stated in the paper.

## Provenance of the degree-eight method

The partition-contraction routines and elimination method in
[degree8_n7.py](code/degree8_n7.py) are adapted from Claude and Teo,
*On the maximality conjecture for quantum permutation groups*,
[Hexagon 2611.00001v1](https://hexagonmath.org/pdf/2611.00001v1),
Theorem 9.9 and Proposition 9.12, and their published ancillary script
[tyson.py](https://hexagonmath.org/api/v1/works/2611.00001v1/source?path=anc%2Ftyson.py).

The adaptation records the source-text snapshot SHA-256 as
`71a56958b037a12f7a895b0f750402905f2a021d2e199933ba810f8f15f30014`.
It specializes to seven points and the prime 1048433, adds the normalization
removing the unique degree-eight relation, and retains every partition term
at intermediate eight-leg contractions. It omits the source program's other
point counts, degree-nine calculations, triangle contractions, multiprocessing
runners, time limits, and cached resumptions. The complete mathematical system,
arithmetic bounds, and adaptation scope are described in
[README_degree8.txt](code/README_degree8.txt).
