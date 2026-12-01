# Computations for Permutation algebras in fusion categories and weak group-theoreticity

The five programs and original reference logs are unchanged from version 17.
Version 21 reran all five programs and all three supplementary audits from
scratch with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. The fresh complete
outputs and a source/output hash and comparison record are in
[../audit/round21/](../audit/round21/). The exact subgroup, divisibility and
audit outputs match the retained results; the numerical example logs agree
after removal of printed elapsed times. No numerical values were normalized.
The comparison record details these comparisons.

Run the reproduction programs sequentially with Python 3. The numerical
programs require NumPy; the degree-eight calculation also requires SciPy.

| Program | What it checks | Arithmetic |
| --- | --- | --- |
| fiber_functors.py | Complete subgroup lattices, all transitive subgroup classes of S5, and the relevant subgroup factorizations. | Exact integers and finite sets. |
| divisibility.py | Divisibility consequences of a specified degree of invariant agreement, under WGT. | Exact integers. |
| rank_matrices.py | Magic matrices, generation, block dimensions, row/column sums, the regular identity, and linear-span closure. | Numerical; some algebra identities are sampled. |
| adjoint_subcategory.py | Fusion multiplicities, point algebras, and adjoint-subcategory inclusions in the examples. | Numerical ranks with floating-point tolerances. |
| degree8_n7.py | Emptiness of the normalized degree-eight system for n=7, modulo 1048433. | Exact finite-field arithmetic, with bounded exact-integer accumulations. |

## Commands

From the repository or extracted manuscript root, preserve the reference
logs by writing fresh output in a separate directory:

~~~bash
mkdir -p reproduction
cd reproduction
python3 -B ../code/fiber_functors.py
python3 -B ../code/divisibility.py
python3 -B ../code/rank_matrices.py
python3 -B ../code/adjoint_subcategory.py
python3 -B ../code/degree8_n7.py > degree8_n7.out 2>&1
cd ..
~~~

The first four programs write their named .log files in the working directory.
The last calculation
can take tens of minutes and needs no input data, cached matrices, or network.

## Subgroup completeness

The subgroup enumerator starts at the trivial group and repeatedly adjoins
an outside element until the subgroup lattice closes. It assumes no bound
on the number of generators. It obtains 30 subgroups of S4, 59 of A5, and
156 of S5. It computes every transitive conjugacy class of S5 and matches
the five named candidates by explicit conjugation.

Fiber-functor counts use the elementary cohomology facts stated in the
manuscript and script; arbitrary Schur multipliers are not computed.

## Numerical checks

The two numerical programs supplement the theoretical constructions.
The least-squares step in rank_matrices.py verifies only numerical
linear-span closure, not nonnegative integral fusion coefficients.
The intertwiner calculation in adjoint_subcategory.py also uses
numerical ranks. Neither is an exact certificate.

The example programs label the dihedral group of order `2k` as `Dk`; the
manuscript labels the same group as `D_{2k}`. Thus the program labels `D4`,
`D5`, and `D6` mean the groups denoted `D8`, `D10`, and `D12` in the paper.

The manuscript uses the reversed tensor category Rep(H^cop); reversal
preserves the adjoint and point-generated fusion subcategories computed
by adjoint_subcategory.py.

## Degree eight at seven points

The original and fresh version-21 full runs agree on sector dimensions (13, 10, 12, 10),
the chain 45 -> 25 -> 13 -> 0, cubic gap 67 after all 128 final triple
configurations, and quartic rank 1,820 on 1,820 columns.
The method adapts Claude and Teo's published tyson.py. Their degree-at-most-seven
result and exact half-turn theorem are used by reference.
See README_degree8.txt for the system, arithmetic bounds, and reproduction notes.

Every row printed by divisibility.py is conditional on its stated degree of
agreement; that program does not prove agreement.
The manuscript proves degree-eight agreement at n=7, makes no such claim
at n=6, and keeps the n=8 degree-eight entry conditional.
