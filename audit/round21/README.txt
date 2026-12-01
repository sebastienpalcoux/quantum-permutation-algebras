FULL REPRODUCTION FOR REVISION 21 -- 1 DECEMBER 2026

All five original computation programs and all three supplementary audit
scripts were run from fresh working directories with Python 3.12.14,
NumPy 2.3.5 and SciPy 1.17.0. No input data or cached matrices were used.
The programs and original reference outputs remain unchanged in code/
and audit/ at the repository or extracted manuscript root.

This directory contains the eight fresh canonical output files:

  degree8_n7.out
  fiber_functors.log
  divisibility.log
  rank_matrices.log
  adjoint_subcategory.log
  check_twist_semantics.log
  check_degree8_primitives.log
  check_example_blocks.log

reproduction_summary.json records the runtime, exit status, source/output
SHA-256 hashes, and comparison with each retained output. It distinguishes
byte-for-byte equality from equality after removal of printed timing fields.
The numerical example logs agree after removal of elapsed times; these
programs retain their stated numerical scope.

The full degree-eight rerun reproduces sectors (13,10,12,10), the chain
45 -> 25 -> 13 -> 0, cubic gap 67 and quartic rank 1820 on 1820 columns.
This reruns the original implementation; the separate primitive audit gives
independent targeted checks. The numerical example programs remain numerical.
The exact block checker verifies the six specified block-degree decompositions,
not all fusion coefficients. The cited degree-at-most-seven and exact
half-turn theorems remain external inputs.

See ../README.txt and ../../code/README.md for commands and the precise scope.
Complete human verification of the manuscript remains pending.
