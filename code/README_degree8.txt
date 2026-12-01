DEGREE-EIGHT CHECK AT n = 7

Run from the repository or extracted manuscript root, preserving the
reference log by writing fresh output to a separate directory:

    mkdir -p reproduction
    cd reproduction
    python3 -B ../code/degree8_n7.py > degree8_n7.out 2>&1
    cd ..

Requirements: Python 3, NumPy and SciPy. The recorded run used Python 3.12.14,
NumPy 2.3.5 and SciPy 1.17.0. No input files, cached matrices or internet
access are required. The script reconstructs every partition, linear map,
contraction polynomial and Macaulay row it uses.

Version 21 repeated the full calculation from scratch. The fresh complete
output is ../audit/round21/degree8_n7.out; reproduction_summary.json in that
directory records the source/output hashes, runtime and comparison with the
original log. Both runs give 45 -> 25 -> 13 -> 0 and final quartic rank
1820 on 1820 columns.

SOURCE AND SCOPE

The partition-contraction routines and elimination method are adapted from
Claude and Teo, "On the maximality conjecture for quantum permutation
groups", Hexagon 2611.00001v1, Theorem 9.9 and Proposition 9.12, and their
published ancillary script:
https://hexagonmath.org/api/v1/works/2611.00001v1/source?path=anc%2Ftyson.py

The source-text snapshot used for the adaptation has SHA-256
71a56958b037a12f7a895b0f750402905f2a021d2e199933ba810f8f15f30014.

The adaptation is specific to n=7 and p=1048433. It adds the normalization
which removes the unique degree-eight relation. It retains every partition
term at intermediate eight-leg contractions. It omits the original program's
other values of n, degree-nine calculations, triangle contractions,
multiprocessing runners, time limits and cached resumptions.

The exact half-turn theorem is USED BY REFERENCE, not reproved or rerun.
The general agreement through degree seven is also used by reference.
The script starts with the linear kernel and the half-turn constraint, then
reruns the complete normalized elimination at n=7 from scratch. It makes no
degree-eight claim at n=6 and does not check other n or other primes.

WHAT THE SCRIPT COMPUTES

1. All 4140 partitions of eight legs, including 2710 crossing partitions.
2. The linear kernel of deletion and adjacent-merge crossing coordinates,
   decomposed by cyclic rotation; every leg is checked independently.
3. The rotation orbit of {{1,3},{2,4},{5},{6},{7},{8}} and its sum L.
   The crossing part r of the all-distinct Mobius relation satisfies L(r)=8.
   Imposing L=0 removes exactly one rotation-fixed direction.
4. The normalized half-turn sectors (characters 0,2,4,6), of dimensions
   (13,10,12,10), and their successive contraction constraints.
5. The 45 -> 25 -> 13 -> 0 elimination: coordinate cubes implied by
   quadratic multiples, then by triple contractions, followed by full rank
   of the degree-four Macaulay matrix on the final thirteen coordinates.

The first triple contraction keeps all 4140 eight-leg partitions, including
noncrossing terms. Projection to crossing coordinates occurs only at the
final output, of degree between four and seven; partition tensors are
independent in these degrees at n=7. The symmetrized implementation yields
twice each cubic contraction polynomial, a harmless unit factor modulo p.

THE ORIGINAL HOMOGENEOUS SYSTEM

The underlying system has all 2710 crossing coefficients as coordinates.
Its integral equations are the normalization L=0, all deletion and adjacent
merge crossing constraints, the half-turn condition (R^4-I)x=0, and all
quadratic/triple contraction equations selected by the deterministic code,
together with their eight simultaneous cyclic rotations. Every selected
diagram is interpreted on the ORIGINAL crossing vector, including diagrams
selected at a later elimination step; the program evaluates its restriction
after previously forced coordinates are zero. Thus Fourier components used
in the modular calculation belong to the corresponding reduced ideal.

A ribbon configuration (s,t,j,o1,o2) joins j consecutive legs on one tensor,
starting at s, to j reversed consecutive legs on the other, starting at t.
The two bits specify which joined endpoints remain as output legs; closed
components contribute n. The functions outs_g and triple_family specify
all diagrams and their ordering. Triple configurations are shuffled by a
local generator with fixed seed 8, then processed in batches of eight,
round-robin over their first ribbons.

At each elimination step, a coordinate cube lying in the modular ideal
forces that coordinate to vanish over every extension field. The last full
Macaulay rank forces every degree-four monomial, in particular every fourth
power, to vanish. Consequently the entire homogeneous projective zero
locus over the algebraic closure of F_p is empty. The manuscript transfers
this EMPTINESS using properness over Z localized at p. It does not transfer
individual modular coordinate-cube or coordinate-fourth-power memberships
to characteristic zero.

EXACT ARITHMETIC

All arithmetic is modulo the verified prime 1048433. NumPy float64 is used
only as an exact integer accumulator. The largest cubic character block on
this path has 4089 columns, while the dense and sparse contraction sums
have at most 2710 terms (at most 60 terms when one factor may be <2p).
These sums and products are strictly below 2^53. Float32 arrays store only
integer residues or sums below 2p < 2^21. Int64 products stay below 2^63.
There is no floating-point tolerance and no numerical-rank approximation.
