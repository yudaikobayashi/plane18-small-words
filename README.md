# Small words in the binary code of a projective plane of order 18

**Not peer reviewed.** Working notes on the smallest codewords of the extended binary code of a hypothetical projective plane of order 18 (a doubly-even self-dual [344,172,20] code).

Paper: [paper/small-words.pdf](paper/small-words.pdf) (source: `paper/small-words.tex`).

## Current status: collineations (2026-12-05)

Aut Π is a 3-group of order at most 3^4 and exponent at most 9 (Theorem s34, by hand plus the enumeration in `code/sylow3/`; Theorem no27; there is no abelian collineation group of order 81, Theorem noab81), or C5, C15, or C7, or 7⋊3, or C19 (Corollary autcor; the reductions for orders 3^a·5 and 3^a·7 are by hand, the exclusion of orders 49, 57, 343 and of most types of 7⋊3 is computer-assisted). What remains open:

1. a collineation of order **5** (fixing a subplane PG(2,3)), alone or in **C15** (two of the three types of its element of order 3 remain). Larger groups are excluded: a 3-group of order 27, C9 and C3² of elations by hand (Lemma tarry, Tarry's theorem), and the mixed C5 × C3² by computer (Proposition c5mix, `code/order5/c5mix/`, three independent implementations);
2. a collineation of order **7** (fixed-point-free), alone or in **7⋊3**, where the elements of order 3 must be of flag type with exactly one fixed point;
3. a collineation of order **19**; if one exists, then Aut Π = C19 exactly.

Elations with a given centre (or axis) form a group of order at most 3 with a common axis (Corollary elgroup, using Lemma hadel).

Orders of single collineations: only 1, 3, 5, 7, 9, 15, 19 remain possible. There is no collineation of order 27 (Theorem no27, computer, two independent programs in `code/order27/`; it reduces via Proposition ord27 and Lemma seq27 to sequences of length 9 over 6 symbols, of which not even 4 are compatible). For order 9, the case where g^3 is an elation and g fixes 13 points is excluded by hand (Proposition ord9f13, a short orbit count using Lemma cosets9; an earlier parity proof and computer checks in `code/order9/`).

## Results

- **Odd sets.** Every weight-24 codeword is an even set: an odd set of size n+5 would be a blocking set without lines, which Bruen's bound (n+√n+1) excludes for n > 16. This is a direct consequence of Bruen (1970); the paper also gives a counting proof.
- **Even sets.** Even sets have size divisible by 4. Two hyperovals meet in an even number of points, at most 10.
- **Even sets of size 24.**
  - Local structure: lines meet the set in 0, 2, 4 or 6 points, and the 4-point lines form a 4-regular graph.
  - Exactly three 6-point lines is impossible.
  - When four 6-point lines are concurrent, the question becomes one about two orthogonal Latin squares of order 18; no solution can respect a common block partition (block size 2, 3 or 6). Solutions do exist for n = 18 (`code/net18_solution.txt`, checked by `code/check_net18.py`), so this case needs the rest of the plane.
  - No collineation of order 7 or 19 preserves such a set. A collineation of order 5 forces a rigid structure built from a conic of PG(2,3). An elation of order 3 forces the concurrent case.
  - The stabilizer of such a set is a 3-group of order at most 3^6 or cyclic of order 5.
- **Even sets of size 28.** No abelian subgroup of order 81 or more stabilizes one. If 5 divides the order of the stabilizer, the stabilizer is cyclic of order 5. Along the way: no even 28-set contains a subplane of order 3 whose lines meet the set only in the subplane.
- **Odd sets of size 27** (weight-28 words through the extra coordinate). The stabilizer is a 3-group of order at most 3^6 or cyclic of order 5. Neither stabilizer contains an abelian subgroup of order 81 or more.
- **Hyperoval stabilizers.**
  - The stabilizer of a hyperoval is trivial or cyclic of order 3, 5 or 19.
  - An element of order 3 in it has a determined fixed structure.
  - The order-19 case uses an exhaustive computer search. It rules out the multiplier groups of order 3 and 9; both cases were checked by two independent programs (`s19_3.txt`, `wcheck_19_7.log`).

- **Large abelian 3-groups.** For every codeword of weight 24 to 52 (except even sets of size 36), no abelian group of order 81 or more stabilizes it. In fact the plane admits no abelian collineation group of order 81 at all (Theorem noab81, by hand: a Hughes-type parity condition for elements of order 9, plus Lemma hadel: a group of elations with common centre and axis of order n/2 would give a Hadamard matrix of order n = 18), so every 3-subgroup of Aut Π has order at most 3^6. (An intermediate version on 2026-12-05 had a gap, since 9 divides 18; Lemma hadel closes it.)
- **Ternary code.** A projective plane of order n ≡ 1, 2 (mod 4) has p-rank at most (N−1)/2 for every prime p ≡ 3 (mod 4) dividing n, one less than Klemm's bound (N+1)/2. This is a direct corollary of known facts (Witt's theorem; the case p ∥ n is due to Assmus–Maher and Dougherty); we have not seen the case p² | n stated. For order 18 the 3-rank is at most 171, so the dual ternary code is strictly larger than the span of line differences.
- **Weights 29 to 32.** The dual ternary code has no word of weight 29 (by hand). Words of weight 30, 31, 32 can only have sign patterns (15,15), (17,14), and (19,13) or (16,16); the remaining patterns are excluded by hand, the last one via Tarry's theorem.
- **Collineations and the ternary code.** A plane of order 18 admits no abelian or exponent-7 collineation group of order 343 (the remaining group of order 343 contains a subgroup of order 49, excluded below); a collineation of order 7 forces 3-rank at most 169. Proof via the action on W = C3^⊥/E and its Witt class (`code/ternary/`). **No collineation group of order 49** either: computer-assisted, by an exhaustive search over the 7×7 quotient matrices with two independently written implementations (`code/ternary/o49c.cpp`, `o49d.cpp`), after a hand proof that the relevant 3-rank is at least 2. So |Aut Π| = 3^a·m with m ∈ {1, 5, 7, 19}. **No collineation group of order 57** (19:3): an element of order 3 normalizing one of order 19 would have exactly 7 fixed points (hand), and the 5 fixed rows of the orbit matrix (49 classes) admit no lift; three independent encodings (SAT with LRAT checked by two checkers, a direct search, and a separate re-encoding) (`code/order19/o57/`). Hence, by a short hand argument (Burnside transfer and elation bounds), if Π has a collineation σ of order 19 then Aut Π = ⟨σ⟩ ≅ C19.
- **Order 19 and the 3-rank.** A collineation of order 19 forces 3-rank ≡ 6, 7, 8 or 9 (mod 18): the 17×17 quotient matrix has 3-rank at least 4, shown by an exhaustive search over point/line multiplicities in PG(2,3) and confirmed by an independent CP-SAT model (`code/order19/`).
- **Fixed subcodes.** Under a collineation of order 19 the fixed subcode has 26 possible split weight enumerators, all consistent with the mod-19 congruences; such a collineation preserves at most one hyperoval. Order 7 is likewise not excluded by these conditions.

## Code (`code/`)

| File | Purpose |
|---|---|
| `oddset_lp.py` | Integer counting check for odd and even sets (line sizes and point types). |
| `pairlp.py`, `biglp.py`, `x6_1.py` | Refined counting checks for weight-24 even sets. |
| `dlxsym.cpp` | Algorithm X search for hyperovals with stabilizer Z19 ⋊ W. `s19_3.txt` is its log for \|W\| = 3. |
| `wcheck.py` | Independent Python search for the same cases, without class reduction. |
| `dtiling.py` | SAT model for the first half of the concurrent Latin-square condition. |
| `gleason.py`, `congr.py`, `fpart.py`, `fpart2.py` | Weight enumerator (Gleason) and mod-p congruences under a collineation of prime order. |
| `pg23_conic3.py` | Order-3 collineations of PG(2,3) preserving a conic (each fixes exactly one point). |
| `odd27_s15.py` | No element of order 15 preserves an odd 27-set (weight-28 words through the extra coordinate). |
| `even28_s15.py` | Commuting elements of order 3 and 5 on an even 28-set (only the case S ⊇ PG(2,3) survives, excluded by hand). |
| `diffquot.py` | Difference-count condition for hyperovals with a cyclic stabilizer of order 19. |

Python 3.12 with python-sat, OR-Tools, SciPy, SymPy and NetworkX. The C++ programs build with `g++ -O2`.

## Related papers on the projective plane of order 18

Each repository holds one paper.

- [finite-projective-plane-order-18](https://github.com/yudaikobayashi/finite-projective-plane-order-18): no collineation of order 17 (computer-assisted).
- [projective-plane-18-collineation-constraints](https://github.com/yudaikobayashi/projective-plane-18-collineation-constraints): the structure of the full collineation group.
- [plane18-small-words](https://github.com/yudaikobayashi/plane18-small-words): small words in the binary code of the plane, and the computer searches used by the collineation paper.
