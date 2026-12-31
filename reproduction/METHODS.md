# How to check the computation

## 1. Construction over GF(2)

Let s = L M. Rows and within-block columns use q = i M + j, starting at zero. The monomial x^u y^v has its 1 in column ((i+u) mod L) M + ((j+v) mod M). Adding rows means XOR. In Python the bit at position q represents column q.

| L × M | A | B |
|---|---|---|
| 6 × 6 | x³ + y + y² | y³ + x + x² |
| 15 × 3 | x⁹ + y + y² | 1 + x² + x⁷ |
| 12 × 6 | x³ + y + y² | y³ + x + x² |

These are rows 1, 2 and 4 of [Table 3](https://arxiv.org/html/2308.07915v2). Each matrix has s rows and 2s columns after concatenation. H_X = [A | B] and H_Z = [Bᵀ | Aᵀ]. Commuting shifts imply H_X H_Zᵀ = AB + BA = 0. Direct parity checks find zero violations among 1,296, 2,025 and 5,184 pairs. Toggling H_X[0,0] causes three in every example.

Binary elimination gives k = 2s − rank(H_X) − rank(H_Z). Independently within the same construction, Eq. (3) gives k = 2(s − rank([A stacked over B])). The common nullities are 6, 4 and 6. For the first grid, 2 × 6 × 6 = 72 and 72 − 30 − 30 = 12.

For an X support v, require H_Z vᵀ = 0 and v outside the row space of H_X. Swap X and Z for a Z support. Row-space membership includes products of generators. A mixed logical has at least one nontrivial pure component, and its support contains that component. Therefore d = min(dX,dZ).

## 2. Complete count on 72 sites

Group every subset of size at most three, including the empty set, by its opposite-check syndrome. XOR each unordered pair of different members of a group. Every output is nonempty, undetected and has weight at most six. Conversely any such support splits into two disjoint halves of size at most three. Their syndromes agree by linearity.

For an output of weight w, choose i of its sites in the first half and j outside sites shared by both halves. The other half contains w−i output sites. For every allowed pair (i,j), add C(w,i) C(72−w,j), with i+j ≤ 3 and w−i+j ≤ 3. Divide by two to remove ordering. The implementation tests this value for every output, including cases with overlaps in small fixtures. At weight six only (3,0) contributes, giving 10.

The two witnesses printed in the note also occur in the computed lists.

| Type | Sites |
|---|---|
| X | 3, 6, 12, 15, 18, 24 |
| Z | 0, 1, 4, 5, 18, 20 |

Both have zero opposite syndrome. They share only site 18, so they anticommute. A stabilizer would commute with the other witness. This gives an independent upper-bound check. There are no nonempty undetected supports of weights one through five. The 84 logical representatives per direction count distinct physical supports and may represent repeated logical actions.

## 3. Why the second search certifies a minimum

Consider a minimum pure logical support T. No nonempty proper subset U of T can have zero syndrome. If U were logical it would already be shorter. If U were a stabilizer, removing it would leave a shorter logical in the same class. Hence a branch reaching zero syndrome can classify its current support and stop there, including when it is a stabilizer.

1. **Starting site.** Simultaneous translations of both blocks permute the rows of each check family and preserve both the kernel and the stabilizer space. Any occupied site can be translated to the origin of its own block. Python tries both origins. Node.js instead tries every possible least site and excludes smaller sites.
2. **Next site.** Suppose the chosen sites form a proper nonempty subset of T. At least one check is odd. Completing T must add a remaining site in that check. Branch on every available such site. Within the siblings, exclude earlier alternatives to partition completions by their first choice. The branch selecting the first available member of T excludes no remaining member of T.
3. **Bound.** Each added site touches three opposite checks. If r slots remain, more than 3r odd checks cannot all become even. Python tightens its limit to one below the best witness already found. This leaves every possible strict improvement reachable.
4. **Verification.** The Python driver recomputes each witness syndrome and requires its addition to raise the same-type rank. An unsuccessful search through a cap yields only a lower bound. The driver fails if a witness is missing. Node.js checks the witness, then searches below its weight. All columns have degree three, so the sum of syndrome bits modulo two equals the support parity. An undetected support has even weight. For the reported even d it suffices to exclude weights through d−2.

The two searches use different check orders and opposite pivot orders. Node.js compares SHA-256 fingerprints of compact JSON arrays of ascending row supports, in matrix row order. Python's `nodes` counts include calls pruned at entry and are implementation-specific. The JavaScript traversal has different counts.

## 4. Controls

For the repetition code, its dual, the four-site even-parity example and Steane, a brute-force oracle enumerates every mask and every stabilizer sum. In all eight directions it compares the minimum, both complete support classes through weight six and the number of overlapping pairs. The expected directional distances are (3,1), (1,3), (2,2) and (3,3). Two 12-site periodic fixtures also test the branching search against all masks, including a code with no logical qubits. The suite checks all single-site changes of both published witnesses and confirms that a cap of five cannot be reported as an exact distance for the first example.

## 5. Standalone upper-bound certificates in 1.1

`check_pairs.py` contains fixed examples and uses only sets of check coordinates. For each occupied data site, it toggles every incident opposite check. A row shift by (u,v) contributes to the column's incident row at offset (−u,−v). The transpose reverses those signs. Empty odd-row sets certify zero syndrome. Odd mutual intersection then rules out both stabilizer spaces, independently of the binary pivot code.

| n | X sites | Z sites | Intersection |
|---:|---|---|---|
| 72 | 3, 6, 12, 15, 18, 24 | 0, 1, 4, 5, 18, 20 | 18 |
| 90 | 0, 6, 9, 15, 18, 24, 27, 33, 36, 42 | 0, 1, 9, 10, 18, 19, 27, 28, 36, 37 | 0, 9, 18, 27, 36 |
| 144 | 0, 3, 9, 15, 63, 66, 80, 81, 82, 97, 98, 114 | 0, 1, 2, 5, 19, 21, 36, 37, 38, 41, 55, 57 | 0 |

The first pair is from BB.pdf. For the larger grids the X support is the Python search result. The accompanying Z support was selected by requiring odd intersection with X in a separate local search at the target weight. These two Z supports differ from the first solutions in the regression JSON. Minimum logicals from two separate searches can commute when the code encodes multiple qubits.

The tests independently validate these pairs with the binary matrices. They also replace each occupied site in each word with each unoccupied site in turn. In these three instances all 5,560 replacements give a nonzero syndrome. A separate negative test substitutes an actual check row that has zero syndrome but even overlap. The pair test rejects it. Failure of the pair criterion alone would not prove that an arbitrary support is a stabilizer.
