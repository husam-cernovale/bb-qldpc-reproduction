# How erasure location changes the first uncorrectable patterns in four bivariate bicycle codes

**Computational research note · version 1.0 · 31 December 2026**  
Project lead · Husam . M . A . Omari · المهندس حسام محمد العمري  
AI-assisted study · No independent peer review · [Rights and citation](../RIGHTS.md)

## Abstract

For four published bivariate bicycle (BB) codes we ask which distributions of known-location erasures across the two data blocks can first prevent perfect recovery. We enumerate physical supports of minimum logical operators in both CSS directions, merge overlaps, and count uncorrectable patterns of sizes d and d+1. For the [[108,8,10]] code all 108 failing ten-site sets split 4+6 or 6+4. Restricting erasures to either one block raises its minimum failing size to 12. The [[90,8,10]] code instead permits ten-site failures within either block. Under a uniform draw of exactly ten lost sites, its fraction of uncorrectable sets is about 69.95 times the fraction for [[108,8,10]]. At equal small independent erasure probability per site, the leading ratio is 31/3. These statements concern ideal recovery and fixed instances. They do not predict the performance of a particular decoder or circuit.

## 1. Motivation and prior work

Bravyi et al. [1] provide the four codes and their distances. The earlier project note [2] counts X and Z separately for the 72-site instance. The hardware study of Bhave et al. [3] uses detectable erasures, while Pandey [4] studies how decoder choice and finite sizes affect comparisons. These motivate a decoder-independent question. At the smallest two failing weights, how often is loss of arbitrary logical information possible for each split across the two blocks?

The literature search covered BB erasure patterns, split weight enumerators, minimum logical multiplicities, the gross code, and the observed integer counts. It does not establish priority. In particular, equivalent numbers may occur in code databases, supplementary tables or results phrased in a different basis.

## 2. Setup

We assume a known set E of lost data qubits, arbitrary encoded input, noiseless remaining qubits and unconstrained ideal recovery. A set is uncorrectable if no recovery restores **all** encoded states. This indicator is different from the probability that a sampled Pauli error is decoded incorrectly. The two algebraic data blocks need not be neighboring areas of hardware.

Set s = L M and n = 2s. A term x^u y^v maps row (i,j) to column (i+u,j+v) modulo (L,M). Each block is indexed from zero in row-major order. The right block starts at s. The binary checks are H_X = [A | B] and H_Z = [Bᵀ | Aᵀ].

| n | L × M | A | B | k | d |
|---:|---|---|---|---:|---:|
| 72 | 6 × 6 | x³+y+y² | y³+x+x² | 12 | 6 |
| 90 | 15 × 3 | x⁹+y+y² | 1+x²+x⁷ | 8 | 10 |
| 108 | 9 × 6 | x³+y+y² | y³+x+x² | 8 | 10 |
| 144 | 12 × 6 | x³+y+y² | y³+x+x² | 12 | 12 |

By the error-correction criterion [5], an erasure is exactly correctable when every operator supported on E compresses to a scalar on the code space. Expand these operators in Paulis. A detectable Pauli compresses to zero and a stabilizer acts as a scalar. The obstruction is a nontrivial logical supported inside E. For CSS codes some pure component of such a logical is itself nontrivial and supported there. Thus it suffices to consider pure X and pure Z. For X we use the kernel of H_Z excluding the row span of H_X, and swap the checks for Z.

Each opposite-check column has three ones. Summing all syndrome coordinates modulo two gives the support parity. Every undetected pure support therefore has even size. For even d, at weights d and d+1 an uncorrectable set must contain a minimum pure logical support. The converse follows immediately. No statement of this form is assumed at d+2.

## 3. Exhaustion and validation

For any minimum pure logical T, a nonempty proper subset cannot have zero syndrome. Such a subset would either be a shorter logical, or a stabilizer whose removal gives a shorter logical. Starting with one occupied site, select an odd check. Any completion to T must add at least one available site in that check. Partition by the first such site in a fixed order, forbidding earlier alternatives among siblings. Stop at zero syndrome and classify by row-space membership. With r additions remaining, a state with more than 3r odd checks cannot be completed. At the published cap, a shorter logical aborts the calculation and an empty census also fails.

Python starts separately at each of the two block origins and translates all hits by the periodic group. These translations preserve the check spaces. For an axis with N distinct minimum supports and R origin incidences, dN = sR by counting all site incidences. A support containing both origins contributes twice to R. This identity is tested before combining directions.

Node.js composes cyclic permutations, visits every possible least site without translation reduction, chooses the opposite check order, and tests membership by an augmented rank. It compares the full sets of sites with the Python outputs. The implementations share the completeness argument. A third check computes the dimension of X logicals supported in E directly from restricted ranks,

    |E| − rank(H_Z restricted to E) − rank(H_X) + rank(H_X restricted to the complement of E).

Indeed, the first two terms count the kernel dimension. The dimension of the same-type row space supported entirely in E is the dimension lost upon projection onto the complement. The tests apply this check to every listed minimum support and to 300 seeded additional examples across the four codes and three weights. Sampling is a control. Exhaustion supplies the result.

## 4. Results

Each column below counts distinct sets of physical sites. Shared supports qualify for both pure directions. They are counted once in the union.

| n | X | Z | Shared | Uncorrectable at d | Uncorrectable at d+1 |
|---:|---:|---:|---:|---:|---:|
| 72 | 84 | 84 | 12 | 156 | 10,296 |
| 90 | 558 | 558 | 0 | 1,116 | 89,280 |
| 108 | 54 | 54 | 0 | 108 | 10,584 |
| 144 | 1,884 | 1,884 | 12 | 3,756 | 495,792 |

Let hᵢ count minimum failing sets with i sites in the left block and d−i in the right. The complete nonzero entries follow.

| n | i → hᵢ |
|---:|---|
| 72 | 0 → 72, 3 → 12, 6 → 72 |
| 90 | 0 → 18, 3 → 90, 4 → 450, 6 → 450, 7 → 90, 10 → 18 |
| 108 | 4 → 54, 6 → 54 |
| 144 | 0 → 72, 3 → 144, 4 → 720, 5 → 576, 6 → 732, 7 → 576, 8 → 720, 9 → 144, 12 → 72 |

At d+1 Python forms the union of all one-site extensions. Independently, the Node.js checker deletes one site from each distinct minimum support in every possible way. It finds no repeated deletion in any instance. Two different d-subsets of a common (d+1)-set would have a shared deletion of size d−1. Thus every failing (d+1)-set has exactly one minimum support. With out-of-range counts set to zero, the extension profile is

    gᵢ = (s − i + 1) hᵢ₋₁ + (s − d + i) hᵢ.

Consequently the number of failing sets grows by exactly n−d in these instances. For a uniform w-site set with a specified split i, divide the corresponding count by C(s,i) C(s,w−i). The accompanying JSON gives all these probabilities as reduced fractions.

### 4.1. Restricting loss to one block

In the 108-site code there are no single-block minimum supports, and parity excludes a pure logical of weight 11. These X witnesses of weight 12 give the matching upper bound for each block.

| Block | Zero-based sites |
|---|---|
| Left | 0, 3, 12, 15, 18, 21, 30, 33, 36, 39, 48, 51 |
| Right | 54, 56, 57, 59, 72, 74, 75, 77, 90, 92, 93, 95 |

The rank test verifies these sets and two additional Z sets. Therefore any loss of at most eleven sites within one block is correctable in this model. Loss of twelve sites can fail. For each other instance the table already exhibits single-block failures at the global distance.

### 4.2. Why the comparison depends on the experiment

If exactly ten locations are drawn uniformly, the uncorrectable fractions for 90 and 108 sites are 1,116/C(90,10) and 108/C(108,10), respectively. Their ratio is 69.9459178. The denominator changes because the codes have different lengths. Both encode eight qubits. A fixed split of five and five gives zero failures for both at ten erasures.

For independent loss probability p on every site, let U be the probability that the erased set is uncorrectable. Writing M for the number of minimum failing sets, the two known layers give

    U(p) = M p^d (1−p)^(n−d) + M(n−d) p^(d+1) (1−p)^(n−d−1) + O(p^(d+2))
         = M p^d + O(p^(d+2)).

The degree d+1 term cancels. Thus U₉₀/U₁₀₈ tends to 1,116/108 = 31/3 as p approaches zero from above. This limiting ratio is distinct from conditioning on ten losses. At finite p a bound requiring no higher-weight enumeration is the contribution of the two displayed exact layers as a lower bound, plus the binomial tail from d+2 for an upper bound.

## 5. Limits and next experiment

The four selected codes do not establish a family theorem. The study does not compare equal hardware budgets, determine a fault-tolerance threshold, or evaluate a practical decoder. Further work should compare overlapping enumerator studies and independently review the search proof and inputs. A useful follow-up would measure how much these algebraic splits persist under a specified, experimentally motivated mapping from hardware defects to physical qubits.

## References and leads

1. Bravyi et al., [High-threshold and low-overhead fault-tolerant quantum memory](https://arxiv.org/html/2308.07915v2), Section 4 and Table 3. [Nature article](https://doi.org/10.1038/s41586-024-07107-7).
2. [Reproducing bivariate bicycle code parameters](https://github.com/husam-cernovale/bb-qldpc-reproduction/blob/main/BB.pdf), project note, pp. 1–3.
3. Bhave et al., [BiBiEQ: Bivariate Bicycle Codes on Erasure Qubits](https://arxiv.org/html/2602.07578v1), 2026 preprint.
4. Pandey, [Fair Decoder Baselines and Rigorous Finite-Size Scaling for Bivariate Bicycle Codes on the Quantum Erasure Channel](https://arxiv.org/html/2603.19062v3), 2026 preprint.
5. Knill and Laflamme, [A Theory of Quantum Error-Correcting Codes](https://arxiv.org/abs/quant-ph/9604034).

## Contributions and disclosure

Husam . M . A . Omari initiated this project and set the research objective. AI assistance covered selection of the specific question, literature search, implementation, execution, analysis and drafting. The experiments here use deterministic enumeration and binary linear algebra. No model training is part of these experiments. The underlying codes and their published distances are credited to Bravyi et al. [1]. This study makes no claim of scientific priority or patent protection.
