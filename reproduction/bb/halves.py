"""Exhaust all small undetected supports by matching half syndromes."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from .model import Rows, basis, reduce_row, sites, syndrome, transpose, validate


def multiplicity(n: int, weight: int, radius: int) -> int:
    """Number of unordered half pairs producing a given nonzero support."""
    if not 1 <= weight <= n:
        raise ValueError("expected nonzero support")
    ordered = 0
    for i in range(weight + 1):
        shared_max = min(n - weight, radius - max(i, weight - i))
        for shared in range(shared_max + 1):
            ordered += comb(weight, i) * comb(n - weight, shared)
    return ordered // 2


def enumerate_small(n: int, same: Rows, opposite: Rows, radius: int = 3) -> dict:
    """Return all nonempty kernel supports through weight 2*radius, split by span."""
    validate(n, same, opposite)
    if not 0 <= radius <= n:
        raise ValueError("invalid half radius")
    pivots = basis(same)
    cols = transpose(opposite, n)
    buckets = defaultdict(list)
    counts = Counter()
    overlaps = 0
    for size in range(radius + 1):
        for subset in combinations(range(n), size):
            mask = key = 0
            for q in subset:
                mask |= 1 << q
                key ^= cols[q]
            group = buckets[key]
            for other in group:
                overlaps += bool(mask & other)
                counts[mask ^ other] += 1
            group.append(mask)

    halves = sum(map(len, buckets.values()))
    pairs = sum(counts.values())
    if halves != sum(comb(n, w) for w in range(radius + 1)):
        raise ArithmeticError("incomplete half enumeration")
    if pairs != sum(comb(len(group), 2) for group in buckets.values()):
        raise ArithmeticError("incomplete pairing")
    stabilizers, logicals = [], []
    for word, count in counts.items():
        if count != multiplicity(n, word.bit_count(), radius) or syndrome(opposite, word):
            raise ArithmeticError("invalid collision or multiplicity")
        target = logicals if reduce_row(word, pivots) else stabilizers
        target.append(sites(word))
    stabilizers.sort()
    logicals.sort()
    distance = min(map(len, logicals), default=None)
    return dict(half_radius=radius, halves=halves, groups=len(buckets), pairs=pairs,
                overlapping_pairs=overlaps, distinct=len(counts),
                by_weight=[sum(w.bit_count() == k for w in counts)
                           for k in range(1, 2 * radius + 1)],
                multiplicities=sorted(set(counts.values())),
                stabilizer_count=len(stabilizers), logical_count=len(logicals),
                distance=distance, stabilizers=stabilizers, logicals=logicals)
