"""Binary check matrices for the three examples. Bit q denotes column q."""

from dataclasses import dataclass
from typing import Iterable

Rows = tuple[int, ...]
Terms = tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class Example:
    ell: int
    m: int
    a: Terms
    b: Terms

    @property
    def size(self) -> int:
        return self.ell * self.m


# Bravyi et al., arXiv:2308.07915v2, Table 3. Pairs encode x^u y^v.
EXAMPLES = (
    Example(6, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0))),
    Example(15, 3, ((9, 0), (0, 1), (0, 2)), ((0, 0), (2, 0), (7, 0))),
    Example(12, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0))),
)


def sites(mask: int) -> list[int]:
    if mask < 0:
        raise ValueError("negative mask")
    return [q for q in range(mask.bit_length()) if mask >> q & 1]


def transpose(rows: Rows, width: int) -> Rows:
    columns = [0] * width
    for i, row in enumerate(rows):
        for q in sites(row):
            columns[q] |= 1 << i
    return tuple(columns)


def block(ex: Example, terms: Terms) -> Rows:
    rows = []
    for i in range(ex.ell):
        for j in range(ex.m):
            row = 0
            for u, v in terms:
                q = ((i + u) % ex.ell) * ex.m + ((j + v) % ex.m)
                row ^= 1 << q
            rows.append(row)
    return tuple(rows)


def construct(ex: Example) -> tuple[Rows, Rows]:
    a, b = block(ex, ex.a), block(ex, ex.b)
    s = ex.size
    hx = tuple(left | (right << s) for left, right in zip(a, b))
    hz = tuple(left | (right << s)
               for left, right in zip(transpose(b, s), transpose(a, s)))
    return hx, hz


def reduce_row(row: int, pivots: dict[int, int]) -> int:
    """Return zero exactly for membership. Stop at the first missing pivot."""
    while row:
        pivot = pivots.get(row.bit_length() - 1)
        if pivot is None:
            break
        row ^= pivot
    return row


def basis(rows: Iterable[int]) -> dict[int, int]:
    pivots = {}
    for row in rows:
        remainder = reduce_row(row, pivots)
        if remainder:
            pivots[remainder.bit_length() - 1] = remainder
    return pivots


def syndrome(rows: Rows, support: int) -> int:
    return sum(((row & support).bit_count() % 2) << i
               for i, row in enumerate(rows))


def failures(hx: Rows, hz: Rows) -> int:
    return sum(syndrome(hz, x).bit_count() for x in hx)


def validate(n: int, hx: Rows, hz: Rows) -> None:
    if n <= 0 or any(r < 0 or r.bit_length() > n for r in hx + hz):
        raise ValueError("invalid CSS width or row")
    if failures(hx, hz):
        raise ValueError("noncommuting checks")


def parameters(ex: Example) -> dict:
    hx, hz = construct(ex)
    s, n = ex.size, 2 * ex.size
    validate(n, hx, hz)
    for rows in (hx, hz):
        if len(rows) != s or any(r.bit_count() != 6 for r in rows):
            raise ValueError("unexpected check weight or count")
        if any(c.bit_count() != 3 for c in transpose(rows, n)):
            raise ValueError("unexpected column weight")
    rx, rz = len(basis(hx)), len(basis(hz))
    k = n - rx - rz
    common = s - len(basis(block(ex, ex.a) + block(ex, ex.b)))
    if k != 2 * common:
        raise ArithmeticError("inconsistent dimensions from Eq. (3)")
    return dict(n=n, rank_X=rx, rank_Z=rz, k=k, common_nullity=common,
                row_pairs=len(hx)*len(hz), parity_failures=failures(hx, hz),
                flipped_failures=failures((hx[0] ^ 1,) + hx[1:], hz))
