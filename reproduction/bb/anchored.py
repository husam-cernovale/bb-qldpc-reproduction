"""Second distance calculation, specific to the periodic BB examples."""

from .model import Example, basis, construct, reduce_row, sites, transpose, validate


def search(ex: Example, direction: str, limit: int) -> dict:
    """Search both translation orbits up to a cap. Never infer equality from a cap."""
    hx, hz = construct(ex)
    n = 2 * ex.size
    validate(n, hx, hz)
    if direction not in ("X", "Z") or not 1 <= limit <= n:
        raise ValueError("invalid direction or weight cap")
    same, opposite = (hx, hz) if direction == "X" else (hz, hx)
    span = basis(same)
    cols = transpose(opposite, n)
    degree = max(c.bit_count() for c in cols)
    best = limit + 1
    witness = None
    nodes = 0

    def visit(word: int, odd: int, unavailable: int, weight: int) -> None:
        nonlocal best, witness, nodes
        nodes += 1
        if weight >= best:
            return
        if not odd:
            if reduce_row(word, span):
                best, witness = weight, word
            # A minimum logical cannot contain a proper nonempty undetected subset.
            return
        if odd.bit_count() > degree * (best - 1 - weight):
            return
        # Some additional site must touch this particular odd check.
        check = (odd & -odd).bit_length() - 1
        choices = opposite[check] & ~unavailable
        while choices:
            bit = choices & -choices
            choices ^= bit
            # Disjoint branches by the first chosen site in this check.
            unavailable |= bit
            visit(word | bit, odd ^ cols[bit.bit_length() - 1],
                  unavailable, weight + 1)

    for q in (0, ex.size):
        visit(1 << q, cols[q], 1 << q, 1)
    return dict(cap=limit, nodes=nodes, distance=None if witness is None else best,
                lower_bound=limit + 1 if witness is None else best,
                witness=None if witness is None else sites(witness))
