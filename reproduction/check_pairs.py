"""Check three explicit upper bounds using only sets and parity, with no search."""

# Each tuple contains the grid, A/B exponents, common target weight, X and Z.
# Site indices are zero based. These are fixed certificates, not search inputs.
PAIRS = (
    (6, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0)), 6,
     (3, 6, 12, 15, 18, 24), (0, 1, 4, 5, 18, 20)),
    (15, 3, ((9, 0), (0, 1), (0, 2)), ((0, 0), (2, 0), (7, 0)), 10,
     (0, 6, 9, 15, 18, 24, 27, 33, 36, 42),
     (0, 1, 9, 10, 18, 19, 27, 28, 36, 37)),
    (12, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0)), 12,
     (0, 3, 9, 15, 63, 66, 80, 81, 82, 97, 98, 114),
     (0, 1, 2, 5, 19, 21, 36, 37, 38, 41, 55, 57)),
)


def check(ell, m, a, b, weight, x, z):
    size = ell * m
    for word in (x, z):
        if len(word) != weight or len(set(word)) != weight:
            raise ValueError("wrong support size")
        if any(type(q) is not int or not 0 <= q < 2 * size for q in word):
            raise ValueError("invalid site")

    def odd_rows(word, left, right, sign):
        # A site q in a row shifted by +u,+v touches check q-(u,v).
        # Transposition of the block reverses both signs.
        odd = set()
        for q in word:
            block, local = divmod(q, size)
            i, j = divmod(local, m)
            for u, v in (left, right)[block]:
                row = ((i - sign*u) % ell, (j - sign*v) % m)
                odd.symmetric_difference_update({row})
        return odd

    if odd_rows(x, b, a, -1) or odd_rows(z, a, b, 1):
        raise ValueError("nonzero opposite syndrome")
    shared = sorted(set(x).intersection(z))
    if len(shared) % 2 != 1:
        raise ValueError("the pair does not anticommute")
    return shared


if __name__ == "__main__":
    for pair in PAIRS:
        common = check(*pair)
        print(f"PASS n={2*pair[0]*pair[1]} dX,dZ <= {pair[4]} shared={common}")
