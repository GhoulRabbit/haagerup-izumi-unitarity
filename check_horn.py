"""Exact finite check of the Horn step in Liu and Ding, arXiv:2610.15792v1.

Input: the spectrum and central character in their equation (16).
All phases below are integers in units of 1/936 of a full turn.
The program generates the inequalities, including the positive-degree
rank-two inequalities, independently of their lists of witnesses.
It checks a cited finite obstruction, not the Hodge or category theory.
Run with Python 3.10 or later. No packages are required.
"""

from itertools import combinations, product
from math import lcm

N = 12
SCALE = lcm(78, 9, 6, 36, 24)
EXPONENTS = (0, 26, 26, 26, 52, 52, 3, 51, 27, 9, 75, 69)


def alcove(phases, shift):
    p = sorted(((x + shift) % SCALE for x in phases), reverse=True)
    c, rem = divmod(sum(p), SCALE)
    if rem:
        raise ValueError("determinant is not one")
    y = p[c:] + [a - SCALE for a in p[:c]]
    assert len(y) == N and sum(y) == 0 and y[0] - y[-1] <= SCALE
    assert y == sorted(y, reverse=True)
    return y


def rank_one():
    # Zero-based indices. Three codimensions sum to N-1+d*N.
    for i, j, k in product(range(N), repeat=3):
        d, rem = divmod(2 * (N - 1) - i - j - k, N)
        if rem == 0 and d >= 0:
            yield i, j, k, d * SCALE


def rank_two():
    # In Gr(2,N), index (i,j) corresponds to (N-2-i,N-1-j).
    pairs = list(combinations(range(N), 2))
    for (i, j), (k, h) in product(pairs, repeat=2):
        a, b, c, d = N - 2 - i, N - 1 - j, N - 2 - k, N - 1 - h
        coeff = {}
        for r in range(min(a - b, c - d) + 1):
            # GL(2) tensor product in two variables, before reduction.
            top, bottom = a + c - r, b + d + r
            # Reduce the alternant with exponents (top+1,bottom) using
            # X**N = Y**N = -q in the quantum presentation. Swap
            # exponents into decreasing order and combine cancellations.
            a1, x = divmod(top + 1, N)
            a2, y = divmod(bottom, N)
            if x == y:
                continue
            degree = a1 + a2
            key = (min(x, y), max(x, y), degree)
            sign = (-1)**degree * (1 if x > y else -1)
            coeff[key] = coeff.get(key, 0) + sign
        for (p, q, degree), value in coeff.items():
            assert value in (0, 1)
            if value:
                # Poincare duality returns the sorted exponent pair.
                yield i, j, k, h, p, q, degree * SCALE


def check():
    ones = list(rank_one())
    twos = list(rank_two())
    print(f"rank one {len(ones)}, rank two {len(twos)} inequalities")
    counts = []
    for branch in range(6):
        lam = SCALE // 9 + branch * (SCALE // 6)
        assert (6 * lam - 52 * (SCALE // 78)) % SCALE == 0
        W = [lam - e * (SCALE // 78) for e in EXPONENTS]
        det = left = after = 0
        for nu in range(N + 1):
            V = [SCALE // 2] * nu + [0] * (N - nu)
            for m1 in range(N + 1):
                for m2 in range(N - m1 + 1):
                    m0 = N - m1 - m2
                    U = [0] * m0 + [2 * SCALE // 3] * m1 + [SCALE // 3] * m2
                    if sum(U + V + W) % SCALE:
                        continue
                    det += 1
                    assert sum(U) % N == sum(V) % N == 0
                    su, sv = -sum(U) // N, -sum(V) // N
                    u, v, w = alcove(U, su), alcove(V, sv), alcove(W, -su - sv)
                    if any(u[i] + v[j] + w[k] > rhs for i, j, k, rhs in ones):
                        continue
                    left += 1
                    if any(u[i] + u[j] + v[k] + v[h] + w[p] + w[q] > rhs
                           for i, j, k, h, p, q, rhs in twos):
                        continue
                    after += 1
        counts.append((det, left, after))
        print(f"branch {branch}: determinant {det}, after rank one {left}, "
              f"after rank two {after}")
    assert sum(row[0] for row in counts) == 1302
    assert counts[0] == (217, 17, 0)
    assert all(row[2] == 0 for row in counts)
    print("No admissible tuple remains.")


if __name__ == "__main__":
    check()
