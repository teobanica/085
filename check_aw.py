"""Common routines for the order-eight tests. Exact even-partition enumeration."""
from collections import Counter
from itertools import combinations

from sympy import cancel, symbols

P, t, q, C, D = symbols("P t q C D")


def even_partitions(points):
    """Choose the block of the least remaining point first."""
    if not points:
        yield ()
        return
    for size in range(2, len(points) + 1, 2):
        for extra in combinations(points[1:], size - 1):
            block = (points[0],) + extra
            rest = tuple(i for i in points if i not in block)
            for part in even_partitions(rest):
                yield (block,) + part


def moment(n):
    if n % 2:
        return 0
    counts = Counter()
    for part in even_partitions(tuple(range(n))):
        arcs = [(a, b) for block in part for a, b in zip(block, block[1:])]
        crossing = sum(a < c < b < d for a, b in arcs for c, d in arcs)
        counts[len(part), crossing] += 1
    return sum(k * t**i * q**j for (i, j), k in counts.items())


def aw(n):
    """Scaled monic coefficient with D = C(a^2+b^2), P = a^2 b^2."""
    u = q**(n - 1)
    return cancel(sum(q**j for j in range(n))
                  * (C + D*u + C*P*u**2) * (1 - P*u/q)
                  / ((1 - P*u**2/q) * (1 - P*u**2*q)))
