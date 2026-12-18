"""Independent finite stress tests, not part of the infinite-volume proof."""

from collections import Counter
from fractions import Fraction as Q
from math import factorial

assert __debug__


def exp(x, upper=False):
    val = sum(x**j / factorial(j) for j in range(11))
    return val + (2 * x**11 / factorial(11) if upper else 0)


D = Q(201, 200)
a = D / 6
r = Q(3, 25)
end = exp(2 * (a + r), True)
lip = D * (end - 1)
image = 3 * D / 4 * (exp(2 * a, True) - 1 - 2 * a) + D * ((end - exp(2 * a)) / 2 - r)
assert lip < Q(782, 1000) and image < Q(118, 1000) and end - 1 < Q(78, 100)
assert D * (exp(2 * (a + Q(1, 5))) - 1) > 1
print("rational upper bounds: derivative %.9f, image %.9f" % (float(lip), float(image)))


# Enumerate the 4 by 4 periodic square, checking all horizontal mask steps and the 16 subsets of one disjoint block grid.
def pos(x, y):
    return (y % 4) * 4 + x % 4


edges = [
    (pos(x, y), pos(x + dx, y + dy), t)
    for x in range(4)
    for y in range(4)
    for dx, dy, t in ((1, 0, 1), (0, 1, 2))
]
incident = [[] for i in range(16)]
for i, j, t in edges:
    incident[i].append((j, t, False))
    incident[j].append((i, t, True))

blocks = [
    [pos(x + i, y + j) for i in range(2) for j in range(2)]
    for x in [0, 2]
    for y in [0, 2]
]
occ = [-1] * 16
incoming = [False] * 16
counts = Counter()


def visit():
    U = occ.count(0)
    links = sum(occ[i] == occ[j] == 3 - t for i, j, t in edges)
    # Direct energy minus that of the perfectly horizontal reference
    raw = 2 * (32 - (16 - U) - links)
    tv = sum((occ[i] == 3 - t) != (occ[j] == 3 - t) for i, j, t in edges)
    assert raw == 4 * U + tv

    for i, j, t in edges:
        if t == 1 and occ[i] == occ[j] == 1:
            assert incoming[i] != incoming[j]
    mask = 0
    for k, b in enumerate(blocks):
        if not all(occ[i] == occ[b[0]] != 0 for i in b):
            mask |= 1 << k
    assert mask.bit_count() <= raw
    counts[mask, raw] += 1


def rec():
    if -1 not in occ:
        visit()
        return
    i = occ.index(-1)
    occ[i] = 0
    rec()
    for j, t, reverse in incident[i]:
        if occ[j] != -1:
            continue
        occ[i] = occ[j] = t
        incoming[i], incoming[j] = reverse, not reverse
        rec()
        occ[j] = -1
    occ[i] = -1


rec()
print("4x4 torus matchings", sum(counts.values()))
for z in (2, 17, 1000):
    weights = [
        sum(c * z ** (64 - e) for (mask, e), c in counts.items() if i & mask == i)
        for i in range(16)
    ]
    for i in range(16):
        n = i.bit_count()
        assert weights[i] ** 4 <= weights[0] ** (4 - n) * weights[15] ** n
    assert weights[1] > weights[15]
print("48 chessboard inequalities, crowded-block shortcut rejected")
