"""Diagnostics for the chain and the classical two-slice normalization."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import sqrt

assert __debug__


def hamiltonian(R, rotated):
    m = 2**R
    z = np.arange(m)
    rows = []
    cols = []
    vals = []

    def add(r, c, t):
        rows.extend(r)
        cols.extend(c)
        vals.extend(np.broadcast_to(t, len(c)))

    for i in range(R):
        add(z ^ (1 << i), z, 1.0)
    for i in range(R - 1):
        diff = ((z >> i) ^ (z >> (i + 1))) & 1
        if rotated:
            add(z ^ (3 << i), z, 0.5)
            add(z, z, 0.5 - diff)
        else:
            r = z[diff == 1]
            add(r ^ (3 << i), r, 1.0)
    return coo_matrix((vals, (rows, cols)), shape=(m, m)).tocsr()


def rotation(psi, R):
    z = psi.reshape([2] * R).astype(complex)
    for i in range(R):
        z = (z - 1j * np.flip(z, axis=i)) / sqrt(2)
    return z.reshape(-1)


for R in (3, 4, 6, 8, 10, 12):
    H = hamiltonian(R, False)
    K = hamiltonian(R, True)
    u = np.random.default_rng(R).normal(size=2**R)
    assert np.linalg.norm(K @ rotation(u, R) - rotation(H @ u, R)) < 1e-10
    vals, vecs = eigsh(H, k=1, which="LA", v0=u, tol=1e-13)
    p = vecs[:, 0]
    z = np.arange(len(p))
    i = R // 2 - 1
    a = rotation(u, R)
    # -Y = [[0,i],[-i,0]]
    y = 1j * (1 - 2 * ((z >> i) & 1)) * a[z ^ (1 << i)]
    expected = rotation((1 - 2 * ((z >> i) & 1)) * u, R)
    assert np.linalg.norm(y - expected) < 1e-10 and np.linalg.norm(-y - expected) > 1
    # A strictly positive vector has positive overlap with the all-plus
    # product vector. Rotation gives that overlap the phase exp(-i*pi*R/4).
    assert p.min() > 0 or p.max() < 0
    psi = rotation(abs(p), R) * np.exp(1j * np.pi * R / 4)
    assert np.max(abs(psi.imag)) < 1e-11 and np.min(psi.real) > 0
    # Flip ratios, checked on each two-point fiber and each configuration.
    psi = psi.real
    d = np.zeros(len(z))
    for j in range(R):
        mask = 1 << j
        d += psi[z ^ mask] / psi
        if j:
            mask |= 1 << (j - 1)
            d += 0.5 * (psi[z ^ mask] / psi + 1 - 2 * (((z >> j) ^ (z >> (j - 1))) & 1))
    assert np.max(abs(d - vals[0])) < 1e-8
    wrong = d - 0.5 * psi[z ^ 3] / psi
    assert np.ptp(wrong) > 0.05
    print("R", R, "energy/site %.8f" % (vals[0] / R))

# Compute first order of actual two-column moves, with isolated events
# inside an otherwise horizontal background. Include both event locations.
for R in range(2, 9):
    N = 1 << R
    pair = np.zeros((N, N), dtype=int)
    single = np.zeros_like(pair)
    bad = np.zeros_like(pair)
    alt = sum(1 << j for j in range(1, R, 2))
    for state in range(N):
        for t in (0, 1):
            for width in (1, 2):
                for start in range(R - width + 1):
                    raw = state ^ alt
                    mask = ((1 << width) - 1) << start
                    for col in (0, 1):
                        if t == col and (raw & mask):
                            break
                        raw = (N - 1) ^ raw
                        if t == col:
                            raw &= ~mask
                    else:
                        (single if width == 1 else pair)[raw ^ alt, state] += 1
                        bad[raw, state ^ alt] += 1
    ref = hamiltonian(R, False).toarray()
    assert np.array_equal(single + pair, ref)
    assert single.sum() == N * R and pair.sum() == N * (R - 1) // 2
    assert not np.array_equal(bad, ref)
print("all two-slice moves through width 8; unstaggered substitute rejected")
