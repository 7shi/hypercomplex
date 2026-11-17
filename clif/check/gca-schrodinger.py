"""Checks for gca-schrodinger.md.

The article avoids matrices, but the operations X (shift, between
components) and Z (clock, within components) on an n-level system are
checked here as matrices.

1. X^n = Z^n = 1, ZX = w XZ and Z^l X^k = w^(kl) X^k Z^l
   with w = exp(2 pi i / n).
2. n = 2: X swaps the components, Z flips the sign of the second,
   (XZ)^2 = (iZ)^2 = (iX)^2 = -1,
   cos t + sin t XZ is the rotation between components and
   cos t + i sin t Z multiplies the components by e^(it), e^(-it).
3. n = 3: the explicit actions of ZX and XZ in the article, and
   xxz + xzx + zxx = 0, xzz + zxz + zzx = 0.
4. (aX + bZ)^n = a^n + b^n.
5. X^a Z^b (0 <= a, b < n) span all operations (n = 3).
6. Discrete Fourier transform phi_k = n^(-1/2) sum_j w^(-jk) psi_j:
   unitary, X v_k = w^(-k) v_k, Z v_k = v_(k+1); on phi, Z shifts and
   X multiplies the k-th component by w^(-k).  Examples n = 2 and n = 4.
7. Toy model hbar = 2 pi / n, x_j = hbar j, points numbered on both
   sides of the origin; for a Gaussian of width sqrt(hbar / 2):
   X ~ 1 - iP, Z ~ 1 + iQ, (ZX - XZ) psi ~ i hbar psi,
   (2 - X - X^-1) psi ~ P^2 psi  (errors small compared with hbar).
8. P = -i hbar d/dx multiplies e^(ikx) by hbar k; wavelength 2 pi / k;
   (2 pi)^2 / n = 2 pi hbar.
9. Multiplication by an arbitrary function at each point is a linear
   combination of 1, Z, ..., Z^(n-1).
10. Uncertainty: sigma_x sigma_p = hbar / 2 for Gaussians (table in the
    article), larger for another shape.
11. H = (2 - X - X^-1)/2 + (2 - Z - Z^-1)/2 has lowest levels close to
    hbar (k + 1/2) (values in the article for n = 256).
12. Uncertainty for sequences vanishing opposite the origin:
    sigma_x sigma_p >= c hbar / 2 with c = sum_j Re(conj(psi_j) psi_{j+1}),
    2 - 2c = sum_j |psi_{j+1} - psi_j|^2, c = sum_k cos(hbar k) |phi_k|^2,
    c >= 1 - sigma_p^2 / 2, hence
    sigma_x sigma_p >= (hbar / 2)(1 - sigma_p^2 / 2);
    the one-point sequence has c = 0 and sigma_p close to pi / sqrt(3).
13. Numbers of nonzero components: N_x N_k >= n, with equality for a
    one-point sequence and for a wave.
14. Multipliers on waves used in the proofs: 2 - X - X^-1 multiplies
    the wave of wave number k by 2 - 2 cos(hbar k) <= (hbar k)^2, and
    (X^-1 - X) / 2 multiplies it by i sin(hbar k).
15. Under H = P^2 / 2m, a lump with momentum near p0 moves at velocity
    p0 / m.
16. Index form used in the article (alpha = 2 pi / n is the angle called
    hbar in the items above): sigma_j sigma_k >= n / 4 pi * (1 - (alpha
    sigma_k)^2 / 2), the table for n = 256, k lambda = n, and the
    conversion x = eps j, p = eta k with hbar = eps eta / alpha:
    QP - PQ = i hbar on a Gaussian, sigma_x sigma_p >= hbar / 2 *
    (1 - (eps sigma_p / hbar)^2 / 2), and E0 alpha = hbar Omega for the
    oscillator.
17. Time evolution in the model, i dpsi/dt = G psi (no units):
    G0 = (2 - X - X^-1) / 2 maps psi_j to psi_j - (psi_(j+1) + psi_(j-1)) / 2
    and multiplies the wave k by 1 - cos(alpha k); |phi_k|^2 is conserved;
    a lump around the wave number k0 moves by about alpha k0 per unit time
    (exactly the mean of sin(alpha k); values of the figure for n = 256, t = 150);
    with G = G0 - f alpha J the mean wave number grows as f t and the lump
    moves by about alpha f t^2 / 2; conversion m = eta tau / (eps alpha)
    = hbar tau / eps^2, p = m v, (hbar / tau) G0 ~ P^2 / 2m and the force
    eta f / tau = -dV/dx.
18. Differences (n = 64, origin-centered indices):
    (1 - X)(Z - 1) - (Z - 1)(1 - X) = (w - 1) X Z exactly;
    J X - X J = X and Delta = 1 - X satisfies Delta J - J Delta = X away
    from the seam; Delta
    multiplies the wave k by 1 - w^(-k); G0 = (1 - X)(1 - X^-1) / 2;
    S = (X^-1 - X) / 2 multiplies the wave k by i sin(alpha k) and
    S J - J S = 1 - G0 away from the seam, so with Q = eps J,
    P = -(i eta / alpha) S: QP - PQ = i hbar (1 - G0), P multiplies the
    wave k by (eta / alpha) sin(alpha k) = m v with v = (eps / tau)
    sin(alpha k); (hbar / tau)(1 - cos(alpha k)) ~ p^2 / 2m.
"""

import numpy as np

rng = np.random.default_rng(0)


def ops(n):
    w = np.exp(2j * np.pi / n)
    Z = np.diag(w ** np.arange(n))
    X = np.roll(np.eye(n), 1, axis=0)  # (X psi)_j = psi_{j-1}
    return w, X, Z


def mpow(A, k):
    return np.linalg.matrix_power(A, k)


# 1, 4
for n in range(2, 9):
    w, X, Z = ops(n)
    I = np.eye(n)
    psi = np.arange(n) + 1.0
    assert np.allclose((X @ psi)[1:], psi[:-1]) and (X @ psi)[0] == psi[-1]
    assert np.allclose(mpow(X, n), I) and np.allclose(mpow(Z, n), I)
    assert np.allclose(Z @ X, w * X @ Z)
    for k in range(n):
        for l in range(n):
            assert np.allclose(
                mpow(Z, l) @ mpow(X, k), w ** (k * l) * mpow(X, k) @ mpow(Z, l)
            )
    a, b = rng.normal(size=2)
    assert np.allclose(mpow(a * X + b * Z, n), (a**n + b**n) * I)
print("1, 4: relations and (aX+bZ)^n = a^n+b^n  ok")

# 2
w, X, Z = ops(2)
I = np.eye(2)
p = np.array([3.0, 5.0])
assert np.allclose(X @ p, [5, 3]) and np.allclose(Z @ p, [3, -5])
assert np.allclose(Z @ X @ p, [5, -3]) and np.allclose(X @ Z @ p, [-5, 3])
for J in (X @ Z, 1j * Z, 1j * X):
    assert np.allclose(J @ J, -I)
t = 0.7
q = rng.normal(size=2) + 1j * rng.normal(size=2)
c, s = np.cos(t), np.sin(t)
assert np.allclose(
    (c * I + s * X @ Z) @ q, [q[0] * c - q[1] * s, q[0] * s + q[1] * c]
)
assert np.allclose(
    (c * I + 1j * s * Z) @ q, [np.exp(1j * t) * q[0], np.exp(-1j * t) * q[1]]
)
print("2: 2-level system  ok")

# 3, 5
w, X, Z = ops(3)
q = rng.normal(size=3) + 1j * rng.normal(size=3)
assert np.allclose(X @ q, [q[2], q[0], q[1]])
assert np.allclose(Z @ q, [q[0], w * q[1], w**2 * q[2]])
assert np.allclose(Z @ X @ q, [q[2], w * q[0], w**2 * q[1]])
assert np.allclose(X @ Z @ q, [w**2 * q[2], q[0], w * q[1]])
assert np.allclose(X @ X @ Z + X @ Z @ X + Z @ X @ X, 0)
assert np.allclose(X @ Z @ Z + Z @ X @ Z + Z @ Z @ X, 0)
basis = [(mpow(X, a) @ mpow(Z, b)).ravel() for a in range(3) for b in range(3)]
assert np.linalg.matrix_rank(np.array(basis)) == 9
print("3, 5: 3-level system  ok")

# 6: discrete Fourier transform phi_k = n^(-1/2) sum_j w^(-jk) psi_j
for n in (2, 3, 4, 7):
    w, X, Z = ops(n)
    F = np.array([[w ** (-j * k) for j in range(n)] for k in range(n)]) / np.sqrt(n)
    Fi = F.conj().T
    assert np.allclose(F @ Fi, np.eye(n))  # inverse formula, sums preserved
    for k in range(n):
        vk = w ** (np.arange(n) * k)
        assert np.allclose(X @ vk, w ** (-k) * vk)
        assert np.allclose(Z @ vk, w ** (np.arange(n) * (k + 1)))
    assert np.allclose(F @ Z @ Fi, X)  # Z shifts phi
    assert np.allclose(F @ X @ Fi, np.linalg.inv(Z))  # X rotates phi backwards
w, X, Z = ops(2)
F = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
q = rng.normal(size=2)
assert np.allclose(F @ q, [(q[0] + q[1]) / np.sqrt(2), (q[0] - q[1]) / np.sqrt(2)])
w, X, Z = ops(4)
assert np.isclose(w, 1j)
F = np.array([[w ** (-j * k) for j in range(4)] for k in range(4)]) / 2
assert np.allclose(F @ (np.array([1, 1j, -1, -1j]) / 2), [0, 1, 0, 0])
assert np.allclose(F @ np.array([1, 0, 0, 0]), [0.5] * 4)
print("6: discrete Fourier transform  ok")

# 7: toy model, hbar = 2 pi / n, x_j = hbar j in (-pi, pi]
print("7: n, |X-(1-iP)|, |Z-(1+iQ)|, |(ZX-XZ)-i hbar|, |(2-X-X^-1)-P^2|/hbar")
prev = None
for n in (64, 256, 1024, 4096):
    w, X, Z = ops(n)
    hbar = 2 * np.pi / n
    assert np.isclose(w, np.exp(1j * hbar))
    j = (np.arange(n) + n // 2) % n - n // 2
    x = hbar * j
    assert np.allclose(np.diag(Z), np.exp(1j * x))
    s = np.sqrt(hbar / 2)  # concentrated in both x and p
    psi = np.exp(-(x**2) / (4 * s * s))
    d1 = -x / (2 * s * s) * psi
    d2 = (x**2 / (4 * s**4) - 1 / (2 * s * s)) * psi
    nrm = np.linalg.norm(psi)
    e1 = np.linalg.norm(X @ psi - (psi - hbar * d1)) / nrm
    e2 = np.linalg.norm(Z @ psi - (psi + 1j * x * psi)) / nrm
    e3 = np.linalg.norm((Z @ X - X @ Z) @ psi - 1j * hbar * psi) / nrm / hbar
    Xi = X.T
    e4 = np.linalg.norm((2 * psi - X @ psi - Xi @ psi) + hbar**2 * d2) / nrm / hbar
    print(f"  {n:5d} {e1:.2e} {e2:.2e} {e3:.2e} {e4:.2e}")
    if prev is not None:
        assert all(a < b for a, b in zip((e1, e2, e3, e4), prev))
    prev = (e1, e2, e3, e4)

# 8: P e^(ikx) = hbar k e^(ikx) (finite difference), p = hbar k = h / lambda
hbar, k, x0, d = 2 * np.pi / 256, 5, 0.3, 1e-6
f = lambda x: np.exp(1j * k * x)
Pf = -1j * hbar * (f(x0 + d) - f(x0 - d)) / (2 * d)
assert np.isclose(Pf, hbar * k * f(x0))
assert np.isclose(f(x0 + 2 * np.pi / k), f(x0))
assert np.isclose(hbar * k, 2 * np.pi * hbar / (2 * np.pi / k))
n = 256
assert np.isclose((2 * np.pi) ** 2 / n, 2 * np.pi * (2 * np.pi / n))
print("8: wave number and momentum  ok")

# 10: uncertainty, sigma_x sigma_p = hbar / 2 for Gaussians (n = 256)
n = 256
w, X, Z = ops(n)
hbar = 2 * np.pi / n
j = (np.arange(n) + n // 2) % n - n // 2
x = p = hbar * j
F = np.exp(-2j * np.pi * np.outer(np.arange(n), np.arange(n)) / n) / np.sqrt(n)
print(f"10: hbar = {hbar:.4f}; sigma_x, sigma_p, product / hbar")
for s in (0.05, np.sqrt(hbar / 2), 0.6):
    psi = np.exp(-(x**2) / (4 * s * s))
    psi /= np.linalg.norm(psi)
    phi = F @ psi
    sx = np.sqrt(np.sum(x**2 * abs(psi) ** 2))
    sp = np.sqrt(np.sum(p**2 * abs(phi) ** 2))
    print(f"  {sx:.3f} {sp:.3f} {sx * sp / hbar:.3f}")
    assert np.isclose(sx * sp / hbar, 0.5, atol=1e-3)
# a non-Gaussian shape gives a larger product
psi = np.where(abs(x) < 0.3, 1.0, 0.0)
psi /= np.linalg.norm(psi)
phi = F @ psi
assert np.sqrt(np.sum(x**2 * abs(psi) ** 2) * np.sum(p**2 * abs(phi) ** 2)) > hbar / 2

# 11: H = (2-X-X^-1)/2 + (2-Z-Z^-1)/2 has levels close to hbar (k + 1/2)
print("11: lowest levels of H in units of hbar")
for n in (64, 256, 1024):
    w, X, Z = ops(n)
    hbar = 2 * np.pi / n
    H = (4 * np.eye(n) - X - X.T - Z - Z.conj().T) / 2
    E = np.linalg.eigvalsh(H)[:4] / hbar
    print(f"  {n:5d}", np.round(E, 4))
assert np.allclose(E, [0.5, 1.5, 2.5, 3.5], atol=0.02)

# 9
n = 7
w, X, Z = ops(n)
v = rng.normal(size=n)
cb = [sum(v[j] * w ** (-j * b) for j in range(n)) / n for b in range(n)]
assert np.allclose(sum(cb[b] * mpow(Z, b) for b in range(n)), np.diag(v))
print("9: pointwise multiplication is a polynomial in Z  ok")

# 12: uncertainty inequality with the seam condition (n = 256, hbar, x, p, F from 10)
n = 256
hbar = 2 * np.pi / n
for t in range(2000):
    width = rng.uniform(0.5, n / 2)
    psi = (rng.normal(size=n) + 1j * rng.normal(size=n)) * np.exp(-((j / width) ** 2))
    psi[n // 2] = 0  # opposite the origin
    psi /= np.linalg.norm(psi)
    phi = F @ psi
    sx = np.sqrt(np.sum(x**2 * abs(psi) ** 2))
    sp = np.sqrt(np.sum(p**2 * abs(phi) ** 2))
    nxt = np.roll(psi, -1)
    c = np.sum((psi.conj() * nxt).real)
    assert np.isclose(2 - 2 * c, np.sum(abs(nxt - psi) ** 2))
    assert np.isclose(c, np.sum(np.cos(p) * abs(phi) ** 2))
    assert c >= 1 - sp**2 / 2 - 1e-12
    assert sx * sp >= abs(c) * hbar / 2 - 1e-12
    assert sx * sp >= hbar / 2 * (1 - sp**2 / 2) - 1e-12
u0 = np.zeros(n)
u0[0] = 1
phi = F @ u0
assert np.isclose(np.sum((u0 * np.roll(u0, -1)).real), 0)
sp = np.sqrt(np.sum(p**2 * abs(phi) ** 2))
assert abs(sp - np.pi / np.sqrt(3)) < 1e-3 and 1 - sp**2 / 2 < 0
assert 1 - 0.2**2 / 2 >= 0.98
print(f"12: uncertainty inequality  ok (one-point sequence: sigma_p = {sp:.3f})")

# 13: N_x N_k >= n
for n in (8, 9, 12, 30):
    idx = np.arange(n)
    Fn = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
    for t in range(1000):
        psi = rng.normal(size=n) + 1j * rng.normal(size=n)
        psi[rng.random(n) < rng.random()] = 0
        if t % 4 == 0:  # periodic combs reach equality
            d = rng.choice([q for q in range(1, n + 1) if n % q == 0])
            psi = np.zeros(n, complex)
            psi[::d] = 1
        if not psi.any():
            continue
        psi /= np.linalg.norm(psi)
        phi = Fn @ psi
        Nx = np.sum(abs(psi) > 1e-12)
        Nk = np.sum(abs(phi) > 1e-9)
        assert np.max(abs(phi) ** 2) <= Nx / n + 1e-12
        assert Nx * Nk >= n
    u0 = np.zeros(n)
    u0[0] = 1
    assert np.sum(abs(Fn @ u0) > 1e-9) == n
    wave = np.exp(2j * np.pi * idx / n) / np.sqrt(n)
    assert np.sum(abs(Fn @ wave) > 1e-9) == 1
# equally spaced example: n = 12, every 3rd site (4 sites) -> every 4th wave (3 waves)
idx = np.arange(12)
F12 = np.exp(-2j * np.pi * np.outer(idx, idx) / 12) / np.sqrt(12)
comb = np.zeros(12)
comb[::3] = 0.5
assert np.array_equal(np.nonzero(abs(F12 @ comb) > 1e-9)[0], [0, 4, 8])
print("13: N_x N_k >= n  ok")

# 14: multipliers on waves (n odd, indices on both sides of the origin)
n = 129
l = n // 2
w, X, Z = ops(n)
hbar = 2 * np.pi / n
idx = np.arange(n)
j = (idx + l) % n - l
F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
assert np.allclose(2 * np.eye(n) - X - X.T, F.conj().T @ np.diag(2 - 2 * np.cos(hbar * j)) @ F)
assert np.all(2 - 2 * np.cos(hbar * j) <= (hbar * j) ** 2 + 1e-15)
assert np.allclose((X.T - X) / 2, F.conj().T @ np.diag(1j * np.sin(hbar * j)) @ F)
print("14: multipliers on waves  ok")

# 15: a lump with momentum p0 moves at velocity p0 / m under H = P^2 / 2m
n = 4001
l = n // 2
hbar = 2 * np.pi / n
idx = np.arange(n)
j = (idx + l) % n - l
x = hbar * j
F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
m = 2.0
for k0 in (40, -80):
    p0 = hbar * k0
    psi = np.exp(-(x**2) / (2 * 40 * hbar)) * np.exp(1j * k0 * x)
    psi /= np.linalg.norm(psi)
    for kinetic in ((hbar * j) ** 2, 2 - 2 * np.cos(hbar * j)):  # exact P^2 and 2 - X - X^-1
        t = 2.0
        psi_t = F.conj().T @ (np.exp(-1j * kinetic / (2 * m) * t / hbar) * (F @ psi))
        mean = np.sum(x * abs(psi_t) ** 2)
        assert abs(mean - p0 / m * t) < 0.01 * abs(p0 / m * t)
print("15: velocity of a lump = p0 / m  ok")

# 16: index form and conversion to physical units
n = 256
alpha = 2 * np.pi / n
idx = np.arange(n)
j = (idx + n // 2) % n - n // 2
F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
for sd, row in zip((2.0, np.sqrt(n / (4 * np.pi)), 24.0), ((2.00, 10.19), (4.51, 4.51), (24.00, 0.85))):
    psi = np.exp(-(j**2) / (4 * sd**2))
    psi /= np.linalg.norm(psi)
    phi = F @ psi
    sj = np.sqrt(np.sum(j**2 * abs(psi) ** 2))
    sk = np.sqrt(np.sum(j**2 * abs(phi) ** 2))
    assert abs(sj - row[0]) < 0.006 and abs(sk - row[1]) < 0.006
    assert abs(sj * sk - 20.37) < 0.005
tested = 0
for t in range(500):
    psi = (rng.normal(size=n) + 1j * rng.normal(size=n)) * np.exp(-(j**2) / (2 * rng.uniform(1, 400)))
    psi[abs(j) > n // 2 - 2] = 0
    psi /= np.linalg.norm(psi)
    phi = F @ psi
    # the proof only uses the second moments about the origin
    sj = np.sqrt(np.sum(j**2 * abs(psi) ** 2))
    sk = np.sqrt(np.sum(j**2 * abs(phi) ** 2))
    assert sj * sk >= n / (4 * np.pi) * (1 - (alpha * sk) ** 2 / 2) - 1e-9
    tested += 1
assert tested == 500
k = 8
assert np.allclose(np.roll(np.exp(1j * alpha * k * idx), n // k), np.exp(1j * alpha * k * idx))  # k * lambda = n
eps, eta = 1.6e-35, 3.0e-3  # arbitrary spacings
hbar = eps * eta / alpha
assert np.isclose(hbar, eps * eta * n / (2 * np.pi))
assert np.isclose(eps * eta * n / (4 * np.pi), hbar / 2)
sj, sk = 4.0, 3.0
assert np.isclose(alpha * sk, eps * (eta * sk) / hbar)
E0 = 2.5
m, Omega = hbar**2 / (E0 * eps**2), E0 * alpha / hbar
assert np.isclose(1 / (2 * m), E0 * (eps / hbar) ** 2 / 2)
assert np.isclose(m * Omega**2 / 2, E0 * (eta / hbar) ** 2 / 2)
assert np.isclose(E0 * alpha, hbar * Omega)
print("16: index form, conversion to physical units  ok")

# 17: time evolution in the model
def evolve(G, t, psi):
    w, U = np.linalg.eigh(G)
    return U @ (np.exp(-1j * t * w) * (U.conj().T @ psi))


for n, sd, cases in ((256, 12.0, ((0, 0.0), (8, 29.0), (16, 57.0))), (512, 20.0, ((5, None), (-10, None)))):
    alpha = 2 * np.pi / n
    idx = np.arange(n)
    j = (idx + n // 2) % n - n // 2
    _, X, Z = ops(n)
    F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
    G0 = (2 * np.eye(n) - X - X.conj().T) / 2
    psi = rng.normal(size=n) + 1j * rng.normal(size=n)
    assert np.allclose(G0 @ psi, psi - (np.roll(psi, -1) + np.roll(psi, 1)) / 2)
    assert np.allclose(F @ G0 @ F.conj().T, np.diag(1 - np.cos(alpha * idx)))
    t = 150.0
    for k0, shown in cases:
        psi = np.exp(-(j**2) / (4 * sd**2)) * np.exp(1j * alpha * k0 * j)
        psi /= np.linalg.norm(psi)
        end = evolve(G0, t, psi)
        assert np.isclose(np.linalg.norm(end), 1)
        assert np.allclose(abs(F @ end), abs(F @ psi))
        move = np.sum(j * abs(end) ** 2) - np.sum(j * abs(psi) ** 2)
        # exactly, the mean velocity is the mean of sin(alpha k)
        assert abs(move - np.sum(np.sin(alpha * j) * abs(F @ psi) ** 2) * t) < 1e-3
        assert abs(move - alpha * k0 * t) <= 0.03 * abs(alpha * k0 * t) + 1e-9
        if shown is not None:
            assert abs(move - shown) < 0.6
n, sd, f = 512, 16.0, 0.14
alpha = 2 * np.pi / n
idx = np.arange(n)
j = (idx + n // 2) % n - n // 2
_, X, Z = ops(n)
F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
G = (2 * np.eye(n) - X - X.conj().T) / 2 - f * alpha * np.diag(j)
psi = np.exp(-(j**2) / (4 * sd**2)).astype(complex)
psi /= np.linalg.norm(psi)
for t in (110.0, 220.0, 330.0):
    end = evolve(G, t, psi)
    assert abs(np.sum(j * abs(F @ end) ** 2) - f * t) < 0.01
    move = np.sum(j * abs(end) ** 2)
    assert abs(move - alpha * f * t**2 / 2) < 0.03 * alpha * f * t**2 / 2
eps, eta, tau = 1.6e-35, 3.0e-3, 4.0e-7  # arbitrary spacings
hbar = eps * eta / alpha
m = eta * tau / (eps * alpha)
assert np.isclose(m, hbar * tau / eps**2)
k = 7.0
assert np.isclose(eta * k, m * (eps * alpha * k / tau))  # p = m v
assert np.isclose(hbar / tau * (eps / hbar) ** 2 / 2, 1 / (2 * m))  # (hbar/tau) G0 ~ P^2 / 2m
assert np.isclose(eta * f / tau, -(hbar / tau) * (-f * alpha) / eps)  # force = -dV/dx
assert np.isclose(hbar / tau, hbar**2 / (m * eps**2))  # E0 of item 16
print("17: time evolution in the model  ok")

# 18: differences
n = 64
alpha = 2 * np.pi / n
idx = np.arange(n)
j = (idx + n // 2) % n - n // 2
w, X, Z = ops(n)
Xi = X.conj().T
I = np.eye(n)
F = np.exp(-2j * np.pi * np.outer(idx, idx) / n) / np.sqrt(n)
J = np.diag(j).astype(complex)
assert np.allclose((I - X) @ (Z - I) - (Z - I) @ (I - X), (w - 1) * X @ Z)
assert np.allclose(Z @ X - X @ Z, (Z - I) @ X - X @ (Z - I))
D = I - X
G0 = (2 * I - X - Xi) / 2
S = (Xi - X) / 2
assert np.allclose(G0, (I - X) @ (I - Xi) / 2)
assert np.allclose(F @ D @ F.conj().T, np.diag(1 - w ** (-idx)))
assert np.allclose(F @ S @ F.conj().T, np.diag(1j * np.sin(alpha * idx)))
seam = [k for k in range(n) if abs(j[k]) >= n // 2 - 1]  # rows and columns touching the seam
keep = np.ones(n, bool)
keep[seam] = False
for A, B in ((J @ X - X @ J, X), (D @ J - J @ D, X), (S @ J - J @ S, I - G0)):
    assert np.allclose((A - B)[np.ix_(keep, keep)], 0)
    assert not np.allclose(A, B)  # fails at the seam
psi = np.exp(-(j**2) / 20.0) * np.exp(0.3j * j)
assert abs(psi[seam]).max() < 1e-8
for A, B in ((D @ J - J @ D, X), (S @ J - J @ S, I - G0)):
    assert np.allclose(A @ psi, B @ psi)
eps, eta, tau = 1.6e-35, 3.0e-3, 4.0e-7
hbar = eps * eta / alpha
m = hbar * tau / eps**2
Q, P = eps * J, -1j * eta / alpha * S
assert np.allclose((Q @ P - P @ Q) @ psi, 1j * hbar * (I - G0) @ psi, atol=1e-12 * hbar)
k = 5
assert np.isclose(eta / alpha * np.sin(alpha * k), m * eps / tau * np.sin(alpha * k))
k = 1
p1 = eta * k
assert abs(hbar / tau * (1 - np.cos(alpha * k)) - p1**2 / (2 * m)) < 1e-3 * p1**2 / (2 * m)
print("18: differences  ok")
