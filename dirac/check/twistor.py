"""Checks for dirac/twistor.md (twistors: light rays as points).

Conventions: X^ = x_0 I + sum x_k sigma_k (matrix of x gamma_0), X' = adj X^ = x_0 I - sum x_k sigma_k
(matrix of gamma_0 x).  A twistor is Z = (xi, eta) in C^2 + C^2 with the incidence relation
xi = i X' eta and the Hermitian form <Z, Z> = xi^dagger eta + eta^dagger xi.

1. Null vectors: K^ = eta eta^dagger is Hermitian with det 0 and k_0 = eta^dagger eta / 2 > 0,
   k_j = eta^dagger sigma_j eta / 2; (R eta)(R eta)^dagger = R K^ R^dagger; a phase of eta drops out.
   Moebius action on the ratio eta_2 / eta_1.
2. adj(K^) eta = 0, so xi = i X' eta is constant along the ray x + s k.  Under x -> R x R~
   (X^ -> R X^ R^dagger), X' -> R^{-dagger} X' R^{-1} and xi -> R^{-dagger} xi.
3. xi^dagger eta + eta^dagger xi = 0 for real x.  Conversely, for a null twistor the Hermitian
   solutions of X' eta = -i xi are X'_0 + s adj(eta eta^dagger), i.e. the ray with direction k.
   The form has signature (2, 2).
4. det(X' - Y') = (x - y)^2: the lines L_x, L_y meet iff x - y is null.
5. Translations, Lorentz transformations, dilations and special conformal transformations as
   4x4 matrices preserving the form; the translation generator squares to 0; the special
   conformal transformation acts by X'^{-1} -> X'^{-1} - B.  Dimension count 4 + 6 + 1 + 4 = 15.
6. Hestenes form: for an even element psi with matrix (c_1, c_2), eta = c_1, xi = eps conj(c_2)
   (eps = [[0, 1], [-1, 0]]).  Left multiplication by a rotor is the Lorentz action on Z;
   <Z, Z> = 2 <psi psi~>_0; i Z corresponds to psi omega sigma_3; the chiral parts are psi P_+ and
   psi P_-; the translation by a is psi -> psi + omega a psi P_+ gamma_0 (sign checked here);
   Pauli spinors (commuting with gamma_0) give xi = eta.
7. Non-null twistors: complex solutions form a totally null plane (alpha plane).
   Robinson congruence: the rays W with <Z, W> = 0 for Z = ((0, a), (0, 1)).  At x_0 = 0 the
   direction through x is that of q k q^* with q = a - x_1 i - x_2 j - x_3 k, which is tangent
   to the stereographic image of the Hopf fibres (checked at rational points).  At time x_0 the
   pattern is shifted: x_3 is replaced by x_3 + x_0.
8. Penrose transform: sum_k (sigma_k eta)(sigma_k eta)^T = eta eta^T, so any holomorphic function
   of xi = i X' eta solves the wave equation; the contour integral of 1/(xi_1 xi_2) gives 1/x^2.
"""

import random

import sympy as sp

from common.clifford import Alg, mv

S = Alg(1, 3)
g = S.e
g0 = g[0]
sg = [g[k] * g0 for k in (1, 2, 3)]
w = S.I
I2 = sp.eye(2)
pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
eps = sp.Matrix([[0, 1], [-1, 0]])


def eq(A, B):
    return all(sp.simplify(sp.expand(v)) == 0 for v in (mv(A) - mv(B)).d.values())


def meq(M, N):
    return sp.simplify(sp.expand(M - N)) == sp.zeros(*M.shape)


def hat(x):
    """Matrix of x gamma_0 for components x = (x_0, x_1, x_2, x_3)."""
    return x[0] * I2 + sum((x[k + 1] * pauli[k] for k in range(3)), sp.zeros(2))


def chk(x):
    """Matrix of gamma_0 x (the adjugate of hat)."""
    return x[0] * I2 - sum((x[k + 1] * pauli[k] for k in range(3)), sp.zeros(2))


def vec(x):
    return sum((x[m] * g[m] for m in range(4)), S.zero())


def sq(x):
    return x[0] ** 2 - x[1] ** 2 - x[2] ** 2 - x[3] ** 2


def form(Z, W):
    """<Z, W> = xi_Z^dagger eta_W + eta_Z^dagger xi_W."""
    return sp.expand((Z[0].H * W[1] + Z[1].H * W[0])[0])


ebasis = [mv(1, S.neg)] + sg + [w * x for x in sg] + [w]
emats = [I2] + pauli + [sp.I * p for p in pauli] + [sp.I * I2]


def coords(X):
    out = []
    for b in ebasis:
        n = (b * b.rev()).scalar()
        out.append(sp.expand((X * b.rev()).scalar() / n))
    return out


def mat(X):
    return sum((c * M for c, M in zip(coords(X), emats)), sp.zeros(2))


def rnd_even(seed):
    r = random.Random(seed)
    return sum((r.randint(-3, 3) * b for b in ebasis), S.zero())


def rnd_c2(seed):
    r = random.Random(seed)
    return sp.Matrix([r.randint(-3, 3) + sp.I * r.randint(-3, 3) for _ in range(2)])


def rnd_x(seed):
    r = random.Random(seed)
    return [sp.Integer(r.randint(-4, 4)) for _ in range(4)]


def rnd_sl2(seed):
    r = random.Random(seed)
    a, b, c = (r.randint(-2, 2) + sp.I * r.randint(-2, 2) for _ in range(3))
    a = a if a != 0 else sp.Integer(1)
    return sp.Matrix([[a, b], [c, (1 + b * c) / a]])


e1, e2 = sp.symbols("eta1 eta2")
eta_s = sp.Matrix([e1, e2])
xs = sp.symbols("x0:4", real=True)

print("1. null vectors and spinors")
for seed in range(5):
    eta = rnd_c2(seed)
    K = eta * eta.H
    assert meq(K, K.H) and sp.expand(K.det()) == 0
    k = [sp.expand((eta.H * eta)[0] / 2)] + [sp.expand((eta.H * p * eta)[0] / 2) for p in pauli]
    assert meq(hat(k), K) and sp.simplify(sq(k)) == 0
    assert all(sp.im(c) == 0 for c in k) and (k[0] > 0 or eta == sp.zeros(2, 1))
    R = rnd_sl2(seed)
    assert sp.simplify(R.det() - 1) == 0
    assert meq((R * eta) * (R * eta).H, R * K * R.H)
    ph = sp.exp(sp.I * sp.Rational(3, 7))
    assert meq((ph * eta) * (ph * eta).H, K)
a_, b_, c_, d_, z_ = sp.symbols("a b c d zeta")
img = sp.Matrix([[a_, b_], [c_, d_]]) * sp.Matrix([1, z_])
assert sp.simplify(img[1] / img[0] - (c_ + d_ * z_) / (a_ + b_ * z_)) == 0
print("   ok")

print("2. incidence relation along a ray, Lorentz transformation")
for seed in range(5):
    eta, x = rnd_c2(seed), rnd_x(seed + 10)
    K = eta * eta.H
    assert meq(K.adjugate() * eta, sp.zeros(2, 1))
    assert meq(hat(x).adjugate(), chk(x))
    k = [sp.expand((eta.H * eta)[0] / 2)] + [sp.expand((eta.H * p * eta)[0] / 2) for p in pauli]
    s = sp.Symbol("s", real=True)
    xs_ = [x[m] + s * k[m] for m in range(4)]
    assert meq(sp.I * chk(xs_) * eta, sp.I * chk(x) * eta)
    R = rnd_sl2(seed)
    Xn = R * hat(x) * R.H
    assert meq(Xn.adjugate(), (R.H).inv() * chk(x) * R.inv())
    assert meq(sp.I * Xn.adjugate() * (R * eta), (R.H).inv() * (sp.I * chk(x) * eta))
print("   ok")

print("3. null condition, reconstruction of the ray, signature")
for seed in range(5):
    eta, x = rnd_c2(seed), rnd_x(seed + 10)
    if eta == sp.zeros(2, 1):
        continue
    xi = sp.I * chk(x) * eta
    assert form((xi, eta), (xi, eta)) == 0
    a = -sp.I * xi
    n2 = (eta.H * eta)[0]
    X0 = (a * eta.H + eta * a.H) / n2 - (eta.H * a)[0] / n2**2 * eta * eta.H
    assert meq(X0, X0.H) and meq(X0 * eta, a)
    # the Hermitian matrices killing eta are multiples of adj(eta eta^dagger)
    perp = sp.Matrix([-sp.conjugate(eta[1]), sp.conjugate(eta[0])])
    assert sp.expand((eta.H * perp)[0]) == 0
    assert meq(perp * perp.H, (eta * eta.H).adjugate())
    assert meq((perp * perp.H).adjugate(), eta * eta.H)
    # so the solutions are x_0 + s k: check that x itself is one of them
    diff = chk(x) - X0
    assert meq(diff * eta, sp.zeros(2, 1))
G = sp.Matrix(sp.BlockMatrix([[sp.zeros(2), I2], [I2, sp.zeros(2)]]))
assert sorted(G.eigenvals(multiple=True)) == [-1, -1, 1, 1]
print("   ok")

print("4. lines meet iff null separated")
ys = sp.symbols("y0:4", real=True)
assert sp.expand((chk(xs) - chk(ys)).det() - sq([xs[m] - ys[m] for m in range(4)])) == 0
assert sp.expand(chk(xs).det() - sq(xs)) == 0
print("   ok")

print("5. conformal group as 4x4 matrices")


def blk(A, B, C, D):
    return sp.Matrix(sp.BlockMatrix([[A, B], [C, D]]))


def preserves(M):
    return meq(M.H * G * M, G)


av = rnd_x(3)
T = blk(I2, sp.I * chk(av), sp.zeros(2), I2)
N = blk(sp.zeros(2), sp.I * chk(av), sp.zeros(2), sp.zeros(2))
assert preserves(T) and meq(N * N, sp.zeros(4)) and meq(T, sp.eye(4) + N)
R = rnd_sl2(4)
L = blk((R.H).inv(), sp.zeros(2), sp.zeros(2), R)
assert preserves(L) and sp.simplify(L.det() - 1) == 0
lam = sp.Symbol("lambda", real=True)
Dl = blk(sp.exp(lam / 2) * I2, sp.zeros(2), sp.zeros(2), sp.exp(-lam / 2) * I2)
assert preserves(Dl) and sp.simplify(Dl.det() - 1) == 0
bv = rnd_x(5)
C = blk(I2, sp.zeros(2), sp.I * hat(bv), I2)
assert preserves(C) and C.det() == 1 and T.det() == 1
# actions on the incidence relation
x = rnd_x(6)
eta = rnd_c2(7)
Z = sp.Matrix.vstack(sp.I * chk(x) * eta, eta)
ZT = T * Z
assert meq(ZT[:2, :], sp.I * chk([x[m] + av[m] for m in range(4)]) * ZT[2:, :])
ZD = Dl * Z
assert meq(ZD[:2, :], sp.I * chk([sp.exp(lam) * c for c in x]) * ZD[2:, :])
ZC = C * Z
Xc = (chk(x).inv() - hat(bv)).inv()
assert meq(ZC[:2, :], sp.I * Xc * ZC[2:, :])
# X'^{-1} = X^ / x^2, so X'^{-1} -> X'^{-1} - B^ is inversion, translation by -b, inversion
assert meq(chk(xs).inv() * sq(xs), hat(xs))
print("   translation, Lorentz, dilation, special conformal: ok (4 + 6 + 1 + 4 = 15)")

print("6. Hestenes form")
Pp = (mv(1, S.neg) + sg[2]) / 2
Pm = (mv(1, S.neg) - sg[2]) / 2


def twistor(psi):
    M = mat(psi)
    return eps * M[:, 1].conjugate(), M[:, 0]


for seed in range(5):
    psi = rnd_even(seed)
    xi, eta = twistor(psi)
    Zc = sp.Matrix.vstack(xi, eta)
    # the form is twice the scalar part of psi psi~
    assert sp.expand(form((xi, eta), (xi, eta)) - 2 * (psi * psi.rev()).scalar()) == 0
    # left multiplication by an even element with det 1 (use a rotor built from a boost and a rotation)
    th, et = sp.Rational(1, 3), sp.Rational(2, 5)
    Rm = (sp.cos(th) - w * sg[2] * sp.sin(th)) * (sp.cosh(et) + sg[0] * sp.sinh(et))
    assert eq(Rm * Rm.rev(), 1)
    Rh = mat(Rm)
    xi2, eta2 = twistor(Rm * psi)
    assert meq(eta2, Rh * eta) and meq(xi2, (Rh.H).inv() * xi)
    # complex structure
    xi3, eta3 = twistor(psi * w * sg[2])
    assert meq(xi3, sp.I * xi) and meq(eta3, sp.I * eta)
    # chiral parts
    xi4, eta4 = twistor(psi * Pp)
    assert meq(eta4, eta) and meq(xi4, sp.zeros(2, 1))
    xi5, eta5 = twistor(psi * Pm)
    assert meq(eta5, sp.zeros(2, 1)) and meq(xi5, xi)
    # translation
    a = rnd_x(seed + 20)
    sign = None
    for sgn in (1, -1):
        xi6, eta6 = twistor(psi + sgn * w * vec(a) * psi * Pp * g0)
        if meq(eta6, eta) and meq(xi6, xi + sp.I * chk(a) * eta):
            sign = sgn
    assert sign is not None
    tsign = sign
    # Pauli spinors: psi commuting with gamma_0
    ph = (psi + g0 * psi * g0) / 2
    xi7, eta7 = twistor(ph)
    assert meq(xi7, eta7)
    # gamma_5 (right sigma_3) swaps... check the Dirac adjoint in the chiral representation
    assert sp.expand(form((xi, eta), (xi, eta)) - (Zc.H * G * Zc)[0]) == 0
print(f"   translation: psi -> psi {'+' if tsign > 0 else '-'} omega a psi P_+ gamma_0")
# flow of the chiral part: (psi P_+) gamma_0 (psi P_+)~ gamma_0 <-> eta eta^dagger
for seed in range(3):
    psi = rnd_even(seed)
    xi, eta = twistor(psi)
    ch = psi * Pp
    J = ch * g0 * ch.rev()
    Jc = [sp.expand((J * g[m]).scalar() * S.sq[m]) for m in range(4)]
    assert meq(hat(Jc), eta * eta.H)
    assert eq(ch * ch.rev(), 0)
print("   flow of psi P_+ is the null vector eta eta^dagger: ok")

print("7. alpha planes and the Robinson congruence")
for seed in range(3):
    eta = rnd_c2(seed + 1)
    perp = sp.Matrix([-sp.conjugate(eta[1]), sp.conjugate(eta[0])])
    v1, v2 = rnd_c2(seed + 30), rnd_c2(seed + 40)
    Y1, Y2 = v1 * perp.H, v2 * perp.H
    assert meq(Y1 * eta, sp.zeros(2, 1))
    assert sp.expand(Y1.det()) == 0 and sp.expand((Y1 + Y2).det()) == 0
a = sp.Symbol("a", real=True, nonzero=True)
x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
Z0 = (sp.Matrix([0, a]), sp.Matrix([0, 1]))
assert form(Z0, Z0) == 2 * a
Xt0 = chk([0, x1, x2, x3])
v = Z0[0] - sp.I * Xt0 * Z0[1]
assert meq(v, sp.Matrix([x2 + sp.I * x1, a - sp.I * x3]))
etaR = sp.Matrix([-sp.conjugate(v[1]), sp.conjugate(v[0])])  # orthogonal to v
W = (sp.I * Xt0 * etaR, etaR)
assert sp.simplify(form(Z0, W)) == 0
kR = [sp.expand((etaR.H * p * etaR)[0]) for p in pauli]
r2 = x1**2 + x2**2 + x3**2


def qmul(A, B):
    a0, a1, a2, a3 = A
    b0, b1, b2, b3 = B
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


# rotation of the k axis by the quaternion q = a - x1 i - x2 j - x3 k: q k q^*
q = (a, -x1, -x2, -x3)
qkq = qmul(qmul(q, (0, 0, 0, 1)), (a, x1, x2, x3))
assert sp.expand(qkq[0]) == 0
qkq = [sp.expand(c) for c in qkq[1:]]
assert qkq == [sp.expand(c) for c in (2 * (x1 * x3 - a * x2), 2 * (x2 * x3 + a * x1), a**2 - x1**2 - x2**2 + x3**2)]
assert all(sp.expand(kR[j] - qkq[j]) == 0 for j in range(3))
assert sp.expand(sum(c**2 for c in qkq) - (a**2 + r2) ** 2) == 0
print("   direction at x_0 = 0 is q k q^* with q = a - x: ok")
# at time x_0 the pattern is the same with x_3 replaced by x_3 + x_0
x0 = sp.Symbol("x0", real=True)
vt = Z0[0] - sp.I * chk([x0, x1, x2, x3]) * Z0[1]
assert meq(vt, v.subs(x3, x3 + x0))
# Hopf fibres on S^3 (unit quaternions p), fibre p e^{k t} or e^{k t} p, stereographic projection
# x = (p1, p2, p3) / (1 - pole p0).  Checked at rational points of S^3 for a = 1 and a = -1.
tt = sp.Symbol("t", real=True)
pts = [
    (sp.Rational(1, 5), sp.Rational(2, 5), sp.Rational(-2, 5), sp.Rational(4, 5)),
    (sp.Rational(-2, 7), sp.Rational(3, 7), sp.Rational(6, 7), sp.Integer(0)),
    (sp.Rational(1, 3), sp.Rational(-2, 3), sp.Rational(0), sp.Rational(2, 3)),
    (sp.Rational(4, 9), sp.Rational(1, 9), sp.Rational(8, 9), sp.Integer(0)),
]
for av in (1, -1):
    found = []
    for side in ("right", "left"):
        for pole in (1, -1):
            ok = True
            for P in pts:
                assert sum(c**2 for c in P) == 1
                rot = (sp.cos(tt), 0, 0, sp.sin(tt))
                Q = qmul(P, rot) if side == "right" else qmul(rot, P)
                proj = [Q[j] / (1 - pole * Q[0]) for j in (1, 2, 3)]
                tang = [sp.diff(c, tt).subs(tt, 0) for c in proj]
                base = [c.subs(tt, 0) for c in proj]
                fv = [c.subs({x1: base[0], x2: base[1], x3: base[2], a: av}, simultaneous=True) for c in qkq]
                cross = [
                    tang[1] * fv[2] - tang[2] * fv[1],
                    tang[2] * fv[0] - tang[0] * fv[2],
                    tang[0] * fv[1] - tang[1] * fv[0],
                ]
                ok = ok and all(sp.simplify(c) == 0 for c in cross)
            if ok:
                found.append((side, pole))
    print(f"   a = {av}: tangent to the stereographic image of the Hopf fibres (side, pole): {found}")
    assert found

print("8. Penrose transform")
outer = sum(((p * eta_s) * (p * eta_s).T for p in pauli), sp.zeros(2))
assert meq(outer, eta_s * eta_s.T)
xi_s = sp.I * chk(xs) * eta_s


def box(F):
    return sp.diff(F, xs[0], 2) - sum(sp.diff(F, xs[k], 2) for k in (1, 2, 3))


for F in (xi_s[0] ** 3 * xi_s[1], sp.exp(xi_s[0] + 2 * xi_s[1]), 1 / (xi_s[0] * xi_s[1]), 1 / (xi_s[0] + e1) ** 2):
    assert sp.simplify(box(F)) == 0
# contour integral of f = 1/(xi_1 xi_2) with eta = (1, zeta): residue at the zero of xi_1
zeta = sp.Symbol("zeta")
xi_z = sp.I * chk(xs) * sp.Matrix([1, zeta])
f = 1 / (xi_z[0] * xi_z[1])
z1 = sp.solve(xi_z[0], zeta)[0]
z2 = sp.solve(xi_z[1], zeta)[0]
# both poles are simple (xi_1, xi_2 are linear in zeta), so Res = 1 / (xi_1' xi_2) etc.
# (sp.residue goes through series expansion and can stall depending on PYTHONHASHSEED)
assert sp.diff(xi_z[0], zeta, 2) == 0 and sp.diff(xi_z[1], zeta, 2) == 0
res1 = sp.simplify((1 / (sp.diff(xi_z[0], zeta) * xi_z[1])).subs(zeta, z1))
res2 = sp.simplify((1 / (xi_z[0] * sp.diff(xi_z[1], zeta))).subs(zeta, z2))
print("   residues:", sp.factor(res1), ",", sp.factor(res2))
assert sp.simplify(res1 - 1 / sq(xs)) == 0 and sp.simplify(res1 + res2) == 0
assert sp.simplify(box(1 / sq(xs))) == 0
assert sp.simplify(z1 - (xs[0] - xs[3]) / (xs[1] - sp.I * xs[2])) == 0
assert sp.simplify(z2 - (xs[1] + sp.I * xs[2]) / (xs[0] + xs[3])) == 0
# the two poles coincide exactly on the light cone
assert sp.simplify(sp.numer(sp.together(z1 - z2)) - sq(xs)) == 0 or sp.simplify(sp.numer(sp.together(z1 - z2)) + sq(xs)) == 0
print("   ok")
print("all checks passed")
