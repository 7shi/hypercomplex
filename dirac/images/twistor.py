"""Draws the figure for twistor.md as SVG (standard library only).

- twistor-robinson.svg: the Robinson congruence at x_0 = 0 for a = 1.  The
  spatial directions of the rays are tangent to the stereographic image of
  the Hopf fibres: the x_3 axis, the circle of radius a in the x_1 x_2 plane
  and circles on a torus between them, each linked once with every other.
  Arrowheads show the direction n(x) = q k q^* / |q|^2, q = a - x.

Usage: uv run dirac/images/twistor.py
PNG (for upload, not tracked):
    rsvg-convert dirac/images/twistor-robinson.svg -o dirac/images/twistor-robinson.png
"""

from math import atan2, cos, pi, radians, sin, sqrt
from pathlib import Path

DIR = Path(__file__).parent
MAIN, AXIS, TEXT, RING = "#1f5fa8", "#888888", "#333333", "#c0562b"
W, H = 520, 440
CX, CY, SCALE = 260, 225, 112
AZ, EL = radians(-62), radians(52)
A = 1.0


def qmul(p, q):
    a0, a1, a2, a3 = p
    b0, b1, b2, b3 = q
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def fibre(p, n=240):
    """Stereographic image of the Hopf fibre p e^{k t} (projection from p_0 = 1)."""
    pts = []
    for i in range(n + 1):
        t = 2 * pi * i / n
        q = qmul(p, (cos(t), 0, 0, sin(t)))
        d = 1 - q[0]
        pts.append((A * q[1] / d, A * q[2] / d, A * q[3] / d))
    return pts


def field(x):
    """Direction of the ray through x: q k q^* / |q|^2 with q = a - x."""
    x1, x2, x3 = x
    n = (2 * (x1 * x3 - A * x2), 2 * (x2 * x3 + A * x1), A * A - x1 * x1 - x2 * x2 + x3 * x3)
    r = sqrt(sum(c * c for c in n))
    return tuple(c / r for c in n)


def proj(x):
    """Orthographic projection; returns (screen x, screen y, depth)."""
    x1, x2, x3 = x
    u = x1 * cos(AZ) - x2 * sin(AZ)
    v = x1 * sin(AZ) + x2 * cos(AZ)
    return CX + SCALE * u, CY - SCALE * (x3 * cos(EL) - v * sin(EL)), v * cos(EL) + x3 * sin(EL)


def shade(color, depth):
    """Mixes the color with white for far segments (larger depth is farther)."""
    f = min(max((depth + 1.6) / 3.2, 0), 1) * 0.7
    r, g, b = (int(color[i : i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(round(c + (255 - c) * f) for c in (r, g, b))


segs = []


def add(pts, color, width):
    for p, q in zip(pts, pts[1:]):
        a, b = proj(p), proj(q)
        segs.append(((a[2] + b[2]) / 2, a, b, color, width))


def arrowhead(x, color):
    n = field(x)
    a = proj(x)
    b = proj(tuple(x[i] + 0.01 * n[i] for i in range(3)))
    ang = atan2(b[1] - a[1], b[0] - a[0])
    hl, hw = 11, 4.5
    tip = (a[0] + hl / 2 * cos(ang), a[1] + hl / 2 * sin(ang))
    bx, by = tip[0] - hl * cos(ang), tip[1] - hl * sin(ang)
    p1 = (bx - hw * sin(ang), by + hw * cos(ang))
    p2 = (bx + hw * sin(ang), by - hw * cos(ang))
    return (
        a[2] - 0.05,
        f'<polygon points="{tip[0]:.2f},{tip[1]:.2f} {p1[0]:.2f},{p1[1]:.2f} '
        f'{p2[0]:.2f},{p2[1]:.2f}" fill="{shade(color, a[2])}"/>',
    )


heads = []
# fibres on a torus: p = (cos chi, sin chi cos phi, sin chi sin phi, 0)
chi = 1.2
for m in range(8):
    phi = 2 * pi * m / 8
    pts = fibre((cos(chi), sin(chi) * cos(phi), sin(chi) * sin(phi), 0))
    add(pts, MAIN, 1.6)
    heads.append(arrowhead(pts[120], MAIN))
# the circle of radius a in the x_1 x_2 plane (chi = pi / 2)
ring = fibre((0, 1, 0, 0))
add(ring, RING, 2.4)
heads.append(arrowhead(ring[20], RING))
# the x_3 axis (chi = 0)
axis = [(0, 0, -1.9 + 3.8 * i / 60) for i in range(61)]
add(axis, RING, 2.4)
heads.append(arrowhead((0, 0, 1.87), RING))

items = [(d, f'<line x1="{a[0]:.2f}" y1="{a[1]:.2f}" x2="{b[0]:.2f}" y2="{b[1]:.2f}" '
          f'stroke="{shade(c, d)}" stroke-width="{w}" stroke-linecap="round"/>') for d, a, b, c, w in segs]
items += heads
items.sort(key=lambda t: -t[0])

top = proj((0, 0, 1.9))
r1 = proj((0, 0, 0))
body = [s for _, s in items]
body.append(f'<text x="{top[0] + 12:.2f}" y="{top[1] + 6:.2f}" font-style="italic">x<tspan dy="5" font-size="11">3</tspan></text>')
body.append(f'<text x="{W - 150}" y="{H - 22}" fill="{RING}">赤い円：半径 |<tspan font-style="italic">a</tspan>|</text>')
head = (
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
    f'viewBox="0 0 {W} {H}" font-family="Noto Serif, BIZ UDPMincho, serif" font-size="15" fill="{TEXT}">'
)
path = DIR / "twistor-robinson.svg"
path.write_text("\n".join([head, f'<rect width="{W}" height="{H}" fill="#ffffff"/>', *body, "</svg>"]) + "\n")
print(path)
