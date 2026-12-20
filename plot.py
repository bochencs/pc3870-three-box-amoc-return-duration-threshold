"""Generate a TikZ figure. Only the threshold samples use the certified log."""

import re
from pathlib import Path


def rhs(x, y, s):
    q = (
        16.2
        * (0.12 * (4.049 - 1.926 * s) + 0.79 * (x + 0.573))
        / (1 + 16.2 * 0.12 * 0.22)
    )
    h = 0.34 - 0.24 * s
    i = (-0.2932919 - 0.3683 * x - 0.5418 * y) / 1.486
    z = -0.36 * 0.573 + 0.64 * i - y
    f = (
        0.315
        / 0.3683
        * (
            1.762 * (y - x)
            + (q * (y - x) if q >= 0 else -q * (-0.462 - x))
            - 35 * (0.486 + 0.1311 * h)
        )
    )
    g = (
        0.315
        / 0.5418
        * (
            1.762 * (x - y)
            + 1.872 * (-0.573 - y)
            + (q * z if q >= 0 else -q * (x - y))
            - 35 * (-0.997 + 0.6961 * h)
        )
    )
    return f, g, q


def trajectory(duration):
    x, y = -0.342582746415, 1.649364834036
    h = 1 / 4000
    for k in range(6001):
        u = min(1, k / (duration * 4))
        v = min(1, (k + 0.5) / (duration * 4))
        w = min(1, (k + 1) / (duration * 4))
        a, b, q = rhs(x, y, u)
        if k % 24 == 0:
            yield k / 4, q
        c, d, _ = rhs(x + a * h / 2, y + b * h / 2, v)
        e, f, _ = rhs(x + c * h / 2, y + d * h / 2, v)
        g, j, _ = rhs(x + e * h, y + f * h, w)
        x += h * (a + 2 * c + 2 * e + g) / 6
        y += h * (b + 2 * d + 2 * f + j) / 6


def draw(base):
    levels = re.findall(r"time \[([^,]+),([^\]]+)\]", (base / "check.log").read_text())
    assert len(levels) == 11
    levels = [(float(a) * 1000, float(b) * 1000) for a, b in levels]
    lines = [
        r"""\begin{center}
\definecolor{rust}{RGB}{169,70,42}
\begin{tikzpicture}[x=1mm,y=1mm,font=\sffamily\scriptsize,navy]
\node[anchor=west] at (3,49){\bfseries Overturning (Sv)};
\node[anchor=west] at (87,49){\bfseries Return duration (model years)};"""
    ]

    def p(x, y):
        return f"({x:.4f},{y:.4f})"

    def line(x, y, u, v, options):
        lines.append(r"\draw[" + options + "] " + p(x, y) + " -- " + p(u, v) + ";")

    def label(x, y, text, options=""):
        lines.append(r"\node[" + options + "] at " + p(x, y) + "{" + text + "};")

    def rect(x, y, u, v, color):
        lines.append(
            r"\fill[" + color + "!11] " + p(x, y) + " rectangle " + p(u, v) + ";"
        )

    for i in range(10):
        X = 92 + i * 6.5
        # Outward reserve of 0.01 year also covers the plot rounding.
        rect(X, 0, X + 6.5, (levels[i][0] - 0.01 - 180) * 0.42, "rust")
        rect(X, (levels[i + 1][1] + 0.01 - 180) * 0.42, X + 6.5, 42, "sea")
    for j in range(6):
        y = j * 8.4
        for x, txt in [(8, 5 * j - 10), (92, 180 + 20 * j)]:
            line(
                x,
                y,
                x + 65,
                y,
                "navy!18,line width=.25pt" if txt else "navy!55,line width=.4pt",
            )
            label(x - 0.5, y, "$" + str(txt) + "$", "anchor=east")
        label(8 + 13 * j, -3, str(j * 300))
        label(92 + 13 * j, -3, "$" + str(j * 2 - 5) + "$")
    label(40.5, -8, "Model years since return begins")
    label(124.5, -8, r"Pulse amplitude $\xi$ ($10^{-3}$ Sv)")
    for d, col in [(200, "rust"), (250, "sea")]:
        points = " ".join(
            p(8 + t * 65 / 1500, (q + 10) * 1.68) for t, q in trajectory(d)
        )
        lines.append(
            r"\draw[line width=1.0pt," + col + r"] plot coordinates {" + points + "};"
        )
    label(54, 38, "250 yr, recovery", "sea")
    label(52, 10.7, "200 yr, reversal", "rust")
    for i, (a, b) in enumerate(levels):
        pt = p(92 + 6.5 * i, ((a + b) / 2 - 180) * 0.42)
        lines.append(r"\fill[navy] " + pt + " circle [radius=.68mm];")
    label(107, 30.5, "Recovery", "sea")
    label(140, 10.7, "Reversal", "rust")
    lines.extend([r"\end{tikzpicture}", r"\end{center}"])
    return "\n".join(lines)
