"""
figure_jones_curves.py
======================
Figure for the L01 project: knot invariants read as anyon amplitudes.

(a) Annihilation probability P = |<L> / d**n|**2 for four links and three
    anyon types. Physical process: n particle-antiparticle pairs are created
    from the vacuum, braided so that their worldlines form the link L, and
    brought back together. P is the probability that all pairs disappear.
    P = 1 means: this anyon type cannot tell L from n separate rings.

(b) Chirality. The Jones polynomial of the trefoil and of its mirror image,
    evaluated on the unit circle A = exp(i*phi): the real parts coincide,
    the imaginary parts are opposite. Mirror image = braiding in the
    opposite direction = complex-conjugate amplitude. At the semion and
    Ising values V is real, so these anyons cannot tell left from right;
    at the Fibonacci value the two amplitudes differ.

Run:  python figure_jones_curves.py   ->  saves jones_curves.png
"""

import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

from knot_invariants import (A, d, EXAMPLES, kauffman_bracket, writhe,
                             default_components, annihilation_probability,
                             A_SEMION, A_ISING, A_FIBONACCI)

# ---------------------------------------------------------------------------
# Style: reference palette (categorical slots 1-3), quiet axes
# ---------------------------------------------------------------------------
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
VIOLET, DARK = "#6a4ce2", "#3d3d3d"   # panel (b): not anyon colours
INK, INK_2, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK_2, "axes.labelcolor": INK_2,
    "xtick.color": INK_2, "ytick.color": INK_2, "axes.titlecolor": INK,
    "axes.titlesize": 11.5, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
})


def jones_in_A(pd, components=None):
    """V as a Laurent polynomial in A: (-A**-3)**w * <D> / d (t = A**-4)."""
    if components is None:
        components = default_components(pd)
    w = writhe(pd, components)
    return sp.expand(sp.cancel((-A**-3)**w * kauffman_bracket(pd) / d))


fig, (ax_a, ax_b) = plt.subplots(
    1, 2, figsize=(12, 5.2), gridspec_kw={"width_ratios": [1.25, 1]})

# ---------------------------------------------------------------------------
# (a) Annihilation probabilities
# ---------------------------------------------------------------------------
links = [("unlink2", "2 separate\nrings"), ("hopf", "Hopf\n(lk = 1)"),
         ("whitehead", "Whitehead\n(lk = 0)"), ("borromean", "Borromean\n(lk = 0)")]
anyons = [("semion (abelian)", A_SEMION, BLUE),
          ("Ising", A_ISING, ORANGE),
          ("Fibonacci", A_FIBONACCI, AQUA)]

x = np.arange(len(links))
width = 0.26
for k, (aname, a_value, color) in enumerate(anyons):
    probs = [annihilation_probability(*EXAMPLES[key], a_value) for key, _ in links]
    xs = x + (k - 1) * width
    ax_a.bar(xs, probs, width=width - 0.02, color=color, label=aname, zorder=2)
    for xi, p in zip(xs, probs):
        ax_a.text(xi, p + 0.02, f"{p:.2f}", ha="center", va="bottom",
                  fontsize=8.5, color=INK)

ax_a.set_xticks(x, [lab for _, lab in links], color=INK)
ax_a.set_ylim(0, 1.15)
ax_a.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax_a.set_ylabel("probability that all pairs annihilate")
ax_a.grid(axis="y", color=GRID, zorder=0)
ax_a.tick_params(axis="x", length=0)
ax_a.legend(frameon=False, ncol=3, loc="upper center",
            bbox_to_anchor=(0.5, -0.17), fontsize=9.5)
ax_a.set_title("(a) Only Fibonacci anyons see the Whitehead and Borromean links",
               loc="left", pad=22)

# ---------------------------------------------------------------------------
# (b) Chirality: Im V for trefoil and mirror on A = exp(i*phi)
# ---------------------------------------------------------------------------
# For a knot V depends only on A**4, so phi in [0, pi/2) covers everything.
phi = np.linspace(0, np.pi / 2, 2000)
for key, name, color in [("trefoil", "trefoil", DARK),
                         ("mirror_trefoil", "mirror trefoil", VIOLET)]:
    f = sp.lambdify(A, jones_in_A(*EXAMPLES[key]), "numpy")
    ax_b.plot(phi, f(np.exp(1j * phi)).imag, color=color, lw=2, label=name)

# anyon values of A, reduced to [0, pi/2)
marks = [("semion", np.pi / 6), ("Ising", 3 * np.pi / 8),
         ("Fibonacci", 3 * np.pi / 5 - np.pi / 2)]
for name, ph in marks:
    ax_b.axvline(ph, color=GRID, lw=1.2, zorder=0)
    ax_b.text(ph, 2.75, name, ha="center", va="bottom", fontsize=9, color=INK_2)

ax_b.axhline(0, color=INK_2, lw=0.8, zorder=0)
ax_b.set_xlim(0, np.pi / 2)
ax_b.set_ylim(-2.7, 2.7)
ax_b.set_xticks([0, np.pi / 8, np.pi / 4, 3 * np.pi / 8, np.pi / 2],
                ["0", "π/8", "π/4", "3π/8", "π/2"])
ax_b.set_xlabel("φ   (A = e^{iφ})".replace("e^{iφ}", r"$e^{i\varphi}$"))
ax_b.set_ylabel("Im V")
ax_b.legend(frameon=False, loc="lower left", fontsize=9.5)
ax_b.set_title("(b) Trefoil vs mirror: only Fibonacci sees the handedness",
               loc="left", pad=22)

fig.suptitle("Knot invariants as anyon amplitudes", x=0.01, y=0.985, ha="left",
             fontsize=14, fontweight="bold", color=INK)
fig.text(0.01, 0.915,
         r"Pairs of anyons are created, braided along a link and brought back: "
         r"$P = |\langle L\rangle / d^{\,n}|^2$.  "
         "P = 1 means the anyons cannot tell the link from separate rings.",
         fontsize=10, color=INK_2)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig("jones_curves.png", dpi=200)
print("saved jones_curves.png")
