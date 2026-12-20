"""
phase_explorer.py
=================
Interactive explorer of 2D phase portraits (Lecture 4).

Linear system  x' = A x  with trace T and determinant D, plus an optional
nonlinear term  mu * r**2 * x  that decides the fate of a linear center.

Run it as a script (not inside a notebook):
    python phase_explorer.py           -> opens the interactive window
    python phase_explorer.py --test    -> prints the classification tests

In the window:
    - move the sliders T, D, mu;
    - click on the phase portrait to launch a trajectory from that point;
    - press "clear" to remove the trajectories.
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------------------
# Step 1a: a matrix with given trace T and determinant D
# ---------------------------------------------------------------------------

def build_matrix(T, D):
    """2x2 matrix with trace T and determinant D.
    Diagonal entries T/2, so the trace is T; det = (T/2)**2 - c = D
    gives c = T**2/4 - D."""
    A = np.array([[T / 2, 1],
                  [T**2 / 4 - D, T / 2]])
    return A


# ---------------------------------------------------------------------------
# Step 1b: type of the equilibrium from (T, D)   (slides 22-24)
# ---------------------------------------------------------------------------

def classify(T, D, tol=1e-12):
    """Type of the fixed point x* = 0 of x' = A x, read from T and D.

    D < 0                      -> saddle (real eigenvalues of opposite sign)
    D > 0, T**2 - 4D >= 0      -> node   (real eigenvalues, same sign)
    D > 0, T**2 - 4D <  0      -> focus  (complex eigenvalues), center if T = 0
    D = 0                      -> degenerate (one eigenvalue is zero)
    The sign of T (sum of the eigenvalues) decides stable / unstable."""
    if abs(D) < tol:
        return "degenerate (non-hyperbolic)"
    if D < 0:
        return "saddle"
    stability = "stable" if T < 0 else "unstable"
    if T**2 - 4 * D >= 0:
        return f"{stability} node"
    if abs(T) < tol:
        return "center (non-hyperbolic)"
    return f"{stability} focus"


# ---------------------------------------------------------------------------
# Step 2: the vector field  x' = A x + mu * r**2 * x
# ---------------------------------------------------------------------------

def vector_field(x, y, A, mu):
    """Velocity (u, v) of  x' = A x + mu * r**2 * x  at the point (x, y).

    Works on single numbers and on NumPy arrays (a whole grid at once).
    u = dx/dt and v = dy/dt are the Cartesian components of the velocity.
    The term mu * r**2 * (x, y) is a radial push: outward for mu > 0,
    inward for mu < 0, of size mu * r**3. It is cubic, so it does not change
    the Jacobian at the origin (it is a higher-order term f_2 of slide 10)."""
    r2 = x**2 + y**2                       # squared distance from the origin
    u = A[0, 0] * x + A[0, 1] * y + mu * r2 * x
    v = A[1, 0] * x + A[1, 1] * y + mu * r2 * y
    return u, v


# ---------------------------------------------------------------------------
# Step 3: drawing
# ---------------------------------------------------------------------------

L = 2.0                                   # half-width of the phase portrait
GRID = np.linspace(-L, L, 41)
X, Y = np.meshgrid(GRID, GRID)            # the grid of points

BLUE, ORANGE, GREY, INK = "#257de0", "#f47230", "#9a9a9a", "#191919"


def draw_td_plane(ax, T, D):
    """The (T, D) plane of slide 24, with the current point."""
    ax.clear()
    Ts = np.linspace(-4, 4, 400)
    ax.plot(Ts, Ts**2 / 4, color=GREY, lw=1.5)          # D = T^2/4: nodes | foci
    ax.axhline(0, color=GREY, lw=1)                     # D = 0: saddles below
    ax.axvline(0, color=GREY, lw=1)                     # T = 0: stable | unstable
    labels = [(-2.6, 4.2, "stable\nfocus"), (2.6, 4.2, "unstable\nfocus"),
              (-3.4, 1.0, "stable\nnode"), (3.4, 1.0, "unstable\nnode"),
              (0, -2.2, "saddle"), (0.15, 4.6, "center")]
    for tx, dy, text in labels:
        ax.text(tx, dy, text, ha="center", va="center", fontsize=8, color=GREY)
    ax.plot(T, D, "o", color=ORANGE, ms=9, zorder=3)
    ax.set_xlim(-4, 4)
    ax.set_ylim(-3, 5)
    ax.set_xlabel("T = trace A")
    ax.set_ylabel("D = det A")
    ax.set_title("Plane of invariants (slide 24)", fontsize=10)


def draw_portrait(ax, T, D, mu):
    """Phase portrait of x' = A x + mu r^2 x, with the normal modes."""
    ax.clear()
    A = build_matrix(T, D)
    U, V = vector_field(X, Y, A, mu)
    ax.streamplot(X, Y, U, V, color=BLUE, density=1.3,
                  linewidth=0.9, arrowsize=1)

    # normal modes: real eigenvectors are straight-line trajectories
    p, vecs = np.linalg.eig(A)
    if np.all(np.isreal(p)) and abs(D) > 1e-12:
        for k in range(2):
            vx, vy = np.real(vecs[:, k])
            ax.plot([-L * vx * 3, L * vx * 3], [-L * vy * 3, L * vy * 3],
                    color=ORANGE, lw=1.5, ls="--",
                    label=f"mode p = {np.real(p[k]):.2f}")
        ax.legend(loc="upper right", fontsize=8, framealpha=0.9)

    ax.plot(0, 0, "o", color=INK, ms=6, zorder=3)
    if abs(p[0].imag) < 1e-9:
        eig_text = f"{p[0].real:.2f}, {p[1].real:.2f}"
    else:
        eig_text = f"{p[0].real:.2f} ± {abs(p[0].imag):.2f}i"
    title = f"linearization: {classify(T, D)}   (p = {eig_text})"
    if classify(T, D).startswith("center") and abs(mu) > 1e-9:
        verdict = "spirals in (stable)" if mu < 0 else "spirals out (unstable)"
        title += f"\nmu = {mu:.2f}: the nonlinear term decides -> {verdict}"
    ax.set_title(title, fontsize=10)
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")


# ---------------------------------------------------------------------------
# Step 4: interactive window
# ---------------------------------------------------------------------------

def explorer(T0=0.0, D0=1.0, mu0=0.0):
    fig = plt.figure(figsize=(12, 6.5))
    ax_td = fig.add_axes([0.06, 0.30, 0.30, 0.62])
    ax_ph = fig.add_axes([0.44, 0.30, 0.52, 0.62])

    s_T = Slider(fig.add_axes([0.12, 0.16, 0.70, 0.03]), "T", -4, 4, valinit=T0, valstep=0.1)
    s_D = Slider(fig.add_axes([0.12, 0.11, 0.70, 0.03]), "D", -3, 5, valinit=D0, valstep=0.1)
    s_mu = Slider(fig.add_axes([0.12, 0.06, 0.70, 0.03]), "mu", -1, 1, valinit=mu0, valstep=0.05)
    b_clear = Button(fig.add_axes([0.86, 0.06, 0.08, 0.04]), "clear")

    def redraw(_=None):
        draw_td_plane(ax_td, s_T.val, s_D.val)
        draw_portrait(ax_ph, s_T.val, s_D.val, s_mu.val)
        fig.canvas.draw_idle()

    def on_click(event):
        """Launch a trajectory from the clicked point."""
        if event.inaxes is not ax_ph:
            return
        A = build_matrix(s_T.val, s_D.val)
        mu = s_mu.val

        def rhs(t, z):
            return vector_field(z[0], z[1], A, mu)

        def escape(t, z):                 # stop if the trajectory runs away
            return np.hypot(z[0], z[1]) - 5 * L
        escape.terminal = True

        sol = solve_ivp(rhs, (0, 40), [event.xdata, event.ydata],
                        events=escape, max_step=0.05)
        ax_ph.plot(sol.y[0], sol.y[1], color=ORANGE, lw=2)
        ax_ph.plot(event.xdata, event.ydata, "o", color=ORANGE, ms=5)
        ax_ph.set_xlim(-L, L)
        ax_ph.set_ylim(-L, L)
        fig.canvas.draw_idle()

    for s in (s_T, s_D, s_mu):
        s.on_changed(redraw)
    b_clear.on_clicked(redraw)
    fig.canvas.mpl_connect("button_press_event", on_click)

    redraw()
    plt.show()


if __name__ == "__main__":
    if "--test" in sys.argv:
        for T, D in [(-4, 3), (-2, 2), (1, -1), (0, 1), (3, 2), (2, 2)]:
            A = build_matrix(T, D)
            eig = np.linalg.eigvals(A)
            print(f"T={T:3}, D={D:3}  ->  {classify(T, D):28s} "
                  f"eigenvalues {np.round(eig, 3)}")
    else:
        explorer()
