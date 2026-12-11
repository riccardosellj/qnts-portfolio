# L01 · Knot invariants as anyon amplitudes

![Knot invariants as anyon amplitudes](jones_curves.png)

Kauffman bracket, writhe, linking number and Jones polynomial of knots and links,
computed from their planar-diagram (PD) code, and read as quantum amplitudes of
anyons that are created, braided and annihilated. Abelian anyons (semions) cannot
tell the Whitehead link or the Borromean rings from unlinked rings; Fibonacci
anyons can.

**Full explanation (lesson, 8 pages):** [L01_knot_invariants.pdf](L01_knot_invariants.pdf)

## Files

| File | Content |
|---|---|
| `knot_invariants.py` | All invariants, anyon amplitudes, test diagrams (`EXAMPLES`) |
| `figure_jones_curves.py` | Produces `jones_curves.png` |
| `L01_knot_invariants.pdf` / `.tex` | The lesson and its LaTeX source |

## Run

Requirements: Python >= 3.8, `sympy`, `numpy`, `matplotlib`.

```bash
python knot_invariants.py        # invariants of the test diagrams + anyon table
python figure_jones_curves.py    # saves jones_curves.png
```

Project for Lecture 1 of *Topological Structures in Nonlinear Quantum Systems*
(University of Padova). Theory after S. H. Simon, *Topological Quantum*, ch. 2.
