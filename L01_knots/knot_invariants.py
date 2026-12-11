"""
knot_invariants.py
==================
Knot and link invariants from planar-diagram (PD) codes:
Kauffman bracket, writhe, linking number and Jones polynomial.

Course: Topological Structures in Nonlinear Quantum Systems, Lecture 1.

PD convention used throughout
-----------------------------
* Every arc of the diagram (a piece of rope between two under-passes) gets an
  integer label. Labels are consecutive along the orientation INSIDE each
  component: component 1 uses 1, 2, ..., n1, component 2 uses n1+1, ..., etc.
* A crossing is a tuple (a, b, c, d): the four arcs meeting there, listed
  counterclockwise, starting from the INCOMING UNDER-strand.
  So a -> c is the under-strand, while b and d belong to the over-strand.
* A link with several components is described by the PD code together with
  `components`: a list of (first_label, last_label) pairs, one per component.
  For a knot (one component) `components` can be omitted.
"""

import itertools
import sympy as sp

A = sp.symbols('A')                   # Kauffman variable
t = sp.symbols('t', positive=True)    # Jones variable, t = A**(-4)
d = -A**2 - A**-2                     # value of one closed loop, <O> = d


# ---------------------------------------------------------------------------
# 1. Counting loops (union-find)
# ---------------------------------------------------------------------------

def count_loops(pairs):
    """Number of closed loops formed by joining arcs.

    pairs : list of tuples (i, j), meaning 'arc i is joined to arc j'.
    Each arc points to a 'parent'; the root of the chain names the loop.
    Joining two arcs = attaching the root of one loop to the root of the other.
    At the end, the number of distinct roots is the number of loops."""
    parent = {}

    def find(x):
        # follow parents up to the root (the arc that is its own parent)
        parent.setdefault(x, x)
        while parent[x] != x:
            x = parent[x]
        return x

    for i, j in pairs:
        ri, rj = find(i), find(j)
        if ri != rj:              # different loops: merge them
            parent[ri] = rj
    return len({find(x) for x in parent})


# ---------------------------------------------------------------------------
# 2. Kauffman bracket (state sum)
# ---------------------------------------------------------------------------

def kauffman_bracket(pd):
    """Kauffman bracket <D> of a knot or link diagram, via the state sum.

    pd : list of tuples (a, b, c, d), one per crossing (PD code, see top).
    Each crossing is smoothed in two ways:
        smoothing A joins (a, b) and (c, d)  -> weight A
        smoothing B joins (a, d) and (b, c)  -> weight A**-1
    <D> = sum over all 2**n states of A**(nA - nB) * d**(number of loops).
    The bracket does not need the orientation, so it works for links unchanged.
    Returns <D> as a SymPy expression in A, normalized so that <O> = d."""
    total = 0
    for state in itertools.product([0, 1], repeat=len(pd)):   # 0 = A, 1 = B
        pairs = []
        nA, nB = 0, 0
        for (a, b, c, dd), s in zip(pd, state):   # dd: 'd' is the loop value
            if s == 0:
                pairs.append((a, b)); pairs.append((c, dd)); nA += 1
            else:
                pairs.append((a, dd)); pairs.append((b, c)); nB += 1
        total += A**(nA - nB) * d**count_loops(pairs)
    return sp.factor(sp.expand(total))


# ---------------------------------------------------------------------------
# 3. Moving along the components
# ---------------------------------------------------------------------------

def default_components(pd):
    """A knot: a single component using all labels 1, ..., 2n."""
    return [(1, 2 * len(pd))]


def successor(x, components):
    """Label of the arc that follows arc x along the orientation.

    Inside a component (lo, hi) the labels increase by one, and after the
    last arc hi we go back to the first arc lo of the SAME component
    (not to the next component)."""
    for lo, hi in components:
        if lo <= x <= hi:
            return lo if x == hi else x + 1
    raise ValueError(f"label {x} does not belong to any component")


def component_of(x, components):
    """Index (0, 1, 2, ...) of the component that contains arc x."""
    for k, (lo, hi) in enumerate(components):
        if lo <= x <= hi:
            return k
    raise ValueError(f"label {x} does not belong to any component")


def crossing_sign(crossing, components, pd=None):
    """Sign of one crossing (slide 17 convention), +1 or -1.

    The over-strand passes through b and d. If it travels d -> b, the
    under-strand goes from right to left as seen walking on the over-strand:
    sign +1. If it travels b -> d: sign -1.

    Special case: a component made of only 2 arcs (e.g. each ring of the
    Hopf link). Then successor(b) == d AND successor(d) == b, so the labels
    alone do not tell the direction of the over-strand. We read it from a
    crossing where that component passes UNDER (needs the full `pd`):
    there the under-strand goes a -> c, so arc c is the one that later
    ENTERS the over-crossing. Hence: sign +1 if d == c, else -1."""
    a, b, c, dd = crossing
    forward = successor(dd, components) == b      # over-strand d -> b
    backward = successor(b, components) == dd     # over-strand b -> d
    if forward and not backward:
        return +1
    if backward and not forward:
        return -1
    if not (forward or backward):
        raise ValueError(f"crossing {crossing} is not a valid PD entry")
    # ambiguous: 2-arc component; look for a crossing where it passes under
    for (a2, b2, c2, d2) in (pd or []):
        if {a2, c2} == {b, dd}:
            return +1 if dd == c2 else -1
    raise ValueError(f"crossing {crossing}: direction of a 2-arc component "
                     "is ambiguous (it never passes under); redraw the "
                     "diagram with at least 3 arcs per component")


# ---------------------------------------------------------------------------
# 4. Writhe and linking number
# ---------------------------------------------------------------------------

def writhe(pd, components=None):
    """Writhe w(D): sum of the signs of ALL crossings (self and mixed).

    It depends on the diagram (a curl changes it by +-1), so it is not an
    invariant by itself; it is used to correct the bracket in jones()."""
    if components is None:
        components = default_components(pd)
    return sum(crossing_sign(X, components, pd) for X in pd)


def linking_number(pd, components):
    """Linking number of a two-component link (or total, for more components).

    Only MIXED crossings count, i.e. those where the under-strand (arc a) and
    the over-strand (arc b) belong to different components. Each pair of
    rings crosses an even number of times, so the result is an integer:
        lk = (1/2) * sum of the signs of the mixed crossings.
    Physically: how many times one ring winds around the other (abelian
    braiding of the corresponding anyon worldlines)."""
    total = 0
    for X in pd:
        a, b, c, dd = X
        if component_of(a, components) != component_of(b, components):
            total += crossing_sign(X, components, pd)
    return sp.Rational(total, 2)


# ---------------------------------------------------------------------------
# 5. Jones polynomial
# ---------------------------------------------------------------------------

def jones(pd, components=None):
    """Jones polynomial V(t) of a knot or link.

    Step 1: f(A) = (-A**-3)**w * <D>   (removes the curl factor -A**-3,
            so the result is invariant also under Reidemeister I)
    Step 2: divide by d, so that the unknot gives V = 1
    Step 3: substitute A = t**(-1/4)
    For links with an even number of components half-integer powers of t
    appear: this is normal."""
    if components is None:
        components = default_components(pd)
    w = writhe(pd, components)
    V_A = (-A**-3)**w * kauffman_bracket(pd) / d
    V_t = V_A.subs(A, t**sp.Rational(-1, 4))
    return sp.expand(sp.simplify(V_t))


# ---------------------------------------------------------------------------
# 6. Anyons: annihilation probability after a braiding process
# ---------------------------------------------------------------------------

# Values of A for three kinds of anyons (Lecture 1-2)
A_SEMION = sp.exp(sp.I * sp.pi / 6)          # abelian, d = -1
A_ISING = sp.exp(3 * sp.pi * sp.I / 8)       # non-abelian, d = sqrt(2)
A_FIBONACCI = sp.exp(3 * sp.pi * sp.I / 5)   # non-abelian, d = golden ratio


def annihilation_amplitude(pd, components, A_value):
    """Amplitude r = <L> / d**n, evaluated at a numerical value of A.

    Physical process: n particle-antiparticle pairs are created from the
    vacuum, moved so that their worldlines form the link L, and finally
    brought back together. Each pair is one ring of the link.
    d**n is the value of n separate rings (no braiding at all), so r = 1
    means 'the braiding had no effect'.
    The bracket is used without the writhe correction: the writhe only
    changes the phase of r (twists of single particles), not |r|."""
    if components is None:
        components = default_components(pd)
    n = len(components)
    r = (kauffman_bracket(pd) / d**n).subs(A, A_value)
    return complex(sp.N(r))


def annihilation_probability(pd, components, A_value):
    """Probability |r|**2 that all pairs annihilate back to the vacuum."""
    return abs(annihilation_amplitude(pd, components, A_value))**2


# ---------------------------------------------------------------------------
# 7. Example diagrams (PD code, components)
# ---------------------------------------------------------------------------

EXAMPLES = {
    # knots
    "curl":      ([(1, 1, 2, 2)], None),
    "slide14":   ([(3, 4, 4, 1), (2, 2, 3, 1)], None),
    "trefoil":   ([(1, 5, 2, 4), (3, 1, 4, 6), (5, 3, 6, 2)], None),
    "mirror_trefoil": ([(4, 1, 5, 2), (6, 3, 1, 4), (2, 5, 3, 6)], None),
    # links
    "unlink2":   ([(5, 2, 6, 1), (2, 7, 3, 6), (3, 7, 4, 8), (8, 4, 5, 1)],
                  [(1, 4), (5, 8)]),          # two separate rings, drawn overlapping
    "hopf":      ([(3, 2, 4, 1), (2, 3, 1, 4)], [(1, 2), (3, 4)]),
    "hopf_negative": ([(1, 3, 2, 4), (4, 2, 3, 1)], [(1, 2), (3, 4)]),
    "whitehead": ([(7, 2, 8, 1), (2, 9, 3, 8), (9, 5, 10, 6),
                   (6, 4, 1, 3), (4, 10, 5, 7)], [(1, 6), (7, 10)]),
    "borromean": ([(5, 2, 6, 1), (2, 9, 3, 10), (10, 7, 11, 6),
                   (7, 3, 8, 4), (4, 12, 1, 11), (12, 8, 9, 5)],
                  [(1, 4), (5, 8), (9, 12)]),
}


if __name__ == "__main__":
    for name, (pd, comps) in EXAMPLES.items():
        line = f"{name:15s} w = {writhe(pd, comps):3d}"
        if comps is not None and len(comps) > 1:
            line += f"   lk = {linking_number(pd, comps)}"
        print(line)
        print(f"{'':15s} V = {jones(pd, comps)}")

    # Table of annihilation probabilities (points 7-8)
    anyons = {"semion": A_SEMION, "Ising": A_ISING, "Fibonacci": A_FIBONACCI}
    print(f"\n{'link':12s}" + "".join(f"{name:>12s}" for name in anyons))
    for name in ["unlink2", "hopf", "whitehead", "borromean"]:
        pd, comps = EXAMPLES[name]
        probs = [annihilation_probability(pd, comps, a) for a in anyons.values()]
        print(f"{name:12s}" + "".join(f"{p:12.3f}" for p in probs))
