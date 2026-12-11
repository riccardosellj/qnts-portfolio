import re
import numpy as np


def parse_jones(jones_string):
    """Convert a KnotInfo Jones string into two arrays: powers of t and their coefficients.

    Example: 't^(-2) - t^(-1) + 1 - t + t^2'  ->  powers [-2, -1, 0, 1, 2], coeffs [1, -1, 1, -1, 1]
    """
    s = jones_string.replace(" ", "")
    s = s.replace("^(-", "^(m")              # protect minus signs inside exponents
    terms = re.findall(r"[+-]?[^+-]+", s)    # split into terms, each with its own sign

    powers, coeffs = [], []
    for term in terms:
        term = term.replace("m", "-")
        if "t" not in term:                  # constant term, e.g. '+1' or '-3'
            coeff, power = term, "0"
        else:                                # e.g. '-2*t^(-3)', '+t^5', '-t'
            coeff, power = term.split("t")
            coeff = coeff.rstrip("*")
            power = power.replace("^", "").strip("()")
            if coeff in ("", "+", "-"):
                coeff = coeff + "1"
            if power == "":
                power = "1"
        coeffs.append(int(coeff))
        powers.append(int(power))
    return np.array(powers), np.array(coeffs)


def jones_value(powers, coeffs, q):
    """Evaluate J(q) = sum_k coeffs[k] * q**powers[k].

    q can be a single number (also complex) or a NumPy array of values.
    """
    q = np.asarray(q, dtype=complex)
    return np.sum(coeffs * q[..., None] ** powers, axis=-1)
