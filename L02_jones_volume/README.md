# L02 - Jones polynomial and hyperbolic volume: data analysis on 12 955 knots

Reproduction and critical test of the deep-learned volume formula of
J. Craven, V. Jejjala, A. Kar, *Disentangling a deep learned volume formula*,
JHEP 06 (2021) 040, [arXiv:2012.03955](https://arxiv.org/abs/2012.03955).

## At a glance

- **Data:** 12 955 hyperbolic knots from the KnotInfo database, loaded and cleaned into a pandas table.
- **Validation:** the Jones polynomial computed by my own code (Lecture 1) matches the database for all 243 hyperbolic knots up to 10 crossings.
- **Test of the published formula:** on this dataset its mean relative error is 14.3%, not the 2.86% reported in the paper; the analysis by crossing number shows why.
- **Refit:** a least-squares fit with uncertainties lowers the error to 5.0%.
- **Parameter scan:** 200 refits over the evaluation point locate where the Jones polynomial carries information on the volume.
- **Tools:** Python, pandas, NumPy, SciPy, Matplotlib.

![Volume vs Jones polynomial](fig1_volume_vs_jones.png)

## The formula

$$\mathrm{Vol}(K) \approx a \log\big(|J(K; e^{3\pi i/4})| + b\big) + c, \qquad a = 6.20,\; b = 6.77,\; c = -0.94,$$

where $J$ is the Jones polynomial normalized to $J(\text{unknot}) = 1$.
The paper reports a mean relative error of 2.86% on all 1.7 million hyperbolic knots up to 16 crossings.

## Data and cleaning

All hyperbolic prime knots up to 13 crossings from [KnotInfo](https://knotinfo.math.indiana.edu/),
loaded with the [`database_knotinfo`](https://pypi.org/project/database-knotinfo/) package
into a pandas table (name, crossing number, hyperbolic volume, Jones polynomial, PD code).
The 10 non-hyperbolic knots (8 torus knots and 2 satellites, volume 0) are discarded, leaving 12 955 knots.
The Jones polynomial, stored as a string, is parsed into powers and coefficients and evaluated at complex $q$ (`jones_eval.py`).

## Results

**1. Validation of the Lecture 1 code.** The Jones polynomial computed from the PD code with
`../L01_knots/knot_invariants.py` (Kauffman bracket state sum) coincides with the KnotInfo
table for all 243 hyperbolic knots up to 10 crossings. The PD conventions of KnotInfo and L01 agree.

**2. Paper coefficients.** With $a, b, c$ from the paper the mean relative error on our knots is
**14.3%**, not 2.86%. The error drops from 531% at 4 crossings to 11% at 13 crossings:
the formula never predicts a volume below $6.20 \log 6.77 - 0.94 \approx 10.9$, while small knots
have much smaller volumes (figure-eight: 2.03). The paper's 2.86% is dominated by knots with 15–16 crossings.

**3. Refit on our knots.** A least-squares fit gives

| | $a$ | $b$ | $c$ | mean error |
|---|---|---|---|---|
| paper | 6.20 | 6.77 | −0.94 | 14.3% |
| refit | 6.66 ± 0.05 | 4.67 ± 0.16 | −3.96 ± 0.22 | **5.0%** |

The error is below 5% for 12–13 crossings but stays large for small knots with both sets of
coefficients: at fixed $|J|$ the volume grows with the crossing number.

![Error by crossing number](fig3_error_by_crossings.png)

**4. Phase scan.** Repeating the refit for $q = e^{ix}$ at 200 phases $0 < x \le \pi$:

- the error is minimal, **4.75% at x = 2.42**, close to $3\pi/4 \approx 2.36$ (paper: 2.83% at x ≈ 2.3);
- the correlation between $\log|J|$ and the volume peaks at **0.96** in the same region;
- for $x < \pi/2$ the Jones value carries no information on the volume (error ≈ 18.7%, correlation ≈ 0);
- at $x = \pi/2$ and $x = 2\pi/3$ every knot has the same $|J|$ ($|J(i)| = 1$, $J(e^{2\pi i/3}) = 1$), and the fit fails near $2\pi/3$.

![Phase scan](fig2_phase_scan.png)

## Files

| File | Content |
|---|---|
| `data_loading.py` | `load_knots()`: KnotInfo → pandas table of the hyperbolic knots |
| `jones_eval.py` | `parse_jones()`: Jones string → powers and coefficients; `jones_value()`: $J(q)$ for complex $q$ or arrays of $q$ |
| `L02_jones_volume.ipynb` | all steps: loading, validation with L01, paper formula, refit, phase scan, figures |
| `fig*.png` | the three figures |

## How to run

Python 3.8 or later with `numpy`, `pandas`, `scipy`, `matplotlib`, `sympy` (for the L01 code) and `database_knotinfo`:

```
pip install numpy pandas scipy matplotlib sympy database_knotinfo
```

Run the notebook top to bottom (Restart → Run All). The validation with the L01 code takes a few minutes.

## References

- J. Craven, V. Jejjala, A. Kar, *Disentangling a deep learned volume formula*, JHEP 06 (2021) 040, arXiv:2012.03955.
- V. Jejjala, A. Kar, O. Parrikar, *Deep learning the hyperbolic volume of a knot*, Phys. Lett. B 799 (2019) 135033, arXiv:1902.05547.
- C. Livingston, A. H. Moore, *KnotInfo: Table of Knot Invariants*, knotinfo.math.indiana.edu.