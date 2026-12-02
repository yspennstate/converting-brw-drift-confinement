# Common-support drift confinement in converting branching random walks

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Overview

We construct an explicit two-dimensional converting competing branching random walk (in the model of Deijfen and Vilkas, 2023) where both types share the identical nearest-neighbor displacement law $\nu(-e_1) = 4/5$, $\nu(e_1) = 1/10$, $\nu(\pm e_2) = 1/20$, with bounded positive offspring means $m_b = 7/5 > 101/100 = m_r$. Although the free exact left-ray speeds satisfy $v_b(-e_1) = 1 > 19/20 > v_r(-e_1) > 7/10$ (so blue colors infinitely many sites a.s. at $p = 0$), for every conversion probability $p \in (0, 1]$ blue colors only its initial site $\{e_1\}$ with probability at least $(48708/153125) p$, via a base-$7$ exponential supermartingale half-space barrier.

## Contents

- `main.tex` / `main.pdf`: Full paper in `amsart` format.
- `figures/`: Vector PDF figures (`fig1_ray_speed_and_rate_function.pdf`, `fig2_supermartingale_halfspace_avoidance.pdf`, `fig3_confinement_probability_vs_p.pdf`).
- `verify_exact.py` and `verify_independent.py`: Independent exact-rational, integer-certificate, 90-digit decimal, and branching-recursion verification scripts.

## Reproducing checks

```bash
python verify_exact.py
python verify_independent.py
pdflatex main.tex && pdflatex main.tex
```
