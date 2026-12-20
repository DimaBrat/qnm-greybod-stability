# Greybody factors vs quasinormal modes under a bump in the Schwarzschild potential

Numerical code accompanying the article

> **Stability of greybody factors versus quasinormal modes under environmental perturbations of the Schwarzschild potential**

The code computes how a small Gaussian "environmental" bump in the Schwarzschild
potential shifts the fundamental quasinormal mode (QNM) and the greybody factor,
for scalar (s = 0, l = 1, 2, 3) and axial gravitational (s = 2, l = 2, 3) perturbations.

Units M = 1, tortoise coordinate x = r + 2 ln(r/2 − 1),

    V(x) = f [ l(l+1)/r² + (1 − s²) 2/r³ ] + ε exp(−(x − x0)² / 2σ²),   f = 1 − 2/r.

Methods:

* **QNMs** by shooting on a complex-scaled contour (secant method on the Wronskian),
  checked against Leaver's continued fraction (30 digits, `mpmath`);
* **first-order sensitivity kernels** K_ω(x) for the QNM frequency and for the greybody factor,
  δω = ε ∫ K e^{−(x−x0)²/2σ²} dx;
* **homotopy perturbation (Volterra) series** for the greybody factor about the
  Pöschl–Teller barrier, compared with the free-wave (Born) series;
* **adaptive continuation** of the fundamental mode as ε grows, and a multi-start search of all
  zeros of A_in in a window of the complex plane.

## Quick start

```bash
git clone https://github.com/<user>/qnm-greybody-stability.git
cd qnm-greybody-stability
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter notebook qnm_greybody.ipynb                     # then "Run All"
```

The notebook runs in about 30 minutes on a laptop (progress bars show each stage) and
writes `figs/*.pdf`, `figs/*.png` and `results_qnm_greybody.npz`.
It can also be opened in Google Colab (File → Upload notebook); all dependencies are preinstalled there.

## Which file gives which figure

All four figures of the article are produced by **`qnm_greybody.ipynb`**:

| Article figure | LaTeX label | Notebook section | Output file |
|---|---|---|---|
| Fig. 1 — first-order sensitivity kernels (QNM and greybody) | `fig:kernels` | §4–5, "Figure 1" | `figs/fig1_kernels.pdf` |
| Fig. 2 — linear sensitivity vs bump position x0, σ = 2, all five (l, s) | `fig:sensall` | §4–5, "Figure 2" | `figs/fig2_sensall.pdf` |
| Fig. 3 — trajectories of the fundamental scalar l = 2 mode as ε grows | `fig:traj` | §7, "Figure 3" | `figs/fig3_traj.pdf` |
| Fig. 4 — convergence of the homotopy series, scalar l = 2 | `fig:hpm` | §6, "Figure 4" | `figs/fig4_hpm.pdf` |

The numbers in the article's tables (Leaver vs shooting, σ- and l-scans, HPM errors) are printed
by the same notebook and are also stored in `scripts/*.json`.

## Repository layout

```
qnm_greybody.ipynb         main notebook: reproduces all figures (start here)
results_qnm_greybody.npz   all numerical results saved by the notebook
figs/                      the four figures (PDF + PNG)
scripts/                   the original stand-alone scripts used for the article
wolfram/                   Wolfram Language port (qnm_greybody.wl / .nb)
requirements.txt, LICENSE
```

### `scripts/` (stand-alone version, run from inside `scripts/`)

| Script | What it does | Output |
|---|---|---|
| `core.py` | potential, complex-scaled QNM shooter (`Shooter`), mode function and bilinear norm (`eigfun`), greybody factor and kernel | library |
| `leaver.py` | Leaver continued fraction for the unperturbed modes | — |
| `kern.py` | first-order QNM coefficients vs x0, σ for every (l, s) | `kern.json` |
| `gbk.py` | greybody kernels on an ω grid (slow, ~100 MB) | `gbk_*.npz` (not in repo) |
| `gban.py` | sup_ω \|δΓ\|/ε vs x0, σ (needs `gbk_*.npz`) | `gban.json` |
| `hpm.py` | homotopy/Volterra series about Pöschl–Teller, order by order, Padé | `hpm.json` |
| `track.py` | adaptive continuation of the fundamental mode in ε | `track.json` |
| `spec.py` | multi-start search of all zeros in a window | printed |
| `asym.py` | checks of the closed-form asymptotic formulas (needs `gbk_*.npz`) | printed |
| `figdata.py`, `mkfig.py` | pgfplots coordinates for the LaTeX version of the figures | `figdata.json`, `fig_*.tex` |

Order to regenerate everything: `kern.py`, `gbk.py`, `gban.py`, `hpm.py`, `track.py`, then `figdata.py`, `mkfig.py`.

### `wolfram/`

`qnm_greybody.wl` is a Wolfram Language port of `core.py`, `leaver.py` and `hpm.py`
(NDSolve with an 8th-order explicit Runge–Kutta pair). Run with `Get["qnm_greybody.wl"]` or open `qnm_greybody.nb` in Mathematica.

## Citation

If you use this code, please cite the article (reference will be added after publication).

## License

MIT, see [LICENSE](LICENSE).
