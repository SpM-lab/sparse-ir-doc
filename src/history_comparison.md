---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# IR, DLR and MiniPole: history and comparison

This page explains how the intermediate representation (IR), the discrete Lehmann representation (DLR) and the minimal pole representation (MiniPole) are related, where each came from, and what each is convenient for.
The singular-value figure and the IR size table are computed when this page is built using the released `sparse-ir` Python package; the error-versus-size comparison figure and achieved-error tables in the Sizes section are produced by the reproducible driver `scripts/compare_sizes.py` (with its full numerical output recorded in `scripts/compare_sizes.json`) using the packages pinned in `uv.lock`.

## The common idea

For fermions, the imaginary-time Green's function is related to the spectral function by

$$
G(\tau) = -\int_{-\omega_\mathrm{max}}^{\omega_\mathrm{max}} d\omega\, K(\tau, \omega)\, \rho(\omega),
\qquad
K(\tau, \omega) = \frac{e^{-\tau\omega}}{1 + e^{-\beta\omega}},
$$

and there is a similar relation for bosons (see [Green's functions](greens_function.md)).
The singular values of $K$ decay at least exponentially, so $K$ is numerically low rank.
Consequently $G(\tau)$ holds far fewer independent degrees of freedom than $\rho(\omega)$: most components of $\rho$ barely affect $G$.

IR and DLR build data-independent spaces directly from the kernel.
MiniPole is different: it fits one particular Matsubara function and does not factorize $K$.
For MiniPole the low rank of the kernel is motivation (few poles suffice), not the construction itself.

| | how it is obtained | depends on the data? | output |
|---|---|---|---|
| IR (2017) | singular value expansion of $K$ | no | orthonormal functions $U_l(\tau)$, $\hat U_l(i\nu)$, $V_l(\omega)$ |
| DLR (2021/22) | interpolative decomposition of $K$ | no | real poles $\omega_k$ and interpolation nodes |
| MiniPole (2023/24) | Prony/ESPRIT fit of a given $G$ | yes | a few complex poles |

## History

### 2017: the intermediate representation

{cite:t}`Shinaoka:2017ix` ([arXiv:1702.03054](https://arxiv.org/abs/1702.03054), [DOI](https://doi.org/10.1103/PhysRevB.96.035147)) defined the IR as the singular value expansion
$K(x, y) = \sum_l s_l u_l(x) v_l(y)$ of the kernel (Eq. 9) and showed that the singular values $s_l$ decay at least exponentially (Fig. 2).
The coefficient relation $g_l = -s_l \rho_l$ is Eq. 12 of that paper.
The singular value decomposition of $K$ had long been used in analytic continuation {cite:p}`Creffield:1995,Gunnarsson:2010` ([arXiv:cond-mat/9501119](https://arxiv.org/abs/cond-mat/9501119), Eqs. 1–6; [arXiv:1012.5934](https://arxiv.org/abs/1012.5934), Sec. III B).
What was new was to use the left singular functions as a compact basis for the imaginary-time dependence of Green's functions, built from the kernel itself rather than chosen generically.
Legendre polynomials {cite:p}`Boehnke:2011dd` are recovered in the limit $\Lambda = \beta\omega_\mathrm{max} \to 0$ (Sec. II, Appendix B, Fig. 7), and IR coefficients decay faster than Legendre coefficients (Sec. III B, Fig. 3; Sec. III D, Fig. 5).
In the demonstrated mixed-representation QMC example at $\beta = 100$ and $\omega_m = 0$ (Sec. III D, Eq. 18), 10 IR functions at $\Lambda = 500$ or 20 at $\Lambda = 10^4$ replace 50 Legendre functions (Fig. 5), and for $\Lambda = 500$ the measurement is about $24\times$ faster than with 50 Legendre functions (Fig. 6, which also plots the $\Lambda = 10^4$ timing with 20 functions); this is one example, not a universal speedup.
In the same year {cite:t}`Otsuki:2017er` ([arXiv:1702.03056](https://arxiv.org/abs/1702.03056), [DOI](https://doi.org/10.1103/PhysRevE.95.061302), Sec. II B–C, Eqs. 6, 9–10) combined the SVD with $L_1$ regularization for analytic continuation, the origin of the SpM method.

Not in the 2017 IR paper: an explicit $\log\Lambda$ scaling, discrete poles, and sampling points.

### 2018–2020: IR matures

- {cite:t}`Chikano:2018gd` ([arXiv:1803.07257](https://arxiv.org/abs/1803.07257), [DOI](https://doi.org/10.1103/PhysRevB.98.035104)) found empirically that the basis size grows as $O(\log\beta)$ for fermions and saturates to a constant at large $\beta$ for bosons (Sec. III B, Fig. 4), and counted the singular values above fixed cutoffs ($10^{-5}$ and $10^{-15}$) versus $\Lambda$ (Sec. IV, Fig. 6, reflecting Fig. 5).
- {cite:t}`irbasis2019` ([arXiv:1807.05237](https://arxiv.org/abs/1807.05237), [DOI](https://doi.org/10.1016/j.cpc.2019.02.006)) released the `irbasis` library.
- {cite:t}`Li:2020eu` ([arXiv:1908.07575](https://arxiv.org/abs/1908.07575), [DOI](https://doi.org/10.1103/PhysRevB.101.035144)) introduced **sparse sampling**. In the paper's original recipe, imaginary-time points are the $N$ midpoints of the $N$ intervals bounded by $0$, the $N-1$ roots of the highest retained basis function $U_{N-1}$, and $\beta$ (Sec. II B); Matsubara points maximize $|\hat U_{N-1}|$ inside contiguous groups of equal sign (Sec. II C, Fig. 2) — see [Sparse sampling](sparse_sampling_py.ipynb) for the current library defaults. A separate Chebyshev construction uses the roots of the next Chebyshev function $T_N$ (Sec. II B, Eq. 10; Sec. II C), so the two recipes should not be conflated.
- {cite:t}`Otsuki:2020fn` ([DOI](https://doi.org/10.7566/JPSJ.89.012001)) reviewed sparse modeling in quantum many-body problems.

### 2020: sparse poles from the IR

{cite:t}`sparsebathfitting2021` ([arXiv:2007.03955](https://arxiv.org/abs/2007.03955), July 2020; [DOI](https://doi.org/10.1103/PhysRevB.103.045120)) fitted matrix-valued hybridization functions with a small number of bath levels.
The pole candidates lie on the real axis, on a grid refined between the roots of the highest real-frequency IR function $V_{N_l-1}^\mathrm{F}(\omega)$ (Fig. 1c), and the cost function is written in Matsubara and IR-coefficient space with a group-LASSO term (Eqs. 4–5; group-LASSO geometry in Eq. 6 and Fig. 1d).
A first stage fixes the pole positions and prunes redundant bath levels; a second stage optimizes positions and amplitudes together and prunes again (Fig. 1b; Supplemental Material Sec. II, Algorithm 1).
With the paper's singular-value criterion $S_{N_l-1}^\mathrm{F}/S_0^\mathrm{F} \simeq 10^{-15}$ the IR sizes are $N_l = 40$, 72 and 104 at $\Lambda = 10^2$, $10^3$ and $10^4$, which motivates a bath size of $O(N_\mathrm{SO}\ln\beta)$ (Eq. 3 and following text; numerically $N_\mathrm{bath}^\mathrm{opt} \simeq c N_\mathrm{SO}\ln(\beta W)$ with $c \simeq 2.5$ at threshold $10^{-3}$ in Eq. 7 and Fig. 3).
This is a data-dependent bath-fitting procedure with a DLR-like pole set derived from the IR, not the later universal ID-based DLR construction.

### 2021/22: the discrete Lehmann representation

{cite:t}`DLR` ([arXiv:2107.13094](https://arxiv.org/abs/2107.13094), [DOI](https://doi.org/10.1103/PhysRevB.105.235115)) took the same low-rank observation, which they explicitly relate to the IR (Sec. IV B), and replaced the SVD with an interpolative decomposition (ID).
Poles $\omega_k$ are selected from the columns of a discretized kernel (Sec. IV B, Eq. 15), and imaginary-time and Matsubara nodes from the rows restricted to those poles (Sec. IV C, Eq. 18; Sec. IV D, Eqs. 23–24).
The paper also rederives the IR as an orthogonal basis of the same space (Sec. V, Eqs. 25–28).
The result is an explicit, non-orthogonal expansion
$G(i\nu) \approx \sum_k c_k / (i\nu - \omega_k)$ with real poles (Sec. IV D, Eq. 24).
The DLR rank is $O(\log\Lambda \log 1/\varepsilon)$, inferred numerically in that paper (Sec. IV B, Fig. 3); the paper announces the analysis as forthcoming.
We did not locate a later dedicated published proof of the ID rank scaling, so we state it as **proof not verified**.
The asymptotics of {cite:t}`Misawa2026` for the IR singular values do not by themselves prove the rank bound of the ID-selected DLR.
The library `libdlr` followed {cite:p}`libdlr` ([DOI](https://doi.org/10.1016/j.cpc.2022.108458)).
`sparse-ir` provides a DLR constructed from the IR basis instead of by ID; see [Discrete Lehmann representation](DLR.md) and {cite:t}`Wallerberger2023` ([DOI](https://doi.org/10.1016/j.softx.2022.101266)).

### 2023–2025: minimal pole representation

{cite:t}`MiniPole2024` ([arXiv:2312.10576](https://arxiv.org/abs/2312.10576), [DOI](https://doi.org/10.1103/PhysRevB.110.035154)) introduced the minimal pole representation: the Matsubara data are continued by a Prony approximation and conformally mapped to the unit circle, and a second Prony step on contour moments gives a small number of complex poles (Eq. 1 and *Theory and Method*, Eqs. 2–9).
{cite:t}`MatrixMiniPole2024` ([arXiv:2410.14000](https://arxiv.org/abs/2410.14000), [DOI](https://doi.org/10.1103/PhysRevB.110.235131)) extended this to matrix-valued functions (Eq. 1), replaced Prony by ESPRIT (Sec. II C, Eqs. 8–14), added a real-pole restriction (Sec. III D, Eqs. 29–31), and added a fast variant that takes a DLR as input (Sec. III E, Eq. 32).
{cite:t}`Zhang2025JCP` ([arXiv:2504.01163](https://arxiv.org/abs/2504.01163), [DOI](https://doi.org/10.1063/5.0273763), Sec. II, Eqs. 1–11) applied the idea to real-frequency spectral functions.

### Beyond one-particle functions

For two-particle (three- and four-point) functions there is no single SVD, and each approach builds the representation from products of one-particle kernels.

- **Overcomplete IR** {cite:p}`Shinaoka:2018cg` ([arXiv:1803.01916](https://arxiv.org/abs/1803.01916), [DOI](https://doi.org/10.1103/PhysRevB.97.205111)): four three-point components (Sec. III A, Eq. 11, Fig. 2) and sixteen four-point representations (Sec. III B, Eqs. 19–20 and Table I), built from products of one-particle IR bases with exponentially decaying coefficients (Eqs. 16 and 21), and an extended bosonic basis $U^{\overline{\mathrm{B}}}$ that accommodates the singular contributions (Eqs. 13–14).
- **Sparse sampling and tensor networks** {cite:p}`Shinaoka:2020ji` ([arXiv:1909.07519](https://arxiv.org/abs/1909.07519), [DOI](https://doi.org/10.21468/SciPostPhys.8.1.012)): sparse Matsubara sampling for two-particle Green's functions (Sec. 3, Figs. 2–3) plus a Canonical Polyadic tensor-network compression of the IR coefficients (Sec. 4.1–4.2, Eqs. 11–13, Fig. 4); the tensor compression rank $D$ and the sparse-grid IR truncation are controlled separately (Sec. 5, Fig. 5).
- **Bethe–Salpeter equation in the IR** {cite:p}`Wallerberger2021BSE` ([arXiv:2012.05557](https://arxiv.org/abs/2012.05557), [DOI](https://doi.org/10.1103/PhysRevResearch.3.033168)), with exponential convergence in the basis size $L$ (Fig. 1b; Sec. VI, Figs. 10–11); with the orbital dependence restored the cost is $O(N_\mathrm{orb}^6 L^8)$ time and $O(N_\mathrm{orb}^4 L^4)$ memory for $L = O(\log\Lambda)$ (Fig. 1a; worst-case $O(L^8)$ iterative fitting in Sec. V).
- **Relation to partial spectral functions** {cite:p}`Dirnboeck2024` ([arXiv:2404.05541](https://arxiv.org/abs/2404.05541), [DOI](https://doi.org/10.1103/PhysRevResearch.6.043228)): $n!$ partial Green's functions are paired into $n!/2$ semipartial functions (Sec. II C, Eqs. 18–24, Table I). The fitted components carry ambiguities and differ quantitatively from the physical components even after summing into cyclic cosets (Sec. II D, Eq. 29; Sec. III B–C, Eqs. 36–39, Figs. 3–4), so fitting the total function does not by itself recover partial spectral functions uniquely.
- **DLR for three-point functions** {cite:p}`Kiese2025` ([arXiv:2405.06716](https://arxiv.org/abs/2405.06716), [DOI](https://doi.org/10.1103/PhysRevB.111.035135)): products of simple poles on universal nodes, plus a Kronecker-delta singular term (Sec. II B, Eqs. 13–16; Sec. II C, Eqs. 18–20). The initial representation has $3r^2 + r$ functions before further rank reduction to $\varepsilon$-rank $R < 3r^2 + r$ (Sec. II B–C, Fig. 1).

### 2023: quantics tensor trains

{cite:t}`QTT2023` ([arXiv:2210.12984](https://arxiv.org/abs/2210.12984), [DOI](https://doi.org/10.1103/PhysRevX.13.021015)) proposed a multiscale space-time ansatz based on quantics tensor trains (QTT).
A time, frequency or momentum variable is written in binary digits, each digit corresponding to one length scale, and the resulting tensor is decomposed into a tensor train, which assumes a separation of length scales (Sec. II, Eqs. 1–2).
The ansatz does not rely on the analytic-continuation kernel, so it applies to more general space-time dependence, such as momentum, real-time (nonequilibrium) and two-particle functions.
It also contains the sum-of-exponentials form used by the DLR: a single exponential $e^{-\tau\omega}$ factorizes over the binary digits of $\tau$ and is a tensor train of bond dimension 1, so a sum of $N_\mathrm{P}$ exponentials has bond dimension at most $N_\mathrm{P}$ (Sec. IV A, Eqs. 14–15).
For one-particle functions in imaginary time QTT is less compact than the IR and DLR, but it generalizes naturally to higher dimensions (Sec. IV A).
This is a related approach, not a fourth kernel factorization.

## Why the size grows as $\log\Lambda$

Until recently the $O(\log\Lambda)$ size of the IR was an empirical observation.
{cite:t}`Misawa2026` ([arXiv:2605.24814](https://arxiv.org/abs/2605.24814)) gave an analytic explanation.
At large $\Lambda$ a logarithmic change of variables maps the problem onto a convolution on an interval of length about $\log\Lambda$ (Eqs. 23–24), which gives the asymptotic form

$$
\frac{s_l}{s_0} \approx \left[\cosh\!\left(\frac{\pi^2 l}{2\log\Lambda}\right)\right]^{-1/2},
$$

that is, exponential decay at the rate $\pi^2/(4\log\Lambda)$ (Eqs. 28–29 and Fig. 2a).
Hence the number of singular values above a relative cutoff $\varepsilon$ follows Eq. 30 and Fig. 2b of that paper:

$$
N_\mathrm{eff}(\Lambda; \varepsilon) \approx \frac{2}{\pi^2}\, \mathrm{arcosh}(\varepsilon^{-2})\, \log\Lambda
= O(\log\Lambda \cdot \log 1/\varepsilon).
$$

The figure compares this asymptotic form with singular values computed by `sparse-ir`.
It describes the decay well for small $l$; deep in the tail the computed values fall faster than the asymptotic form, which then overestimates them.

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt
import sparse_ir

lambdas = [1e2, 1e3, 1e4, 1e5]
fig, ax = plt.subplots(figsize=(6, 4))
for i, lam in enumerate(lambdas):
    basis = sparse_ir.FiniteTempBasis('F', beta=lam, wmax=1.0, eps=1e-15)
    s = basis.s / basis.s[0]
    l = np.arange(s.size)
    ax.semilogy(l, s, 'o', ms=3, color=f'C{i}', label=rf'$\Lambda=10^{int(np.log10(lam))}$')
    lc = np.linspace(0, s.size - 1, 400)
    ax.semilogy(lc, np.cosh(np.pi**2 * lc / (2 * np.log(lam)))**-0.5, '-', color=f'C{i}', lw=1)
ax.set_xlabel(r'$l$')
ax.set_ylabel(r'$s_l/s_0$')
ax.set_ylim(1e-16, 2)
ax.legend(title='points: sparse-ir\nlines: asymptotic form')
fig.tight_layout()
plt.show()
```

Two related lines of work look at the same kernel from other directions.

- {cite:t}`Ohzeki2026` ([arXiv:2605.26586](https://arxiv.org/abs/2605.26586)) factors the kernel into a pure Laplace factor and a statistics-dependent weight (Eqs. 5–7), and obtains a generalized singular value decomposition in a weighted metric (Eqs. 12–17), with prolate spheroidal wave functions continued in the bandwidth parameter (Eqs. 8–10), and sampling nodes from an eigenvalue problem for a Legendre colleague matrix (Eqs. 20–25).
  It is a complementary Slepian-based generalized singular-value and sampling construction; its channel capacity $\Lambda/\pi$ (Eq. 11) refers to that weighted channel, not to the ordinary IR rank.
  The logarithmic growth of the standard IR rank is the subject of {cite:t}`Misawa2026`.
- In lattice QCD the zero-temperature Laplace kernel $e^{-\omega t}$ on a half-line is diagonalized by the Mellin transform, with continuous singular values $\sqrt{\pi/\cosh(\pi s)}$ and modes that are oscillatory in $\log\omega$ {cite:p}`Bruno2025,TsujiHashimoto2026,Hashimoto2026` ([arXiv:2407.04141](https://arxiv.org/abs/2407.04141), [DOI](https://doi.org/10.1103/PhysRevD.111.094515), Eqs. 1, 6–8; [arXiv:2605.15674](https://arxiv.org/abs/2605.15674), Sec. 3; [arXiv:2609.02239](https://arxiv.org/abs/2609.02239), Sec. 4).
  The resemblance to the IR asymptotics above is an analogy between different kernels and measures, not a quantitative identification.
  {cite:t}`Misawa2026` ([arXiv:2605.24814](https://arxiv.org/abs/2605.24814), Eqs. 25–27) does obtain the corresponding symbol $\pi/\cosh(\pi k)$ on a finite logarithmic interval of length $L_\mathrm{eff} = 2\log\Lambda + O(1)$, with $k_l \approx l\pi/L_\mathrm{eff}$; the finite-temperature bridge is his asymptotic argument, not a theorem of the lattice-QCD papers.

## Sizes

The table gives the IR basis size (fermions, $\omega_\mathrm{max} = 1$, $\beta = \Lambda$) at several relative cutoffs $\varepsilon$, computed with `sparse-ir`.

```{code-cell} ipython3
epss = [1e-6, 1e-10, 1e-14]
print('Lambda  ' + ''.join(f'eps={e:.0e}'.rjust(12) for e in epss))
for lam in lambdas:
    sizes = [sparse_ir.FiniteTempBasis('F', beta=lam, wmax=1.0, eps=e).size for e in epss]
    print(f'{lam:6.0e}  ' + ''.join(f'{n:12d}' for n in sizes))
```

The size grows linearly in $\log\Lambda$ at fixed $\varepsilon$ and roughly linearly in $\log 1/\varepsilon$ at fixed $\Lambda$, as the asymptotic form above predicts.
The same counts are reproduced by the released `sparse-ir` 0.10.0 crate.

The DLR has the same $O(\log\Lambda\log 1/\varepsilon)$ scaling with a comparable size.
For example, {cite:t}`DLR` ([arXiv:2107.13094](https://arxiv.org/abs/2107.13094), Fig. 8) report 91 IR functions and 96 DLR poles at $\Lambda = 10^4$, $\varepsilon = 10^{-14}$; this is one parameter point, not a universal ordering.
The SVD is optimal for its own norm and truncation criterion, whereas the DLR trades some compactness for an explicit pole form.
MiniPole is not a basis and cannot be compared in the same way: its number of poles depends on the function being fitted and on the tolerance, and it is often much smaller for smooth spectra.

### Reproducible error-versus-size comparison

Released `sparse-ir` (Rust crates `0.9`/`0.10` and Python `sparse-ir` 2.1.4 / `pylibsparseir` 0.9.0) constructs its DLR from the IR basis rather than by independent interpolative decomposition, so the independent ID-based DLR curve and tables below use the released `pydlr` 1.0.1 (`libdlr` {cite:p}`libdlr`) package alongside `sparse-ir` 2.1.4 and `mini-pole` 0.7 (together with its undeclared runtime dependency `kneed` 0.9.0), as pinned in `uv.lock` at this snapshot.
All numbers (recorded in `scripts/compare_sizes.json`) and the figure below are reproduced by running:

```bash
uv run --frozen python scripts/compare_sizes.py
```

Running `uv run --frozen python scripts/compare_sizes.py --check` re-runs the benchmark without modifying tracked files and requires identical package versions, exact sizes, and tight agreement in achieved errors with `scripts/compare_sizes.json`, so it can also exit nonzero with the same `uv.lock` on a different BLAS/LAPACK library or CPU architecture, such as a Linux x86_64 OpenBLAS run that selects slightly different pivoted-QR (`pydlr`) or ESPRIT (`mini-pole`) sizes.
The committed numbers in `scripts/compare_sizes.json` (and the figure and tables below) come from the macOS arm64 run of `scripts/compare_sizes.py`; exact pivoted-QR (`pydlr`) and ESPRIT (`mini-pole`) sizes and achieved errors shift slightly with BLAS/LAPACK library and CPU architecture (typically by $\pm 1$ pole/rank while preserving the same qualitative curves and order-of-magnitude errors).

**Shared test problem and evaluation protocol.**
All four methods approximate the same fermionic Green's function generated from $N_\mathrm{poles} = 400$ real poles $\omega_k \sim \mathrm{Uniform}(-0.95\,\omega_\mathrm{max}, 0.95\,\omega_\mathrm{max})$ with positive weights $c_k \sim \mathrm{Exp}(1)$ normalized to $\sum_k c_k = 1$, using `numpy.random.default_rng(42)` at $\beta = 1000$, $\omega_\mathrm{max} = 1$ ($\Lambda = 1000$).
Achieved errors are measured on the same two evaluation grids:
- **Imaginary time ($\mathcal{T}_\mathrm{eval}$):** 2001 uniform points on $[0, \beta]$, normalized by $\|G(\tau)\|_\infty = \max_{\tau \in \mathcal{T}_\mathrm{eval}} |G(\tau)| \approx 0.508549$.
- **Matsubara frequency ($\mathcal{N}_\mathrm{eval}$):** 1000 symmetric odd reduced frequencies $n = \pm(2m+1)$ ($m \in \{0,\dots,199\}$ plus log-spaced $m \in [200, 10000]$, covering $|n| \le 20001$, $|\nu| \le 62.83$), normalized by $\|G(\mathrm{i}\nu)\|_\infty = \max_{n \in \mathcal{N}_\mathrm{eval}} |G(\mathrm{i}\nu_n)| \approx 3.534333$.

**Fit nodes and MiniPole contour domains.**
- **IR (`sparse-ir` 2.1.4):** fitted on the default `TauSampling` nodes (the $L$ roots of $U_L(\tau)$, the first singular function beyond the $L$-function basis — the current library default documented in [Sparse sampling](sparse_sampling_py.ipynb), distinct from the original $U_{N-1}$-midpoint recipe in {cite:t}`Li:2020eu`); the driver also reports `MatsubaraSampling` fits and the IR-derived `DiscreteLehmannRepresentation` (same size $L$, comparable errors).
- **DLR (ID, `pydlr` 1.0.1):** fitted on the $r$ ID-selected imaginary-time nodes; the driver also reports ID Matsubara-node fits.
- **MiniPole (direct, `mini-pole` 0.7 `MiniPole`):** fitted on the uniform positive Matsubara grid $m = 0,\dots,999$ ($n \in \{1,\dots,1999\}$, `n0=0`, `symmetry=False`, `err_type="abs"`), so its contour domain is $[\mathrm{i}\nu_0, \mathrm{i}\nu_{999}]$ ($\nu \in [3.14\times 10^{-3}, 6.28]$), ten times narrower than the evaluation domain $|\nu| \le 62.83$.
- **MiniPoleDLR (DLR-accelerated, `mini-pole` 0.7 `MiniPoleDLR`):** takes the `pydlr` $\varepsilon = 10^{-14}$ real-pole representation ($r = 68$ poles) as input, with conformal-map contour domain $[\mathrm{i}\nu_0, \mathrm{i}\nu_{1000}]$ ($\nu \in [3.14\times 10^{-3}, 6.29]$, `n0=0`, `nmax=1000`, `k_max=200`, `symmetry=False`, `err_type="abs"`).
- **MiniPole $G(\tau)$ route:** both MiniPole variants extend to negative Matsubara frequencies by Hermitian symmetry $G_\mathrm{MP}(-\mathrm{i}\nu) = G_\mathrm{MP}(\mathrm{i}\nu)^*$ and obtain $G_\mathrm{MP}(\tau)$ by returning through a reference IR basis ($\varepsilon = 10^{-15}$, $L = 72$).

```{figure} figures/error_vs_size.png
:name: fig-error-vs-size
:width: 100%

Relative $L_\infty$ approximation error $\|G_\mathrm{approx} - G\|_\infty / \|G\|_\infty$ versus representation size ($L$ for IR, $r$ for ID-DLR, $M$ for MiniPole / MiniPoleDLR) on the shared 400-pole fermionic test Green's function (`seed=42`, $\beta = 1000$, $\omega_\mathrm{max} = 1$, $\Lambda = 1000$).
Left: imaginary time $\tau \in [0, \beta]$ (2001 uniform points, denominator $\|G(\tau)\|_\infty \approx 0.508549$).
Right: Matsubara frequency $\mathrm{i}\nu_n$ (1000 symmetric odd frequencies up to $|n| = 20001$, $|\nu| \le 62.83$, denominator $\|G(\mathrm{i}\nu)\|_\infty \approx 3.534333$).
IR (`sparse-ir` 2.1.4, $\tau$-fit, $\varepsilon \in [10^{-14}, 10^{-3}]$) and ID-based DLR (`pydlr` 1.0.1, $\tau$-fit, same $\varepsilon$ sweep) follow the same qualitative exponential error-versus-size curve, within one to two decades at loose $\varepsilon$, down to $\sim 10^{-14}$.
Data-dependent MiniPole (`mini-pole` 0.7, direct ESPRIT on $m \in [0, 999]$ and DLR-accelerated `MiniPoleDLR` with contour $m \in [0, 1000]$, `k_max=200`) reaches a matched achieved error with roughly half as many complex poles as IR (factor $\approx 1.6\text{--}2.3\times$: in the committed macOS arm64 snapshot, $M = 17$ versus $L \approx 28$ at $\approx 4\times 10^{-6}$ in $\tau$, and $M = 20$ versus $L \approx 40\text{--}46$, with $L \approx 40$ at $\approx 2\times 10^{-8}$ in $\tau$ and $L \approx 46$ at $\approx 3\times 10^{-10}$ in $\mathrm{i}\nu$; against ID-DLR at the same full-grid $\mathrm{i}\nu$ error, $r \approx 50$, i.e., $\approx 2.5\times$).
In panel (b), MiniPole and MiniPoleDLR are evaluated on the full $|\nu| \le 62.83$ grid, which extends $10\times$ beyond their $[\mathrm{i}\nu_0, \mathrm{i}\nu_{999/1000}]$ ($|\nu| \le 6.29$) fit contours; inside the contour, direct MiniPole reaches $\mathrm{err}_{\mathrm{i}\nu}^\mathrm{cnt} = 4.08\times 10^{-11}$ at $M = 20$ (see table below).
Generated on macOS arm64 by `uv run --frozen python scripts/compare_sizes.py` (`uv.lock` snapshot recorded in `scripts/compare_sizes.json`).
```

Selected rows from the driver output at $\Lambda = 1000$ (relative $L_\infty$ errors with the denominators above; for MiniPole and MiniPoleDLR, $\mathrm{err}_{\mathrm{i}\nu}^\mathrm{cnt}$ restricts the numerator to each variant's contour domain — $m \le 999$ for direct MiniPole, $m \le 1000$ for MiniPoleDLR — while keeping the same denominator $\|G(\mathrm{i}\nu)\|_\infty$):

| method | tolerance | size | $\mathrm{err}_\tau$ | $\mathrm{err}_{\mathrm{i}\nu}$ (full grid) | $\mathrm{err}_{\mathrm{i}\nu}^\mathrm{cnt}$ (contour) |
|---|---:|---:|---:|---:|---:|
| IR (`sparse-ir`, $\tau$-fit) | $10^{-4}$ | 25 | $1.33\times 10^{-5}$ | $2.45\times 10^{-5}$ | — |
| IR (`sparse-ir`, $\tau$-fit) | $10^{-8}$ | 43 | $9.75\times 10^{-10}$ | $1.41\times 10^{-9}$ | — |
| IR (`sparse-ir`, $\tau$-fit) | $10^{-12}$ | 60 | $1.79\times 10^{-13}$ | $1.42\times 10^{-13}$ | — |
| IR (`sparse-ir`, $\tau$-fit) | $10^{-14}$ | 68 | $2.06\times 10^{-14}$ | $6.92\times 10^{-15}$ | — |
| DLR (ID, `pydlr`, $\tau$-fit) | $10^{-4}$ | 24 | $1.04\times 10^{-4}$ | $1.28\times 10^{-3}$ | — |
| DLR (ID, `pydlr`, $\tau$-fit) | $10^{-8}$ | 43 | $5.39\times 10^{-9}$ | $4.94\times 10^{-9}$ | — |
| DLR (ID, `pydlr`, $\tau$-fit) | $10^{-12}$ | 61 | $5.76\times 10^{-14}$ | $1.05\times 10^{-13}$ | — |
| DLR (ID, `pydlr`, $\tau$-fit) | $10^{-14}$ | 68 | $1.98\times 10^{-14}$ | $3.45\times 10^{-14}$ | — |
| MiniPole (direct, $m \in [0, 999]$) | $10^{-4}$ | 10 | $6.69\times 10^{-4}$ | $9.28\times 10^{-6}$ | $9.28\times 10^{-6}$ |
| MiniPole (direct, $m \in [0, 999]$) | $10^{-8}$ | 17 | $3.61\times 10^{-6}$ | $4.38\times 10^{-8}$ | $1.19\times 10^{-8}$ |
| MiniPole (direct, $m \in [0, 999]$) | $10^{-12}$ | 20 | $1.85\times 10^{-8}$ | $2.92\times 10^{-10}$ | $4.08\times 10^{-11}$ |
| MiniPoleDLR (DLR-accel., $m \in [0, 1000]$) | $10^{-4}$ | 7 | $1.55\times 10^{-2}$ | $6.16\times 10^{-4}$ | $6.16\times 10^{-4}$ |
| MiniPoleDLR (DLR-accel., $m \in [0, 1000]$) | $10^{-8}$ | 13 | $6.22\times 10^{-5}$ | $5.60\times 10^{-6}$ | $5.60\times 10^{-6}$ |
| MiniPoleDLR (DLR-accel., $m \in [0, 1000]$) | $10^{-12}$ | 17 | $2.11\times 10^{-7}$ | $2.69\times 10^{-7}$ | $2.69\times 10^{-7}$ |
| MiniPoleDLR (DLR-accel., $m \in [0, 1000]$) | $10^{-14}$ | 18 | $4.64\times 10^{-8}$ | $3.48\times 10^{-7}$ | $3.48\times 10^{-7}$ |

Across $\Lambda \in \{10^2, 10^3, 10^4\}$ on the same 400-pole spectrum (`seed=42`, $\omega_\mathrm{max} = 1$, $\tau$-fit, evaluated on 2001 uniform $\tau$ points in $[0, \beta]$ and symmetric odd frequencies $|n| \le \min(20001, 20\beta + 1)$ normalized by $\|G\|_\infty$ on each grid), IR (`sparse-ir` 2.1.4) and ID-based DLR (`pydlr` 1.0.1) agree in size within one function at matched nominal cutoff $\varepsilon$, with comparable errors in $\tau$ and larger ID-DLR errors in $\mathrm{i}\nu$ at looser $\varepsilon$ (in the committed macOS arm64 snapshot at $\varepsilon = 10^{-6}$, $7.1\times$ at $\Lambda = 10^2$, $12.0\times$ at $\Lambda = 10^3$, and $12.6\times$ at $\Lambda = 10^4$):

| $\Lambda$ | $\varepsilon$ | $L$ (IR) | IR $\mathrm{err}_\tau$ | IR $\mathrm{err}_{\mathrm{i}\nu}$ | $r$ (ID-DLR) | ID-DLR $\mathrm{err}_\tau$ | ID-DLR $\mathrm{err}_{\mathrm{i}\nu}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^2$ | $10^{-6}$ | 21 | $1.18\times 10^{-7}$ | $1.78\times 10^{-7}$ | 21 | $2.19\times 10^{-7}$ | $1.26\times 10^{-6}$ |
| $10^2$ | $10^{-10}$ | 30 | $1.15\times 10^{-11}$ | $5.53\times 10^{-12}$ | 31 | $6.68\times 10^{-12}$ | $5.89\times 10^{-12}$ |
| $10^2$ | $10^{-14}$ | 38 | $1.32\times 10^{-14}$ | $1.98\times 10^{-15}$ | 39 | $4.84\times 10^{-15}$ | $1.67\times 10^{-15}$ |
| $10^3$ | $10^{-6}$ | 34 | $1.90\times 10^{-7}$ | $2.26\times 10^{-7}$ | 35 | $1.38\times 10^{-7}$ | $2.71\times 10^{-6}$ |
| $10^3$ | $10^{-10}$ | 52 | $2.39\times 10^{-11}$ | $2.71\times 10^{-11}$ | 51 | $2.14\times 10^{-11}$ | $1.79\times 10^{-10}$ |
| $10^3$ | $10^{-14}$ | 68 | $2.06\times 10^{-14}$ | $6.92\times 10^{-15}$ | 68 | $1.98\times 10^{-14}$ | $3.45\times 10^{-14}$ |
| $10^4$ | $10^{-6}$ | 48 | $2.24\times 10^{-7}$ | $2.24\times 10^{-7}$ | 47 | $8.53\times 10^{-8}$ | $2.82\times 10^{-6}$ |
| $10^4$ | $10^{-10}$ | 74 | $2.27\times 10^{-11}$ | $9.83\times 10^{-12}$ | 73 | $1.72\times 10^{-11}$ | $1.88\times 10^{-10}$ |
| $10^4$ | $10^{-14}$ | 98 | $4.63\times 10^{-14}$ | $4.37\times 10^{-14}$ | 97 | $3.64\times 10^{-14}$ | $7.21\times 10^{-14}$ |

## Properties and when to use which

| | IR | DLR | MiniPole |
|---|---|---|---|
| construction | SVD of $K$ | ID of $K$ | ESPRIT fit of the given $G$ |
| data-dependent | no | no | yes |
| size | optimal for the SVD truncation criterion | same scaling, comparable size | depends on the data and tolerance; small for smooth spectra |
| form | numerical functions (piecewise polynomials) | $\sum_k c_k/(i\nu-\omega_k)$, real $\omega_k$ | $\sum_j A_j/(z-\xi_j)$, complex $\xi_j$ |
| orthogonal | yes | no | no |
| sampling | sparse sampling points derived from the basis functions | ID-selected nodes | not a sampling scheme |
| $G(\tau)$ | $U_l(\tau)$ directly | explicit exponentials | needs an extra step (see below) |
| convenient for | compression, sparse sampling, linear algebra in coefficient space | convolutions, Dyson equation, analytic operations with poles | analytic continuation, compact pole models |

The DLR error and reconstruction theorems {cite:p}`DLR` ([arXiv:2107.13094](https://arxiv.org/abs/2107.13094), Sec. IV B Theorem 1; Sec. IV C Lemma 1 and Theorem 2) concern the approximated function; the DLR coefficients themselves can be ill-conditioned or non-unique (remark after Theorem 2).

```{note}
**MiniPole and $G(\tau)$.**
The scalar MiniPole pole sum represents the function in the upper half plane ({cite:t}`MiniPole2024`, [arXiv:2312.10576](https://arxiv.org/abs/2312.10576), Eq. 1), and the matrix version notes that real poles are wanted when a representation valid in both half planes is needed ({cite:t}`MatrixMiniPole2024`, [arXiv:2410.14000](https://arxiv.org/abs/2410.14000), Sec. III D).
On the negative Matsubara axis the function is given by the mirrored poles, since $G(-i\nu) = G(i\nu)^\dagger$ (complex conjugate for scalar or Hermitian-symmetric data).
A sum of complex poles therefore cannot be inserted unchanged into the fermionic imaginary-time kernel for all Matsubara frequencies.
Obtaining $G(\tau)$ requires a two-branch reconstruction or a return through the IR or DLR; for scalar spectral data there is also the spectral route $\rho_\mathrm{MP}(\omega) = -\mathrm{Im}\,G_\mathrm{MP}^R(\omega)/\pi$ followed by $G_\mathrm{MP}(\tau) = -\int d\omega\, K_F(\tau,\omega)\,\rho_\mathrm{MP}(\omega)$.
It is an extra step, not an impossibility.
```

## Related approach: minimax grids

{cite:t}`Kaltak2020` ([arXiv:1909.01740](https://arxiv.org/abs/1909.01740), [DOI](https://doi.org/10.1103/PhysRevB.101.205145)) construct optimized imaginary-time and imaginary-frequency quadrature grids, almost-isometric subspaces and time–frequency transformations for specified function families.
Their construction treats general correlation functions that are analytic away from the real axis and decay as $O(1/z)$ or faster, including $G$ and $G\Sigma$ (Sec. IV A), so it is not restricted to one particular integral.
The convergence estimate quoted in that paper is $6.7\log(2+N)\exp(-\pi\sqrt{2N})$ for the $\tau$-domain minimax problem IC on $[1, R_N]$ (Sec. III A, Table I); similar rates for the other problems are numerical observations (Sec. III A and Sec. VII).
For the RPA and GW examples on Si and SrVO$_3$, 16 or more quadrature points give absolute grand-potential errors of order $1~\mu\mathrm{eV}$ (Sec. VII A–B, Figs. 7–10); this is not a universal $10^{-6}$ relative accuracy for $G$.
The paper cites the IR and sparse sampling in the introduction (Sec. I) and notes a close connection to the IR basis while stating that the connection to $\varepsilon$-isometric subspaces is not immediately evident (Sec. III C).
IR and DLR provide one data-independent space with sampling points for any $G$ of the given statistics and $\Lambda$; minimax grids are optimized for the specified family of functions and sums and can use fewer points for that task.
We are not aware of a systematic head-to-head comparison, so this page does not rank them.

The cited works are listed in [Additional material](additional_material.md).
