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
The singular-value figure and the IR size table are computed when this page is built, using the released `sparse-ir` Python package.

```{admonition} Status: text and citation audit complete, comparison figure and drivers pending
:class: warning
This text follows the research notes vetted in [SpM-lab/sparse-ir-doc#6](https://github.com/SpM-lab/sparse-ir-doc/issues/6) and the primary-source citation audit in [SpM-lab/sparse-ir-doc#13](https://github.com/SpM-lab/sparse-ir-doc/issues/13).
The error-versus-size comparison figure and reproducible size drivers are still pending (marked **TODO** in the Sizes section and listed at the end), and cross-repository placement links remain tracked in #13.
```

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

```{admonition} TODO: reproducible size comparison
:class: warning
The independent ID-based DLR builder is not in any released crate — `sparse-ir` 0.9/0.10 build the DLR from an IR basis — so a published IR-versus-DLR size table would mix a released IR column with a development-only DLR column.
An exploratory run against a development snapshot of `sparse-ir-rs` (`main` at `322b418`) found the IR and DLR sizes agreeing within a few functions at similar achieved errors on a random 400-pole spectrum, with the DLR rank equal to or below the IR size at some points.
Those numbers are not quoted here as published values.
Before a table is added, commit small drivers with a lockfile, the exact command, seed, $\beta$, $\omega_\mathrm{max}$, tolerance, fit nodes, evaluation grid and error normalization; use one shared test function for IR, DLR and MiniPole; and report achieved errors in both $\tau$ and $i\nu$, with a defined denominator.
For MiniPole, label the DLR-accelerated variant and report its contour domain separately from the evaluation domain.
```

```{admonition} TODO: figure — error versus size
:class: warning
The planned second figure (error versus basis or pole size for IR, DLR and MiniPole on the same test function) is deferred until the drivers above exist.
```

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

## Open items

```{admonition} Remaining work before this page is final
:class: warning
- **Figures.** The singular-value figure above is generated at build time. The error-versus-size figure is missing (see the TODO in the Sizes section).
- **Size tables.** Reproducible drivers against released implementations are missing (see the TODO in the Sizes section).
```

The cited works are listed in [Additional material](additional_material.md).
