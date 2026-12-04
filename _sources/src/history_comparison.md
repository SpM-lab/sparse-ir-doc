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

```{admonition} Status: text complete, figures and citation audit pending
:class: warning
This text follows the research notes vetted in [SpM-lab/sparse-ir-doc#6](https://github.com/SpM-lab/sparse-ir-doc/issues/6).
The page text is complete, but the figure set is incomplete and the paper-by-paper citation audit has not been done.
The open items are listed at the end and marked **TODO** where they occur.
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

{cite:t}`Shinaoka:2017ix` defined the IR as the singular value expansion
$K(x, y) = \sum_l s_l u_l(x) v_l(y)$ of the kernel (Eq. 9) and showed that the singular values $s_l$ decay at least exponentially (Fig. 2).
The coefficient relation $g_l = -s_l \rho_l$ is Eq. 12 of that paper.
The singular value decomposition of $K$ had long been used in analytic continuation.
What was new was to use the left singular functions as a compact basis for the imaginary-time dependence of Green's functions, built from the kernel itself rather than chosen generically.
Legendre polynomials {cite:p}`Boehnke:2011dd` are recovered in the limit $\Lambda = \beta\omega_\mathrm{max} \to 0$, and IR coefficients decay faster than Legendre coefficients.
In the demonstrated mixed-representation QMC example, about 10–20 IR functions replace about 50 Legendre functions and the measurement is about $24\times$ faster; this is one example, not a universal speedup.
In the same year {cite:t}`Otsuki:2017er` combined the SVD with $L_1$ regularization for analytic continuation, the origin of the SpM method.

Not in the 2017 IR paper: an explicit $\log\Lambda$ scaling, discrete poles, and sampling points.

### 2018–2020: IR matures

- {cite:t}`Chikano:2018gd` found empirically that the basis size grows as $O(\log\beta)$ for fermions and saturates for bosons (Fig. 4), and counted the singular values above a cutoff versus $\Lambda$ (Fig. 6).
- {cite:t}`irbasis2019` released the `irbasis` library.
- {cite:t}`Li:2020eu` introduced **sparse sampling**. Imaginary-time points are midpoints of the intervals cut by the roots of the highest retained basis function $U_{N-1}$, together with the endpoints; Matsubara points maximize $|\hat U_{N-1}|$ inside contiguous groups of equal sign. A separate Chebyshev construction uses the roots of the next Chebyshev function, so the two recipes should not be conflated.
- {cite:t}`Otsuki:2020fn` reviewed sparse modeling in quantum many-body problems.

### 2020: sparse poles from the IR

{cite:t}`sparsebathfitting2021` (arXiv July 2020) fitted matrix-valued hybridization functions with a small number of bath levels.
The pole candidates lie on the real axis, on a grid refined between the roots of the highest real-frequency IR function $V_{L-1}(\omega)$ (Fig. 1c), and the cost function is written in IR-coefficient space with a group-LASSO term (Eqs. 4–5).
A first stage fixes the pole positions and prunes redundant bath levels; a second stage optimizes positions and amplitudes together and prunes again.
With the paper's singular-value criterion of about $10^{-15}$ the IR sizes are 40, 72 and 104 at $\Lambda = 10^2$, $10^3$ and $10^4$, which motivates a bath size of $O(N_\mathrm{SO}\ln\beta)$.
This is a data-dependent bath-fitting procedure with a DLR-like pole set derived from the IR, not the later universal ID-based DLR construction.

### 2021/22: the discrete Lehmann representation

{cite:t}`DLR` took the same low-rank observation, which they explicitly relate to the IR (Sec. IV B), and replaced the SVD with an interpolative decomposition (ID).
Poles $\omega_k$ are selected from the columns of a discretized kernel, and imaginary-time and Matsubara nodes from the rows restricted to those poles.
The paper also rederives the IR as an orthogonal basis of the same space (Sec. V).
The result is an explicit, non-orthogonal expansion
$G(i\nu) \approx \sum_k c_k / (i\nu - \omega_k)$ with real poles.
The DLR rank is $O(\log\Lambda \log 1/\varepsilon)$, inferred numerically in that paper (Sec. IV B, Fig. 3); the paper announces the analysis as forthcoming.
We did not locate a later dedicated published proof of the ID rank scaling, so we state it as **proof not verified**.
The asymptotics of {cite:t}`Misawa2026` for the IR singular values do not by themselves prove the rank bound of the ID-selected DLR.
The library `libdlr` followed {cite:p}`libdlr`.
`sparse-ir` provides a DLR constructed from the IR basis instead of by ID; see [Discrete Lehmann representation](DLR.md) and {cite:t}`Wallerberger2023`.

### 2023–2025: minimal pole representation

{cite:t}`MiniPole2024` introduced the minimal pole representation: the Matsubara data are continued by a Prony approximation and conformally mapped to the unit circle, and a second Prony step on contour moments gives a small number of complex poles (Eq. 1 and the method section).
{cite:t}`MatrixMiniPole2024` extended this to matrix-valued functions, replaced Prony by ESPRIT, and added a fast variant that takes a DLR as input (Sec. III D–E).
{cite:t}`Zhang2025JCP` applied the idea to real-frequency spectral functions.

### Beyond one-particle functions

For two-particle (three- and four-point) functions there is no single SVD, and each approach builds the representation from products of one-particle kernels.

- **Overcomplete IR** {cite:p}`Shinaoka:2018cg`: four three-point components and sixteen four-point representations, built from products of one-particle IR bases, with an extended bosonic basis that accommodates the singular contributions (Eqs. 11, 16, 19–20 and Table I).
- **Sparse sampling and tensor networks** {cite:p}`Shinaoka:2020ji`: sparse Matsubara sampling for two-particle Green's functions plus a tensor-network compression of the IR coefficients (Secs. 3 and 4.1); the tensor compression and the sparse-grid accuracy are controlled separately.
- **Bethe–Salpeter equation in the IR** {cite:p}`Wallerberger2021BSE`, with exponential convergence in the basis size; with the orbital dependence restored the cost is $O(N_\mathrm{orb}^6 L^8)$ time and $O(N_\mathrm{orb}^4 L^4)$ memory for $L \propto \log\Lambda$.
- **Relation to partial spectral functions** {cite:p}`Dirnboeck2024`: $n!$ partial Green's functions are paired into $n!/2$ semipartial functions. The fitted components carry ambiguities and differ quantitatively from the physical components, so fitting the total function does not by itself recover partial spectral functions uniquely.
- **DLR for three-point functions** {cite:p}`Kiese2025`: products of simple poles on universal nodes, plus a Kronecker-delta singular term (Eqs. 13–16 and Sec. II C). The initial representation has $3r^2 + r$ functions before further rank reduction.

### 2023: quantics tensor trains

{cite:t}`QTT2023` proposed a multiscale space-time ansatz based on quantics tensor trains (QTT).
A time, frequency or momentum variable is written in binary digits, each digit corresponding to one length scale, and the resulting tensor is decomposed into a tensor train, which assumes a separation of length scales.
The ansatz does not rely on the analytic-continuation kernel, so it applies to more general space-time dependence, such as momentum, real-time (nonequilibrium) and two-particle functions.
It also contains the sum-of-exponentials form used by the DLR: a single exponential $e^{-\tau\omega}$ factorizes over the binary digits of $\tau$ and is a tensor train of bond dimension 1, so a sum of $N_\mathrm{P}$ exponentials has bond dimension at most $N_\mathrm{P}$.
For one-particle functions in imaginary time QTT is less compact than the IR and DLR, but it generalizes naturally to higher dimensions.
This is a related approach, not a fourth kernel factorization.

## Why the size grows as $\log\Lambda$

Until recently the $O(\log\Lambda)$ size of the IR was an empirical observation.
{cite:t}`Misawa2026` gave an analytic explanation.
At large $\Lambda$ a logarithmic change of variables maps the problem onto a convolution on an interval of length about $\log\Lambda$, which gives the asymptotic form

$$
\frac{s_l}{s_0} \approx \left[\cosh\!\left(\frac{\pi^2 l}{2\log\Lambda}\right)\right]^{-1/2},
$$

that is, exponential decay at the rate $\pi^2/(4\log\Lambda)$ (Eq. 28 and Fig. 2a).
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

- {cite:t}`Ohzeki2026` factors the kernel into a pure Laplace factor and a statistics-dependent weight, and obtains a generalized singular value decomposition in a weighted metric, with prolate spheroidal wave functions continued in the bandwidth parameter, and sampling nodes from an eigenvalue problem for a Legendre colleague matrix.
  It is a complementary Slepian-based generalized singular-value and sampling construction; its channel capacity $\Lambda/\pi$ refers to that weighted channel, not to the ordinary IR rank.
  The logarithmic growth of the standard IR rank is the subject of {cite:t}`Misawa2026`.
- In lattice QCD the Laplace kernel $e^{-\omega t}$ on a half-line is diagonalized by the Mellin transform, with continuous singular values $\sqrt{\pi/\cosh(\pi s)}$ and modes that are oscillatory in $\log\omega$ {cite:p}`Hashimoto2026,TsujiHashimoto2026,Bruno2025`.
  The resemblance to the IR asymptotics above is an analogy between different kernels and measures, not a quantitative identification.
  {cite:t}`Misawa2026` does obtain the corresponding symbol $\pi/\cosh(\pi k)$ on a finite logarithmic interval of length $L_\mathrm{eff} = 2\log\Lambda + O(1)$, with $k_l \approx l\pi/L_\mathrm{eff}$; the finite-temperature bridge is his asymptotic argument, not a theorem of the lattice-QCD papers.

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
For example, {cite:t}`DLR` (Fig. 8) report 91 IR functions and 96 DLR poles at $\Lambda = 10^4$, $\varepsilon = 10^{-14}$; this is one parameter point, not a universal ordering.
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

The DLR error and reconstruction theorems {cite:p}`DLR` concern the approximated function; the DLR coefficients themselves can be ill-conditioned or non-unique.

```{note}
**MiniPole and $G(\tau)$.**
The scalar MiniPole pole sum represents the function in the upper half plane (Eq. 1), and the matrix version notes that real poles are wanted when a representation valid in both half planes is needed (Sec. III D).
On the negative Matsubara axis the function is given by the mirrored poles, since $G(-i\nu) = G(i\nu)^\dagger$ (complex conjugate for scalar or Hermitian-symmetric data).
A sum of complex poles therefore cannot be inserted unchanged into the fermionic imaginary-time kernel for all Matsubara frequencies.
Obtaining $G(\tau)$ requires a two-branch reconstruction or a return through the IR or DLR; for scalar spectral data there is also the spectral route $\rho_\mathrm{MP}(\omega) = -\mathrm{Im}\,G_\mathrm{MP}^R(\omega)/\pi$ followed by $G_\mathrm{MP}(\tau) = -\int d\omega\, K_F(\tau,\omega)\,\rho_\mathrm{MP}(\omega)$.
It is an extra step, not an impossibility.
```

## Related approach: minimax grids

{cite:t}`Kaltak2020` construct optimized imaginary-time and imaginary-frequency quadrature grids, almost-isometric subspaces and time–frequency transformations for specified function families.
Their construction treats general correlation functions that are analytic away from the real axis and decay as $O(1/z)$ or faster, including $G$ and $G\Sigma$ (Sec. IV A), so it is not restricted to one particular integral.
The convergence estimate quoted in that paper is $6.7\log(2+N)\exp(-\pi\sqrt{2N})$ for the interpolation problem on $[1, R_N]$; similar rates for the other problems are numerical observations.
For the RPA and GW examples on Si and SrVO$_3$, about 15–20 points give absolute energy errors of order $1~\mu\mathrm{eV}$ (Sec. VII, Figs. 7–10); this is not a universal $10^{-6}$ relative accuracy for $G$.
The paper cites the IR and sparse sampling as closely connected but says that the connection to its construction is not immediately evident (Sec. III B).
IR and DLR provide one data-independent space with sampling points for any $G$ of the given statistics and $\Lambda$; minimax grids are optimized for the specified family of functions and sums and can use fewer points for that task.
We are not aware of a systematic head-to-head comparison, so this page does not rank them.

## Open items

```{admonition} Remaining work before this page is final
:class: warning
- **Figures.** The singular-value figure above is generated at build time. The error-versus-size figure is missing (see the TODO in the Sizes section).
- **Size tables.** Reproducible drivers against released implementations are missing (see the TODO in the Sizes section).
- **Citation audit.** The journal metadata of the principal references has been spot-checked, but every claim in the history and two-particle sections still needs a paper-by-paper equation or figure annotation: the 2017 IR numbers, the sparse bath-fitting sizes and algorithm, the sparse two-particle sampling and tensor compression, the BSE cost, the overcomplete-IR components and singular terms, the three-point DLR rank count, the pairing and ambiguities in the partial-spectral-function relation, the Chikano figure references and the minimax scope and numbers.
- **Historical attribution.** The sentence that the SVD of the kernel was already used in analytic continuation (often credited to Creffield, Jarrell–Gubernatis and Gunnarsson) is still uncited and needs a verified reference.
- **Mellin attribution.** Confirm that the quantitative finite-temperature bridge is attributed to Misawa's asymptotic argument only, and not to the lattice-QCD papers.
- **Placement.** Link this page from the Rust book's representations section (SpM-lab/sparse-ir-rs#312) and from the Python and Julia documentation.
```

The cited works are listed in [Additional material](additional_material.md).
