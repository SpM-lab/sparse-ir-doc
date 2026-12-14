#!/usr/bin/env python3
"""Reproducible size and accuracy comparison for IR, DLR, and MiniPole.

Generates the error-versus-size comparison figure and prints the full benchmark
report (sizes, fit nodes, contour/evaluation domains, error denominators, and
achieved relative L_infinity errors in both imaginary time tau and Matsubara
frequency i*nu) for one shared fermionic test Green's function.

Exact command line (pinned via uv.lock):
    uv run --frozen python scripts/compare_sizes.py

To verify that the locked environment and benchmark numbers still match the
committed scripts/compare_sizes.json without modifying tracked files:
    uv run --frozen python scripts/compare_sizes.py --check

To run without modifying tracked files (e.g., on a scratch copy):
    uv run --frozen python scripts/compare_sizes.py --output-fig /tmp/error_vs_size.png --output-json /tmp/compare_sizes.json
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import pathlib
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# pydlr 1.0.1 has unescaped backslashes in docstrings (SyntaxWarning on Python 3.12+).
with warnings.catch_warnings():
    warnings.simplefilter("ignore", SyntaxWarning)
    import pydlr

import sparse_ir
# mini-pole 0.7 imports kneed at runtime without declaring it in wheel metadata;
# kneed is therefore pinned explicitly in pyproject.toml / uv.lock.
from mini_pole import MiniPole, MiniPoleDLR


# ---------------------------------------------------------------------------
# Shared test problem parameters
# ---------------------------------------------------------------------------
SEED = 42
N_POLES = 400
BETA = 1000.0
WMAX = 1.0
POLE_BOUND = 0.95  # poles sampled in [-0.95 * wmax, 0.95 * wmax]

N_TAU_EVAL = 2001  # uniform grid in [0, beta]
M_EVAL_LIN = 200   # dense positive Matsubara indices m = 0..199
M_EVAL_MAX = 10000 # upper positive Matsubara index (n = 2*m + 1 = 20001)
M_EVAL_LOG = 300   # log-spaced samples in [200, 10000]

# Tolerances swept for each method
BASIS_EPS_LIST = [
    1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8,
    1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14,
]
MINIPOLE_ERR_LIST = [
    1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12,
]
MINIPOLE_DLR_ERR_LIST = [
    1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14,
]

# MiniPole contour / input parameters
MINIPOLE_NW = 1000        # m = 0..999 (n = 1..1999)
MINIPOLE_DLR_N0 = 0
MINIPOLE_DLR_NMAX = 1000  # contour [i*nu_0, i*nu_1000]
MINIPOLE_DLR_KMAX = 200


def make_test_spectrum(
    seed: int = SEED,
    n_poles: int = N_POLES,
    wmax: float = WMAX,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (pole_w, pole_c) for the shared random-pole fermionic spectrum."""
    rng = np.random.default_rng(seed)
    pole_w = rng.uniform(-POLE_BOUND * wmax, POLE_BOUND * wmax, size=n_poles)
    pole_c = rng.exponential(scale=1.0, size=n_poles)
    pole_c /= np.sum(pole_c)
    return pole_w, pole_c


def eval_gtau_exact(
    tau: np.ndarray,
    pole_w: np.ndarray,
    pole_c: np.ndarray,
    beta: float,
) -> np.ndarray:
    """Evaluate G(tau) = -sum_k c_k K^L(tau, w_k) without exp overflow."""
    tau = np.asarray(tau, dtype=np.float64)
    out = np.zeros_like(tau)
    pos = pole_w >= 0.0
    w_p, c_p = pole_w[pos], pole_c[pos]
    w_m, c_m = pole_w[~pos], pole_c[~pos]
    if w_p.size:
        out -= (
            np.exp(-tau[:, None] * w_p[None, :])
            / (1.0 + np.exp(-beta * w_p[None, :]))
        ) @ c_p
    if w_m.size:
        out -= (
            np.exp((beta - tau[:, None]) * w_m[None, :])
            / (1.0 + np.exp(beta * w_m[None, :]))
        ) @ c_m
    return out


def eval_giv_exact(
    n_odd: np.ndarray,
    pole_w: np.ndarray,
    pole_c: np.ndarray,
    beta: float,
) -> np.ndarray:
    """Evaluate G(i*nu_n) = sum_k c_k / (i*nu_n - w_k), nu_n = n_odd * pi / beta."""
    iv = 1j * (np.asarray(n_odd, dtype=np.float64) * np.pi / beta)
    return np.sum(pole_c[None, :] / (iv[:, None] - pole_w[None, :]), axis=1)


def make_eval_grids(beta: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (tau_eval, n_pos, n_eval) where n_eval = [-n_pos[::-1], n_pos]."""
    tau_eval = np.linspace(0.0, beta, N_TAU_EVAL)
    m_max = min(M_EVAL_MAX, int(10 * beta))
    m_lin = min(M_EVAL_LIN, m_max)
    m_pos = np.unique(
        np.concatenate(
            [
                np.arange(0, m_lin, dtype=np.int64),
                np.geomspace(m_lin, m_max, M_EVAL_LOG).astype(np.int64),
            ]
        )
    )
    n_pos = 2 * m_pos + 1
    n_eval = np.concatenate([-n_pos[::-1], n_pos])
    return tau_eval, n_pos, n_eval


def eval_minipole_on_grids(
    pole_weight: np.ndarray,
    pole_location: np.ndarray,
    *,
    beta: float,
    n_pos: np.ndarray,
    gtau_ref: np.ndarray,
    giv_ref: np.ndarray,
    gtau_norm: float,
    giv_norm: float,
    u_tau_ref: np.ndarray,
    smpl_ref: sparse_ir.MatsubaraSampling,
    m_contour_max: int,
) -> dict[str, float | int]:
    """Evaluate a MiniPole / MiniPoleDLR pole sum on both tau and i*nu grids.

    Uses Hermitian mirroring G(-i*nu) = G(i*nu)^* on the negative Matsubara axis,
    and reconstructs G(tau) via the high-precision reference IR basis
    (eps=1e-15), i.e. the 'return through the IR' route described in the text.
    """
    A = np.atleast_1d(np.squeeze(pole_weight))
    xi = np.atleast_1d(np.squeeze(pole_location))
    M = int(xi.size)

    iv_pos = 1j * (n_pos.astype(np.float64) * np.pi / beta)
    giv_pos = np.sum(A[None, :] / (iv_pos[:, None] - xi[None, :]), axis=1)
    giv_all = np.concatenate([np.conj(giv_pos[::-1]), giv_pos])
    err_iv = float(np.max(np.abs(giv_all - giv_ref)) / giv_norm)

    # Error restricted to the positive Matsubara contour domain m <= m_contour_max
    m_pos = (n_pos - 1) // 2
    cnt_mask = m_pos <= m_contour_max
    giv_pos_ref = giv_ref[n_pos.size:]
    err_iv_contour = float(
        np.max(np.abs(giv_pos[cnt_mask] - giv_pos_ref[cnt_mask])) / giv_norm
    )

    # Reconstruct G(tau) via reference IR basis from Matsubara values
    n_ref = smpl_ref.sampling_points
    pos_mask = n_ref > 0
    giv_nodes = np.empty(n_ref.size, dtype=np.complex128)
    iv_p = 1j * (n_ref[pos_mask].astype(np.float64) * np.pi / beta)
    giv_nodes[pos_mask] = np.sum(A[None, :] / (iv_p[:, None] - xi[None, :]), axis=1)
    iv_m = 1j * (-n_ref[~pos_mask].astype(np.float64) * np.pi / beta)
    giv_nodes[~pos_mask] = np.conj(
        np.sum(A[None, :] / (iv_m[:, None] - xi[None, :]), axis=1)
    )
    gl_mp = smpl_ref.fit(giv_nodes)
    gtau_mp = (u_tau_ref.T @ gl_mp).real
    err_tau = float(np.max(np.abs(gtau_mp - gtau_ref)) / gtau_norm)

    return {
        "size": M,
        "err_tau": err_tau,
        "err_iv": err_iv,
        "err_iv_contour": err_iv_contour,
    }


def run_main_benchmark() -> dict:
    """Run the shared-test-function benchmark at beta=1000, wmax=1."""
    beta = BETA
    wmax = WMAX
    lam = beta * wmax
    pole_w, pole_c = make_test_spectrum(SEED, N_POLES, wmax)
    tau_eval, n_pos, n_eval = make_eval_grids(beta)
    iv_eval = 1j * (n_eval.astype(np.float64) * np.pi / beta)

    gtau_ref = eval_gtau_exact(tau_eval, pole_w, pole_c, beta)
    giv_ref = eval_giv_exact(n_eval, pole_w, pole_c, beta)
    gtau_norm = float(np.max(np.abs(gtau_ref)))
    giv_norm = float(np.max(np.abs(giv_ref)))

    # Compute SVE once at Lambda=beta*wmax and reuse across all eps values
    sve_main = sparse_ir.compute_sve(sparse_ir.LogisticKernel(lam), eps=1e-15)

    # Reference IR basis (eps=1e-15) for MiniPole G(tau) reconstruction and cached evaluation
    basis_ref = sparse_ir.FiniteTempBasis(
        "F", beta=beta, wmax=wmax, eps=1e-15, sve_result=sve_main
    )
    smpl_ref = sparse_ir.MatsubaraSampling(basis_ref)
    u_tau_ref = basis_ref.u(tau_eval)
    uhat_iv_ref = basis_ref.uhat(n_eval)

    # 1. IR (sparse-ir, tau-fit and iv-fit) + IR-derived DLR (sparse-ir)
    ir_tau_rows = []
    ir_iv_rows = []
    ir_dlr_rows = []
    for eps in BASIS_EPS_LIST:
        basis = sparse_ir.FiniteTempBasis(
            "F", beta=beta, wmax=wmax, eps=eps, sve_result=sve_main
        )
        L = int(basis.size)
        u_tau = u_tau_ref[:L]
        uhat_iv = uhat_iv_ref[:L]

        smpl_tau = sparse_ir.TauSampling(basis)
        gl_tau = smpl_tau.fit(eval_gtau_exact(smpl_tau.sampling_points, pole_w, pole_c, beta))
        et = float(np.max(np.abs(u_tau.T @ gl_tau - gtau_ref)) / gtau_norm)
        ei = float(np.max(np.abs(uhat_iv.T @ gl_tau - giv_ref)) / giv_norm)
        ir_tau_rows.append({
            "eps": eps,
            "size": L,
            "n_fit_nodes": int(smpl_tau.sampling_points.size),
            "err_tau": et,
            "err_iv": ei,
        })

        smpl_iv = sparse_ir.MatsubaraSampling(basis)
        gl_iv = smpl_iv.fit(eval_giv_exact(smpl_iv.sampling_points, pole_w, pole_c, beta))
        et_m = float(np.max(np.abs(u_tau.T @ gl_iv - gtau_ref)) / gtau_norm)
        ei_m = float(np.max(np.abs(uhat_iv.T @ gl_iv - giv_ref)) / giv_norm)
        ir_iv_rows.append({
            "eps": eps,
            "size": L,
            "n_fit_nodes": int(smpl_iv.sampling_points.size),
            "err_tau": et_m,
            "err_iv": ei_m,
        })

        dlr_ir = sparse_ir.DiscreteLehmannRepresentation(basis)
        g_dlr_ir = dlr_ir.from_IR(gl_tau)
        et_d = float(np.max(np.abs(dlr_ir.u(tau_eval).T @ g_dlr_ir - gtau_ref)) / gtau_norm)
        ei_d = float(np.max(np.abs(dlr_ir.uhat(n_eval).T @ g_dlr_ir - giv_ref)) / giv_norm)
        ir_dlr_rows.append({
            "eps": eps,
            "size": int(dlr_ir.size),
            "n_fit_nodes": int(smpl_tau.sampling_points.size),
            "err_tau": et_d,
            "err_iv": ei_d,
        })

    # 2. ID-based DLR (pydlr / libdlr, tau-fit and iv-fit)
    pydlr_tau_rows = []
    pydlr_iv_rows = []
    for eps in BASIS_EPS_LIST:
        d = pydlr.dlr(lamb=lam, eps=eps, xi=-1)
        tau_nodes = d.get_tau(beta)
        g_dlr = d.dlr_from_tau(eval_gtau_exact(tau_nodes, pole_w, pole_c, beta))
        et = float(np.max(np.abs(d.eval_dlr_tau(g_dlr, tau_eval, beta) - gtau_ref)) / gtau_norm)
        ei = float(np.max(np.abs(d.eval_dlr_freq(g_dlr, iv_eval, beta, xi=-1) - giv_ref)) / giv_norm)
        pydlr_tau_rows.append({
            "eps": eps,
            "size": int(d.rank),
            "n_fit_nodes": int(tau_nodes.size),
            "err_tau": et,
            "err_iv": ei,
        })

        iwn_nodes = d.get_matsubara_frequencies(beta)
        n_nodes = np.rint(iwn_nodes.imag * beta / np.pi).astype(np.int64)
        g_dlr_m = d.dlr_from_matsubara(eval_giv_exact(n_nodes, pole_w, pole_c, beta), beta, xi=-1)
        et_m = float(np.max(np.abs(d.eval_dlr_tau(g_dlr_m, tau_eval, beta) - gtau_ref)) / gtau_norm)
        ei_m = float(np.max(np.abs(d.eval_dlr_freq(g_dlr_m, iv_eval, beta, xi=-1) - giv_ref)) / giv_norm)
        pydlr_iv_rows.append({
            "eps": eps,
            "size": int(d.rank),
            "n_fit_nodes": int(n_nodes.size),
            "err_tau": et_m,
            "err_iv": ei_m,
        })

    # 3. MiniPole (direct ESPRIT on uniform positive Matsubara grid m = 0..999)
    n_mp_grid = 2 * np.arange(MINIPOLE_NW, dtype=np.int64) + 1
    w_mp_grid = n_mp_grid.astype(np.float64) * np.pi / beta
    g_mp_grid = eval_giv_exact(n_mp_grid, pole_w, pole_c, beta)

    minipole_rows = []
    for err in MINIPOLE_ERR_LIST:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mp = MiniPole(
                g_mp_grid,
                w_mp_grid,
                n0=0,
                err=err,
                err_type="abs",
                symmetry=False,
            )
        res = eval_minipole_on_grids(
            mp.pole_weight,
            mp.pole_location,
            beta=beta,
            n_pos=n_pos,
            gtau_ref=gtau_ref,
            giv_ref=giv_ref,
            gtau_norm=gtau_norm,
            giv_norm=giv_norm,
            u_tau_ref=u_tau_ref,
            smpl_ref=smpl_ref,
            m_contour_max=MINIPOLE_NW - 1,
        )
        res["tol"] = err
        minipole_rows.append(res)

    # 4. MiniPoleDLR (DLR-accelerated variant from pydlr eps=1e-14 poles)
    d14 = pydlr.dlr(lamb=lam, eps=1e-14, xi=-1)
    g_dlr14 = d14.dlr_from_tau(eval_gtau_exact(d14.get_tau(beta), pole_w, pole_c, beta))
    xl_dlr = d14.get_dlr_frequencies() / beta
    # pydlr defines G(i*nu) = -sum_k g_k / (i*nu - w_k); MiniPoleDLR uses +sum_k A_k / (i*nu - w_k)
    Al_dlr = -g_dlr14

    minipole_dlr_rows = []
    for err in MINIPOLE_DLR_ERR_LIST:
        mp_dlr = MiniPoleDLR(
            Al_dlr,
            xl_dlr,
            beta=beta,
            n0=MINIPOLE_DLR_N0,
            nmax=MINIPOLE_DLR_NMAX,
            err=err,
            err_type="abs",
            symmetry=False,
            k_max=MINIPOLE_DLR_KMAX,
        )
        res = eval_minipole_on_grids(
            mp_dlr.pole_weight,
            mp_dlr.pole_location,
            beta=beta,
            n_pos=n_pos,
            gtau_ref=gtau_ref,
            giv_ref=giv_ref,
            gtau_norm=gtau_norm,
            giv_norm=giv_norm,
            u_tau_ref=u_tau_ref,
            smpl_ref=smpl_ref,
            m_contour_max=MINIPOLE_DLR_NMAX,
        )
        res["tol"] = err
        minipole_dlr_rows.append(res)

    # 5. Multi-Lambda IR vs ID-DLR table on the same 400-pole spectrum
    multi_lambda_rows = []
    for lam_val in [1e2, 1e3, 1e4]:
        b_val = lam_val / wmax
        sve_val = (
            sve_main
            if lam_val == lam
            else sparse_ir.compute_sve(sparse_ir.LogisticKernel(lam_val), eps=1e-15)
        )
        t_ev, _, n_ev = make_eval_grids(b_val)
        iv_ev = 1j * (n_ev.astype(np.float64) * np.pi / b_val)
        gt_ref = eval_gtau_exact(t_ev, pole_w, pole_c, b_val)
        gi_ref = eval_giv_exact(n_ev, pole_w, pole_c, b_val)
        gt_norm = float(np.max(np.abs(gt_ref)))
        gi_norm = float(np.max(np.abs(gi_ref)))
        b_full = sparse_ir.FiniteTempBasis(
            "F", beta=b_val, wmax=wmax, eps=1e-14, sve_result=sve_val
        )
        u_t_full = b_full.u(t_ev)
        uhat_iv_full = b_full.uhat(n_ev)
        for eps in [1e-6, 1e-10, 1e-14]:
            basis = sparse_ir.FiniteTempBasis(
                "F", beta=b_val, wmax=wmax, eps=eps, sve_result=sve_val
            )
            L_val = int(basis.size)
            smpl = sparse_ir.TauSampling(basis)
            gl = smpl.fit(eval_gtau_exact(smpl.sampling_points, pole_w, pole_c, b_val))
            ir_et = float(np.max(np.abs(u_t_full[:L_val].T @ gl - gt_ref)) / gt_norm)
            ir_ei = float(np.max(np.abs(uhat_iv_full[:L_val].T @ gl - gi_ref)) / gi_norm)

            d = pydlr.dlr(lamb=lam_val, eps=eps, xi=-1)
            gd = d.dlr_from_tau(eval_gtau_exact(d.get_tau(b_val), pole_w, pole_c, b_val))
            dlr_et = float(np.max(np.abs(d.eval_dlr_tau(gd, t_ev, b_val) - gt_ref)) / gt_norm)
            dlr_ei = float(np.max(np.abs(d.eval_dlr_freq(gd, iv_ev, b_val, xi=-1) - gi_ref)) / gi_norm)

            multi_lambda_rows.append({
                "lambda": lam_val,
                "eps": eps,
                "ir_size": int(basis.size),
                "ir_err_tau": ir_et,
                "ir_err_iv": ir_ei,
                "pydlr_size": int(d.rank),
                "pydlr_err_tau": dlr_et,
                "pydlr_err_iv": dlr_ei,
            })

    versions = {
        pkg: importlib.metadata.version(pkg)
        for pkg in [
            "sparse-ir",
            "pylibsparseir",
            "pydlr",
            "mini-pole",
            "kneed",
            "numpy",
            "scipy",
            "matplotlib",
        ]
    }

    return {
        "command": "uv run --frozen python scripts/compare_sizes.py",
        "versions": versions,
        "parameters": {
            "statistics": "F",
            "seed": SEED,
            "n_poles": N_POLES,
            "pole_bound": POLE_BOUND,
            "beta": beta,
            "wmax": wmax,
            "lambda": lam,
            "n_tau_eval": N_TAU_EVAL,
            "n_iv_eval": int(n_eval.size),
            "iv_eval_max_odd_n": int(n_pos[-1]),
            "iv_eval_max_nu": float(n_pos[-1] * np.pi / beta),
            "gtau_inf_norm": gtau_norm,
            "giv_inf_norm": giv_norm,
            "minipole_ref_ir_eps": 1e-15,
            "minipole_ref_ir_size": int(basis_ref.size),
            "minipole_direct_nw": MINIPOLE_NW,
            "minipole_direct_contour_nu": [
                float(np.pi / beta),
                float((2 * (MINIPOLE_NW - 1) + 1) * np.pi / beta),
            ],
            "minipole_dlr_input_eps": 1e-14,
            "minipole_dlr_input_rank": int(d14.rank),
            "minipole_dlr_n0": MINIPOLE_DLR_N0,
            "minipole_dlr_nmax": MINIPOLE_DLR_NMAX,
            "minipole_dlr_kmax": MINIPOLE_DLR_KMAX,
            "minipole_dlr_contour_nu": [
                float((2 * MINIPOLE_DLR_N0 + 1) * np.pi / beta),
                float((2 * MINIPOLE_DLR_NMAX + 1) * np.pi / beta),
            ],
        },
        "ir_tau_fit": ir_tau_rows,
        "ir_iv_fit": ir_iv_rows,
        "ir_dlr_tau_fit": ir_dlr_rows,
        "pydlr_tau_fit": pydlr_tau_rows,
        "pydlr_iv_fit": pydlr_iv_rows,
        "minipole_direct": minipole_rows,
        "minipole_dlr": minipole_dlr_rows,
        "multi_lambda": multi_lambda_rows,
    }


def make_figure(data: dict, output_path: pathlib.Path) -> None:
    """Plot error versus representation size for IR, ID-DLR, MiniPole, and MiniPoleDLR."""
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 9.2,
        "xtick.labelsize": 9.8,
        "ytick.labelsize": 9.8,
    })

    fig, (ax_tau, ax_iv) = plt.subplots(
        1, 2, figsize=(10.4, 4.3), sharex=True, sharey=True
    )

    series = [
        (
            "IR (sparse-ir, $\\tau$-fit)",
            data["ir_tau_fit"],
            dict(color="#0072B2", linestyle="-", marker="o", markersize=5.5, linewidth=1.6, zorder=4),
        ),
        (
            "DLR (ID, pydlr, $\\tau$-fit)",
            data["pydlr_tau_fit"],
            dict(
                color="#E69F00",
                linestyle="--",
                marker="s",
                markersize=5.8,
                markerfacecolor="none",
                markeredgewidth=1.4,
                linewidth=1.5,
                zorder=3,
            ),
        ),
        (
            r"MiniPole (direct, $\mathrm{i}\nu$-fit)",
            data["minipole_direct"],
            dict(color="#009E73", linestyle="-.", marker="^", markersize=5.8, linewidth=1.5, zorder=5),
        ),
        (
            "MiniPoleDLR (DLR-accelerated)",
            data["minipole_dlr"],
            dict(color="#CC79A7", linestyle=":", marker="D", markersize=4.8, linewidth=1.5, zorder=4),
        ),
    ]

    for label, rows, style in series:
        sizes = [r["size"] for r in rows]
        err_tau = [r["err_tau"] for r in rows]
        err_iv = [r["err_iv"] for r in rows]
        ax_tau.semilogy(sizes, err_tau, label=label, **style)
        ax_iv.semilogy(sizes, err_iv, label=label, **style)

    ax_tau.set_title(r"(a) Imaginary time $\tau \in [0, \beta]$")
    ax_iv.set_title(r"(b) Matsubara frequency $\mathrm{i}\nu_n$")

    ax_tau.set_xlabel(r"Representation size ($L$, $r$, or $M$)")
    ax_iv.set_xlabel(r"Representation size ($L$, $r$, or $M$)")
    ax_tau.set_ylabel(
        r"Relative $L_\infty$ error ($\|G_\mathrm{approx} - G\|_\infty / \|G\|_\infty$)"
    )

    all_sizes = [r["size"] for _, rows, _ in series for r in rows]
    all_errs = [
        val
        for _, rows, _ in series
        for r in rows
        for val in (r["err_tau"], r["err_iv"])
        if val > 0.0
    ]
    x_max = max(all_sizes)
    x_pad = max(2, int(np.ceil(0.05 * x_max)))
    y_min = min(all_errs)
    y_max = max(all_errs)

    for ax in (ax_tau, ax_iv):
        ax.set_xlim(0, x_max + x_pad)
        ax.set_ylim(y_min / 3.5, y_max * 7.0)
        ax.grid(True, which="major", linestyle="-", linewidth=0.5, alpha=0.35)
        ax.grid(True, which="minor", linestyle=":", linewidth=0.4, alpha=0.2)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    handles, labels = ax_tau.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=2,
        frameon=True,
        framealpha=0.95,
        edgecolor="#cccccc",
        bbox_to_anchor=(0.52, 0.99),
    )

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.85))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def print_report(data: dict) -> None:
    """Print a complete human-readable report of parameters and achieved errors."""
    p = data["parameters"]
    v = data["versions"]
    print("=" * 78)
    print("Reproducible size and accuracy comparison: IR, ID-DLR, MiniPole, MiniPoleDLR")
    print("=" * 78)
    print(f"Command : {data['command']}")
    print(
        "Versions: "
        + ", ".join(f"{k}=={val}" for k, val in v.items())
    )
    print(
        f"Spectrum: Fermionic, {p['n_poles']} random real poles in "
        f"[{-p['pole_bound']*p['wmax']:.2f}, {p['pole_bound']*p['wmax']:.2f}], "
        f"Exp(1) positive weights normalized to sum=1, seed={p['seed']}"
    )
    print(f"Params  : beta={p['beta']}, wmax={p['wmax']}, Lambda={p['lambda']}")
    print(
        f"Eval tau: {p['n_tau_eval']} uniform points in [0, beta]; "
        f"||G(tau)||_inf = {p['gtau_inf_norm']:.6f}"
    )
    print(
        f"Eval iv : {p['n_iv_eval']} symmetric odd frequencies, "
        f"|n| <= {p['iv_eval_max_odd_n']} (|nu| <= {p['iv_eval_max_nu']:.2f}); "
        f"||G(iv)||_inf = {p['giv_inf_norm']:.6f}"
    )
    print(
        f"MiniPole direct contour : [i*nu_0, i*nu_{p['minipole_direct_nw']-1}] "
        f"(nu in [{p['minipole_direct_contour_nu'][0]:.5f}, "
        f"{p['minipole_direct_contour_nu'][1]:.2f}], {p['minipole_direct_nw']} uniform points)"
    )
    print(
        f"MiniPoleDLR contour     : [i*nu_{p['minipole_dlr_n0']}, i*nu_{p['minipole_dlr_nmax']}] "
        f"(nu in [{p['minipole_dlr_contour_nu'][0]:.5f}, "
        f"{p['minipole_dlr_contour_nu'][1]:.2f}], from pydlr eps={p['minipole_dlr_input_eps']:.0e} "
        f"r={p['minipole_dlr_input_rank']}, k_max={p['minipole_dlr_kmax']})"
    )
    print(
        f"MiniPole G(tau) route   : Hermitian mirror G(-iv)=G(iv)* -> ref IR "
        f"(eps={p['minipole_ref_ir_eps']:.0e}, L={p['minipole_ref_ir_size']})"
    )

    print("\n--- IR (sparse-ir, default TauSampling fit) ---")
    print(f"{'eps':>8s}  {'L':>4s}  {'err_tau':>11s}  {'err_iv':>11s}")
    for r in data["ir_tau_fit"]:
        print(f"{r['eps']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  {r['err_iv']:11.2e}")

    print("\n--- IR (sparse-ir, default MatsubaraSampling fit) ---")
    print(f"{'eps':>8s}  {'L':>4s}  {'err_tau':>11s}  {'err_iv':>11s}")
    for r in data["ir_iv_fit"]:
        print(f"{r['eps']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  {r['err_iv']:11.2e}")

    print("\n--- IR-derived DLR (sparse-ir DiscreteLehmannRepresentation, tau-fit) ---")
    print(f"{'eps':>8s}  {'L':>4s}  {'err_tau':>11s}  {'err_iv':>11s}")
    for r in data["ir_dlr_tau_fit"]:
        print(f"{r['eps']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  {r['err_iv']:11.2e}")

    print("\n--- ID-based DLR (pydlr / libdlr, ID tau-node fit) ---")
    print(f"{'eps':>8s}  {'r':>4s}  {'err_tau':>11s}  {'err_iv':>11s}")
    for r in data["pydlr_tau_fit"]:
        print(f"{r['eps']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  {r['err_iv']:11.2e}")

    print("\n--- ID-based DLR (pydlr / libdlr, ID Matsubara-node fit) ---")
    print(f"{'eps':>8s}  {'r':>4s}  {'err_tau':>11s}  {'err_iv':>11s}")
    for r in data["pydlr_iv_fit"]:
        print(f"{r['eps']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  {r['err_iv']:11.2e}")

    print("\n--- MiniPole (direct ESPRIT on m=0..999, symmetry=False) ---")
    print(f"{'tol':>8s}  {'M':>4s}  {'err_tau':>11s}  {'err_iv(all)':>11s}  {'err_iv(cnt)':>11s}")
    for r in data["minipole_direct"]:
        print(
            f"{r['tol']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  "
            f"{r['err_iv']:11.2e}  {r['err_iv_contour']:11.2e}"
        )

    print("\n--- MiniPoleDLR (DLR-accelerated from pydlr eps=1e-14, n0=0, nmax=1000) ---")
    print(f"{'tol':>8s}  {'M':>4s}  {'err_tau':>11s}  {'err_iv(all)':>11s}  {'err_iv(cnt)':>11s}")
    for r in data["minipole_dlr"]:
        print(
            f"{r['tol']:8.0e}  {r['size']:4d}  {r['err_tau']:11.2e}  "
            f"{r['err_iv']:11.2e}  {r['err_iv_contour']:11.2e}"
        )

    print("\n--- Multi-Lambda IR vs ID-DLR (tau-fit on the same 400-pole spectrum) ---")
    print(
        f"{'Lambda':>7s}  {'eps':>7s}  {'L(IR)':>5s}  {'IR err_tau':>10s}  {'IR err_iv':>10s}  "
        f"{'r(DLR)':>6s}  {'DLR err_tau':>11s}  {'DLR err_iv':>10s}"
    )
    for r in data["multi_lambda"]:
        print(
            f"{r['lambda']:7.0e}  {r['eps']:7.0e}  {r['ir_size']:5d}  "
            f"{r['ir_err_tau']:10.2e}  {r['ir_err_iv']:10.2e}  "
            f"{r['pydlr_size']:6d}  {r['pydlr_err_tau']:11.2e}  {r['pydlr_err_iv']:10.2e}"
        )


def check_against_json(data: dict, reference_path: pathlib.Path) -> list[str]:
    """Compare live benchmark output against a committed JSON snapshot."""
    if not reference_path.exists():
        return [f"reference JSON not found: {reference_path}"]
    ref = json.loads(reference_path.read_text())
    diffs: list[str] = []

    if data.get("versions") != ref.get("versions"):
        diffs.append(
            f"versions mismatch:\n  actual:   {data.get('versions')}\n  expected: {ref.get('versions')}"
        )

    def _compare(actual, expected, path: str) -> None:
        if type(actual) is not type(expected):
            if isinstance(actual, (int, float)) and isinstance(expected, (int, float)):
                if not np.isclose(actual, expected, rtol=1e-9, atol=1e-15):
                    diffs.append(f"{path}: {actual!r} != {expected!r}")
                return
            diffs.append(f"{path}: type {type(actual).__name__} != {type(expected).__name__}")
            return
        if isinstance(actual, dict):
            if set(actual.keys()) != set(expected.keys()):
                diffs.append(f"{path}: keys {sorted(actual.keys())} != {sorted(expected.keys())}")
                return
            for k in actual:
                _compare(actual[k], expected[k], f"{path}.{k}")
        elif isinstance(actual, list):
            if len(actual) != len(expected):
                diffs.append(f"{path}: len {len(actual)} != {len(expected)}")
                return
            for i, (a_item, e_item) in enumerate(zip(actual, expected)):
                _compare(a_item, e_item, f"{path}[{i}]")
        elif isinstance(actual, float):
            if not np.isclose(actual, expected, rtol=1e-9, atol=1e-15):
                diffs.append(f"{path}: {actual!r} != {expected!r}")
        elif actual != expected:
            diffs.append(f"{path}: {actual!r} != {expected!r}")

    for key in (
        "command",
        "parameters",
        "ir_tau_fit",
        "ir_iv_fit",
        "ir_dlr_tau_fit",
        "pydlr_tau_fit",
        "pydlr_iv_fit",
        "minipole_direct",
        "minipole_dlr",
        "multi_lambda",
    ):
        _compare(data.get(key), ref.get(key), key)

    return diffs


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-fig",
        type=pathlib.Path,
        default=repo_root / "src" / "figures" / "error_vs_size.png",
        help="Path to write the error-versus-size PNG figure.",
    )
    parser.add_argument(
        "--output-json",
        type=pathlib.Path,
        default=repo_root / "scripts" / "compare_sizes.json",
        help="Path to dump all numerical results as JSON.",
    )
    parser.add_argument(
        "--no-fig",
        action="store_true",
        help="Skip writing the PNG figure.",
    )
    parser.add_argument(
        "--no-json",
        action="store_true",
        help="Skip writing the JSON snapshot.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify versions and numbers against --output-json without writing files.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    data = run_main_benchmark()
    print_report(data)
    if args.check:
        diffs = check_against_json(data, args.output_json)
        if diffs:
            print(f"\nCHECK FAILED against {args.output_json}:", file=sys.stderr)
            for msg in diffs:
                print(f"  - {msg}", file=sys.stderr)
            return 1
        print(f"\nCHECK PASSED: versions and results match {args.output_json}")
        return 0
    if not args.no_fig:
        make_figure(data, args.output_fig)
        print(f"\nWrote figure to {args.output_fig}")
    if not args.no_json:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(json.dumps(data, indent=2) + "\n")
        print(f"Wrote JSON results to {args.output_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
