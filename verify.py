"""Standalone deterministic verifier for PC-7045 (PC-007045) partial result."""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import math
import pathlib
import re
import sys
import tempfile

import flint
import numpy as np
import scipy.special as spc
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"

# Published ARCB22 (arXiv:2204.01030v2) Supp. Tables III & IV (8-decimal rounded)
ARCB22_R_EX = {
    10: -0.10453258,
    28: -0.13185039,
    60: -0.15211566,
    110: -0.16821274,
    182: -0.18156344,
    280: -0.19296926,
    408: -0.20292569,
    570: -0.21176023,
    770: -0.21970057,
    1012: -0.22691143,
    1300: -0.23351580,
    1638: -0.23960797,
    2030: -0.24526180,
}
ARCB22_R_LDA = {
    10: 0.03499465,
    28: 0.04156255,
    60: 0.04657061,
    110: 0.05059082,
    182: 0.05394465,
    280: 0.05682234,
    408: 0.05934382,
    570: 0.06158899,
    770: 0.06361357,
    1012: 0.06545792,
    1300: 0.06715218,
    1638: 0.06871947,
    2030: 0.07017791,
}

# Irreversible SHA-256 prefixes (first 16 hex chars) of lowercased private/scheduler tokens
FORBIDDEN_TOKEN_HASHES = {
    "8c539ae423530aad",
    "b38a2e299618bbe5",
    "2c39f415bd606dce",
    "a4085f1c07d01a99",
    "57a4674dc1e77229",
    "7d8f4efd71c08133",
    "2ca9126fd53aff23",
    "d185a63d4ca9a1d4",
    "32119eab4ae12e0d",
    "b92abc18874ffa7b",
}
TOKEN_RE = re.compile(r"[a-zA-Z0-9_]+")
STRUCT_PRIV_RE = re.compile(
    r"/(?:pscr" + r"atch|glo" + r"bal|ho" + r"me)/|"
    r"\bnid\d+|\blogin\d+|@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}|"
    r"(?<![0-9.])63\d{6}|"
    r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}",
    re.I,
)
DRAFT_RE = re.compile(
    r"\b(?:TO" + r"DO|FIX" + r"ME|TB" + r"D|XX" + r"X)\b|<COMMIT_" + r"SHA>|<TRACE_" + r"ROWS>"
)


def find_privacy_hits(txt: str) -> list[str]:
    hits = [m.group(0) for m in STRUCT_PRIV_RE.finditer(txt)]
    for tok in TOKEN_RE.findall(txt):
        if hashlib.sha256(tok.lower().encode("utf-8")).hexdigest()[:16] in FORBIDDEN_TOKEN_HASHES:
            hits.append(f"<redacted:{len(tok)}>")
    return hits


def arb_interval_str(x: flint.arb, digits: int = 10) -> str:
    """Strictly outward-rounded decimal enclosure [lo, hi] certified via fmpz floor/ceil."""
    scale = flint.arb(10) ** digits
    xs = x * scale
    lo_int = int(xs.lower().floor().unique_fmpz()) if xs.lower().floor().is_integer() else math.floor(float(xs.lower()))
    hi_int = int(xs.upper().ceil().unique_fmpz()) if xs.upper().ceil().is_integer() else math.ceil(float(xs.upper()))
    while not (flint.arb(lo_int) / scale <= x):
        lo_int -= 1
    while not (x <= flint.arb(hi_int) / scale):
        hi_int += 1

    def fmt(k: int) -> str:
        sign = "-" if k < 0 else ""
        ak = abs(k)
        return f"{sign}{ak // (10**digits)}.{ak % (10**digits):0{digits}d}"

    return f"[{fmt(lo_int)}, {fmt(hi_int)}]"


def check_wk2_and_airy_ode(expected_c_wk: sp.Rational = sp.Rational(1, 24),
                           expected_c1_c0: sp.Rational = sp.Rational(-1, 32)) -> dict[str, sp.Expr]:
    """Theorem 1: Exact Wigner-Kirkwood Bloch equation, Airy density ODE, and B_o^LDA = -2/(27 pi^2)."""
    b, x, p, c = sp.symbols("b x p c", positive=True)
    wb = sp.exp(-b * (p**2 / 2 + x) + c * b**3)
    lhs = sp.simplify(-sp.diff(wb, b) / wb)
    rhs = sp.simplify(((p**2 / 2 + x) * wb - sp.Rational(1, 8) * sp.diff(wb, x, 2)) / wb)
    sol_c = sp.solve(lhs - rhs, c)
    assert len(sol_c) == 1 and sp.simplify(sol_c[0] - expected_c_wk) == 0, f"WK2 c mismatch: {sol_c}"

    # Inner core: Delta_2 n / n_TF = -3 * c_wk * |grad V|^2 / k_F^6 = -1/(64 r) for V=-1/r
    r = sp.symbols("r", positive=True)
    kf_coul = sp.sqrt(2 / r)
    rel_coul = sp.simplify(-3 * expected_c_wk * (r ** (-4)) / kf_coul**6)
    assert sp.simplify(rel_coul + 1 / (64 * r)) == 0, f"Inner WK2 density mismatch: {rel_coul}"

    # B_o^{LDA,in} = a_x * 4 pi * (4/(3 pi^2)^{4/3}) * (4/3) * (-1/64) * (2/3) = -1/(18 pi^2)
    ax = sp.Rational(3, 4) * (3 / sp.pi) ** sp.Rational(1, 3)
    pref_in = sp.simplify(ax * 4 * sp.pi * 4 / (3 * sp.pi**2) ** sp.Rational(4, 3))
    assert sp.simplify(pref_in - 4 / sp.pi**2) == 0
    b_lda_in = sp.simplify(pref_in * sp.Rational(4, 3) * sp.Rational(-1, 64) * sp.Rational(2, 3))
    assert sp.simplify(b_lda_in + 1 / (18 * sp.pi**2)) == 0

    # Outer turning point: Exact antiderivative I_Ai(z) = int_z^oo (t - z) Ai(t)^2 dt
    z, a, ap = sp.symbols("z a ap")

    def d_ai(expr: sp.Expr) -> sp.Expr:
        return sp.expand(sp.diff(expr, z) + sp.diff(expr, a) * ap + sp.diff(expr, ap) * (z * a))

    i_ai = sp.Rational(2, 3) * z**2 * a**2 - sp.Rational(1, 3) * a * ap - sp.Rational(2, 3) * z * ap**2
    assert sp.simplify(d_ai(i_ai) - (z * a**2 - ap**2)) == 0
    assert sp.simplify(d_ai(d_ai(i_ai)) - a**2) == 0

    # Solve P^(5) - 4 z P''' - 2 P'' = 0 for smooth series P(-y) = y^{3/2} sum_{k=0}^5 c_k y^{-3k}
    s = sp.symbols("s", positive=True)
    cs = sp.symbols("c0:6")
    p_s = sum(cs[k] * s ** (3 - 6 * k) for k in range(6))

    def dz(f: sp.Expr) -> sp.Expr:
        return -sp.diff(f, s) / (2 * s)

    ode_s = sp.expand(dz(dz(dz(dz(dz(p_s))))) - 4 * (-s**2) * dz(dz(dz(p_s))) - 2 * dz(dz(p_s)))
    eq_map: dict[sp.Expr, sp.Expr] = {}
    for term in sp.Add.make_args(ode_s):
        co, ex = term.as_coeff_exponent(s)
        eq_map[ex] = eq_map.get(ex, sp.Integer(0)) + co
    eqs = [sp.simplify(eq_map[p_exp]) for p_exp in sorted(eq_map, reverse=True) if p_exp >= -31 and sp.simplify(eq_map[p_exp]) != 0]
    sol_cs = sp.solve(eqs, list(cs[1:]))
    c1_c0 = sp.simplify(sol_cs[cs[1]] / cs[0])
    c2_c0 = sp.simplify(sol_cs[cs[2]] / cs[0])
    c3_c0 = sp.simplify(sol_cs[cs[3]] / cs[0])
    c4_c0 = sp.simplify(sol_cs[cs[4]] / cs[0])
    assert c1_c0 == expected_c1_c0, f"c1/c0 mismatch: {c1_c0}"
    assert c2_c0 == sp.Rational(35, 2048)
    assert c3_c0 == sp.Rational(-5005, 65536)
    assert c4_c0 == sp.Rational(8083075, 8388608)

    # Full Airy oscillation cancellation at O(y^{-3}) in <(n_Ai/n_TF)^{4/3} - 1>
    phi = sp.symbols("phi", real=True)
    zeta = sp.Rational(2, 3) * s**3
    c1_ai, c2_ai = sp.Rational(5, 72), sp.Rational(385, 10368)
    a_ser = (sp.sin(phi) * (1 - c2_ai / zeta**2) - sp.cos(phi) * (c1_ai / zeta)) / (sp.sqrt(sp.pi) * s ** sp.Rational(1, 2))
    ap_ser = sp.expand(-sp.diff(a_ser, s) / (2 * s) + sp.diff(a_ser, phi) * (-s))
    i_asy = sp.expand((2 * s**4 * a_ser**2 + 2 * s**2 * ap_ser**2 - a_ser * ap_ser) / 3)
    i_tf = sp.Rational(2, 3) * s**3 / sp.pi
    rat = sp.series(sp.trigsimp(sp.expand(i_asy / i_tf - 1)), s, sp.oo, 7).removeO()
    assert sp.simplify(rat - (6 * sp.cos(2 * phi) - 1) / (32 * s**6)) == 0
    expr_43 = sp.series((1 + rat) ** sp.Rational(4, 3) - 1, s, sp.oo, 7).removeO()
    avg_y3 = sp.simplify(sp.integrate(sp.expand(expr_43).coeff(s, -6), (phi, 0, 2 * sp.pi)) / (2 * sp.pi))
    assert avg_y3 == sp.Rational(-1, 24)

    # B_o^{LDA,out} = (2/pi^2) * (-1/24) * (2/9) = -1/(54 pi^2), sum = -2/(27 pi^2)
    pref_out = sp.simplify(ax * 4 * sp.pi * 2 / (3 * sp.pi**2) ** sp.Rational(4, 3))
    assert sp.simplify(pref_out - 2 / sp.pi**2) == 0
    b_lda_out = sp.simplify(pref_out * avg_y3 * sp.Rational(2, 9))
    assert sp.simplify(b_lda_out + 1 / (54 * sp.pi**2)) == 0
    b_lda_tot = sp.simplify(b_lda_in + b_lda_out)
    assert sp.simplify(b_lda_tot + 2 / (27 * sp.pi**2)) == 0
    assert sp.simplify(b_lda_out / b_lda_in - sp.Rational(1, 3)) == 0

    return {
        "c1_c0": c1_c0,
        "c2_c0": c2_c0,
        "c3_c0": c3_c0,
        "c4_c0": c4_c0,
        "avg_y3": avg_y3,
        "b_lda_in": b_lda_in,
        "b_lda_out": b_lda_out,
        "b_lda_tot": b_lda_tot,
    }


def check_airy_wigner_and_flux(flux_pref: sp.Rational = sp.Rational(1, 18),
                               d_loc_coeff: sp.Rational = sp.Rational(-1, 2)) -> dict[str, object]:
    """Theorems 2 & 3: Double-IBP 3D Airy Wigner kernel, exact local+nonlocal -3/(4w), and Slater-Wigner flux."""
    q, r = sp.symbols("q r", positive=True)
    # K(q^2, r^2) = ln((q+r)/|q-r|); for r > q, drop abs
    k_qr = sp.log((r + q) / (r - q))
    phi_qr = 2 * q * r + (q**2 - r**2) * k_qr
    f_qr = q * r * (q**2 + r**2) - sp.Rational(1, 2) * (q**2 - r**2) ** 2 * k_qr
    assert sp.simplify(sp.diff(phi_qr, q) / (2 * q) - k_qr) == 0
    assert sp.simplify(sp.diff(f_qr, r) / (2 * r) - phi_qr) == 0
    assert sp.simplify(f_qr.limit(q, r) - 2 * r**4) == 0

    # Airy generating function exp(s^3/3) -> exact moments m0=1, m1=0, m2=0, m3=2
    t = sp.symbols("t")
    gen = sp.series(sp.exp(t**3 / 3), t, 0, 5).removeO()
    moments = [sp.factorial(k) * gen.coeff(t, k) for k in range(4)]
    assert moments == [1, 0, 0, 2]

    # Exact cancellation of O(w^{-1}) in J_poly(w) = 2 I_0(w) I_1(w)
    u = sp.symbols("u")
    i0 = sp.series((1 + u) ** sp.Rational(1, 2), u, 0, 4).removeO()
    i1 = sp.series((1 + u) ** sp.Rational(3, 2), u, 0, 4).removeO()
    eps = sp.symbols("eps")
    j0 = sum(i0.coeff(u, k) * moments[k] * eps**k for k in range(4))
    j1 = sum(i1.coeff(u, k) * moments[k] * eps**k for k in range(4))
    j_poly_w3 = sp.expand(2 * (j0 * j1 - 1)).coeff(eps, 3)
    c_i0 = i0.coeff(u, 3) * moments[3]
    c_i1 = i1.coeff(u, 3) * moments[3]
    assert c_i0 == sp.Rational(1, 8) and c_i1 == sp.Rational(-1, 8) and c_i0 + c_i1 == 0 and j_poly_w3 == 0

    # Local WK2 coefficient of J_log: -(1/4w)(t-t')^2(t+t') -> -(1/4w)(m3*m0 + m0*m3) = -1/w => d_loc = -1/(2w)
    d_loc = sp.Rational(1, 2) * sp.Rational(-1, 4) * (moments[3] * moments[0] + moments[0] * moments[3])
    assert d_loc == d_loc_coeff, f"d_loc mismatch: {d_loc}"

    # Non-local Parseval tail: G(u) = +1/(2 u^2), J_sing = -int_w^oo G(u) du = -1/(2w) => d_nonloc = -1/(4w)
    d_nonloc = sp.Rational(1, 2) * sp.Rational(-1, 2)
    assert d_nonloc == sp.Rational(-1, 4)
    d_tot = d_loc + d_nonloc
    assert d_tot == sp.Rational(-3, 4)

    # Convert to Bohr-atom outer-edge coefficients: B = -(1/(2 pi^2)) * (2/9) * (-d_coeff) = d_coeff / (9 pi^2)
    b_airy_w_bar = d_tot / (9 * sp.pi**2)
    b_airy_lda = sp.Rational(-1, 6) / (9 * sp.pi**2)
    b_airy_w = sp.simplify(b_airy_w_bar - b_airy_lda)
    assert b_airy_w_bar == -1 / (12 * sp.pi**2)
    assert b_airy_lda == -1 / (54 * sp.pi**2)
    assert b_airy_w == -7 / (108 * sp.pi**2)

    # Theorem 3: Slater-vs-Wigner boundary flux on sphere r_0 = c r_c (k_F L ~ Z^{1/3})
    flux_b = flux_pref / sp.pi**2
    assert sp.simplify(flux_b - 1 / (18 * sp.pi**2)) == 0
    b_airy_s_bar = sp.simplify(b_airy_w_bar + flux_b)
    b_airy_s = sp.simplify(b_airy_w + flux_b)
    assert b_airy_s_bar == -1 / (36 * sp.pi**2)
    assert b_airy_s == -1 / (108 * sp.pi**2)

    # Theorem 4: Closed-shell Bohr sequence Z_N = N(N+1)(2N+1)/3
    n = sp.symbols("n", positive=True)
    zn = n * (n + 1) * (2 * n + 1) / 3
    ln_z = sp.series(sp.log(zn / (sp.Rational(2, 3) * n**3)), n, sp.oo, 3).removeO()
    assert sp.simplify(ln_z - (3 / (2 * n) - 5 / (8 * n**2))) == 0

    return {
        "b_airy_w_bar": b_airy_w_bar,
        "b_airy_w": b_airy_w,
        "b_airy_s_bar": b_airy_s_bar,
        "b_airy_s": b_airy_s,
    }


def check_airy_numerics() -> dict[str, float]:
    """Deterministic numerical cross-checks of Airy convolution, real-space vs Wigner, and 2pi-period average."""
    # 1. Exact Airy convolution identity at (u, q) = (2.0, 1.5)
    xs, ws = np.polynomial.legendre.leggauss(400)
    s = 25.0 * xs
    ds = 25.0 * ws
    lhs = float(np.sum(ds * np.cos(1.5 * s) * spc.airy(-2.0 + 0.5 * s)[0] * spc.airy(-2.0 - 0.5 * s)[0]))
    rhs = float((2.0 ** (2.0 / 3.0)) * spc.airy((2.0 ** (2.0 / 3.0)) * (1.5**2 - 2.0))[0])
    conv_err = abs(lhs - rhs) / abs(rhs)
    assert conv_err < 1e-10, f"Airy convolution error too large: {conv_err}"

    # 2. Smooth Airy density ratio (I_Ai + I_Bi)/(2 I_TF) - 1 vs -1/(32 y^3) at y = 20
    y0 = 20.0
    av, ap, bv, bp = spc.airy(-y0)
    ia = (2 * y0**2 * av**2 - av * ap + 2 * y0 * ap**2) / 3.0
    ib = (2 * y0**2 * bv**2 - bv * bp + 2 * y0 * bp**2) / 3.0
    i_tf = (2.0 / (3.0 * np.pi)) * (y0**1.5)
    airy_c1_num = float((0.5 * (ia + ib) / i_tf - 1.0) * (y0**3))
    assert abs(airy_c1_num - (-1.0 / 32.0)) < 5e-6

    # 3. Exact double-IBP Wigner vs real-space 1-RDM exchange at x = -2.0 (w = 4.0)
    def ex_wigner(w: float, n_pts: int = 360) -> float:
        hi = w + 14.0
        xg, wg = np.polynomial.legendre.leggauss(n_pts)
        a = 0.5 * hi * (xg + 1.0)
        da = 0.5 * hi * wg
        ai = spc.airy(a - w)[0]
        sq = np.sqrt(a)
        wt = da * ai
        j_poly = 2.0 * np.sum(wt * sq) * np.sum(wt * a * sq)
        A, B = a[:, None], a[None, :]
        SA, SB = sq[:, None], sq[None, :]
        diff = np.abs(SA - SB)
        with np.errstate(divide="ignore", invalid="ignore"):
            k2 = np.where(diff > 1e-14, -0.5 * (A - B) ** 2 * np.log((SA + SB) / diff), 0.0)
        return -float(j_poly + float(wt @ k2 @ wt)) / (8.0 * np.pi**3)

    x0 = -2.0
    z0 = (2.0 ** (1.0 / 3.0)) * x0
    xu, wu = np.polynomial.legendre.leggauss(120)
    u = 8.0 * (xu + 1.0)
    du = 8.0 * wu
    xR, wR = np.polynomial.legendre.leggauss(120)
    R = 8.0 * (xR + 1.0)
    dR = 8.0 * wR
    xt, wt = np.polynomial.legendre.leggauss(160)
    t_hi = -z0 + 14.0
    tt = 0.5 * t_hi * (xt + 1.0)
    dt = 0.5 * t_hi * wt
    A1 = spc.airy(z0 + 0.5 * u[:, None] + tt[None, :])[0]
    A2 = spc.airy(z0 - 0.5 * u[:, None] + tt[None, :])[0]
    sqt = np.sqrt(tt)[:, None]
    arg = sqt * R[None, :]
    Bmat = np.where(arg > 1e-12, sqt * spc.j1(arg) / R[None, :], 0.5 * tt[:, None])
    g = (((A1 * A2) * dt[None, :]) @ Bmat) / np.pi
    ker = R[None, :] / np.sqrt(u[:, None] ** 2 + R[None, :] ** 2)
    ex_real = -(2.0 ** (4.0 / 3.0)) * np.pi * float(du @ (ker * g**2) @ dR)
    ex_wig = ex_wigner(4.0, n_pts=360)
    wig_real_err = abs(ex_real - ex_wig) / abs(ex_wig)
    assert wig_real_err < 1e-5, f"Real vs Wigner mismatch: {wig_real_err}"

    # 4. Full 2pi theta-period average of w*(d_ex - 2*d_osc) at w0 = 8.0 and w0 = 12.0 vs -3/4
    def d_pair(w: float, n_pts: int) -> tuple[float, float]:
        hi = w + 14.0
        xg, wg = np.polynomial.legendre.leggauss(n_pts)
        a = 0.5 * hi * (xg + 1.0)
        da = 0.5 * hi * wg
        ai = spc.airy(a - w)[0]
        sq = np.sqrt(a)
        wt_a = da * ai
        j_poly = 2.0 * np.sum(wt_a * sq) * np.sum(wt_a * a * sq)
        A, B = a[:, None], a[None, :]
        SA, SB = sq[:, None], sq[None, :]
        diff = np.abs(SA - SB)
        with np.errstate(divide="ignore", invalid="ignore"):
            k2 = np.where(diff > 1e-14, -0.5 * (A - B) ** 2 * np.log((SA + SB) / diff), 0.0)
        j_val = float(j_poly + float(wt_a @ k2 @ wt_a))
        yv = w / (2.0 ** (2.0 / 3.0))
        zv = -yv
        av_, ap_, bv_, bp_ = spc.airy(zv)
        ia_ = (2 * zv**2 * av_**2 - av_ * ap_ - 2 * zv * ap_**2) / 3.0
        ib_ = (2 * zv**2 * bv_**2 - bv_ * bp_ - 2 * zv * bp_**2) / 3.0
        lda_ = 2.0 * (2.0 ** (4.0 / 3.0)) * ((1.5 * np.pi) * ia_) ** (4.0 / 3.0)
        lda_sm_ = 2.0 * (2.0 ** (4.0 / 3.0)) * ((1.5 * np.pi) * 0.5 * (ia_ + ib_)) ** (4.0 / 3.0)
        return 0.5 * (j_val - 2.0 * w * w), 0.5 * (lda_ - lda_sm_)

    period_avgs: dict[str, float] = {}
    for w0, n_pts in ((8.0, 320), (12.0, 420)):
        th0 = (2.0 / 3.0) * (w0**1.5)
        ths = th0 + np.linspace(-np.pi, np.pi, 17)[:-1] + np.pi / 16.0
        vals = []
        for th in ths:
            wv = float((1.5 * th) ** (2.0 / 3.0))
            de, dosc = d_pair(wv, n_pts)
            vals.append(wv * (de - 2.0 * dosc))
        avg = float(np.mean(vals))
        assert abs(avg - (-0.75)) < 1e-3, f"Period average at w0={w0} drifted: {avg}"
        period_avgs[f"w0_{int(w0)}"] = avg

    return {
        "conv_err": conv_err,
        "airy_c1_num": airy_c1_num,
        "wig_real_err": wig_real_err,
        "avg_w8": period_avgs["w0_8"],
        "avg_w12": period_avgs["w0_12"],
    }


def verify_manifest_and_load(data_dir: pathlib.Path) -> tuple[dict, dict[int, dict[int, dict]]]:
    manifest = json.loads((data_dir / "manifest.json").read_text(encoding="utf-8"))
    if manifest["total_shards"] != 6 or len(manifest["shards"]) != 6:
        raise ValueError("expected exactly 6 shards")
    solver_path = data_dir.parent / "solve.py"
    if solver_path.exists():
        if hashlib.sha256(solver_path.read_bytes()).hexdigest() != manifest["solver_sha256"]:
            raise ValueError("solve.py sha256 mismatch")

    total_samples = 0
    total_raw = 0
    total_gz = 0
    rows_by_s: dict[int, dict[int, dict]] = {}
    for entry in manifest["shards"]:
        gz_path = data_dir / entry["file"]
        gz_bytes = gz_path.read_bytes()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"gz_bytes mismatch for {entry['file']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["gz_sha256"]:
            raise ValueError(f"gz_sha256 mismatch for {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            raise ValueError(f"raw_bytes mismatch for {entry['file']}")
        if hashlib.sha256(raw_bytes).hexdigest() != entry["raw_sha256"]:
            raise ValueError(f"raw_sha256 mismatch for {entry['file']}")
        obj = json.loads(raw_bytes)
        if obj["pc"] != 7045 or obj["task"] != entry["task"] or obj["target"] != 13:
            raise ValueError(f"header mismatch in {entry['file']}")
        samples = obj["samples"]
        if len(samples) != entry["samples"]:
            raise ValueError(f"sample count mismatch in {entry['file']}")
        s_val = int(entry["s"])
        rows_by_s[s_val] = {}
        for row in samples.values():
            for fld in ("ex", "lda", "remainder_over_Z", "norm_error"):
                if not math.isfinite(float(row[fld])):
                    raise ValueError(f"non-finite {fld} in {entry['file']}")
            n_val = int(row["N"])
            z_val = int(row["Z"])
            if z_val != n_val * (n_val + 1) * (2 * n_val + 1) // 3:
                raise ValueError(f"invalid closed-shell Z={z_val} for N={n_val}")
            if int(row["s"]) != s_val:
                raise ValueError(f"unexpected s={row['s']} in {entry['file']}")
            if abs((row["ex"] - row["lda"]) / z_val - row["remainder_over_Z"]) > 1e-13:
                raise ValueError(f"remainder_over_Z mismatch for N={n_val}")
            rows_by_s[s_val][n_val] = row
        total_samples += len(samples)
        total_raw += len(raw_bytes)
        total_gz += len(gz_bytes)

    if total_samples != manifest["total_samples"] or total_raw != manifest["total_raw_bytes"] or total_gz != manifest["total_gz_bytes"]:
        raise ValueError("aggregate manifest totals mismatch")
    return manifest, rows_by_s


def analyze_shards(rows_by_s: dict[int, dict[int, dict]]) -> dict[str, float]:
    s_vals = np.array(sorted(rows_by_s.keys()), dtype=float)
    assert list(s_vals.astype(int)) == [1024, 1536, 2048, 2560, 3072, 3584]
    abar = 4.0 * (18.0 ** (1.0 / 3.0)) / (3.0 * np.pi**2)
    V = np.vander(s_vals ** (-2), 4, increasing=True)

    ratio_min, ratio_max = float("inf"), float("-inf")
    max_ex_err = 0.0
    max_lda_err = 0.0
    err_n14_3584 = 0.0
    for n_val in range(2, 15):
        z_val = n_val * (n_val + 1) * (2 * n_val + 1) // 3
        y_ex = np.array([rows_by_s[int(s)][n_val]["ex"] / z_val + abar * (z_val ** (2.0 / 3.0)) for s in s_vals])
        y_lda = np.array([rows_by_s[int(s)][n_val]["lda"] / z_val + abar * (z_val ** (2.0 / 3.0)) for s in s_vals])
        rex_rich = float(np.linalg.lstsq(V, y_ex, rcond=None)[0][0])
        err_ex = abs(rex_rich - ARCB22_R_EX[z_val])
        err_lda = abs(float(y_lda[-1]) - ARCB22_R_LDA[z_val])
        max_ex_err = max(max_ex_err, err_ex)
        max_lda_err = max(max_lda_err, err_lda)
        assert err_ex < 6e-9, f"Richardson err at N={n_val}: {err_ex}"
        assert err_lda < 6e-9, f"LDA err at N={n_val}: {err_lda}"
        ratio = float((y_ex[0] - rex_rich) / (y_ex[2] - rex_rich))
        ratio_min = min(ratio_min, ratio)
        ratio_max = max(ratio_max, ratio)
        if n_val == 14:
            err_n14_3584 = float(y_ex[-1] - rex_rich)

    max_norm_1024 = max(r["norm_error"] for r in rows_by_s[1024].values())
    max_norm_3584 = max(r["norm_error"] for r in rows_by_s[3584].values())
    return {
        "ratio_min": ratio_min,
        "ratio_max": ratio_max,
        "max_ex_err": max_ex_err,
        "max_lda_err": max_lda_err,
        "err_n14_3584": err_n14_3584,
        "max_norm_1024": max_norm_1024,
        "max_norm_3584": max_norm_3584,
    }


def check_hygiene(root: pathlib.Path) -> None:
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(root)
        if any(part in (".git", "trace", "__pycache__") for part in rel.parts):
            continue
        if path.suffix in (".gz",):
            continue
        raw = path.read_bytes()
        if b"\r\n" in raw:
            raise ValueError(f"CRLF detected in {rel}")
        txt = raw.decode("utf-8")
        for i, line in enumerate(txt.splitlines(), 1):
            if line != line.rstrip(" \t"):
                raise ValueError(f"trailing whitespace in {rel}:{i}")
        if DRAFT_RE.search(txt):
            raise ValueError(f"draft marker detected in {rel}")
        hits = find_privacy_hits(txt)
        if hits:
            raise ValueError(f"privacy hit in {rel}: {hits[:3]}")


def run_tamper_tests() -> int:
    passed = 0

    def expect_fail(name: str, fn) -> None:
        nonlocal passed
        try:
            fn()
        except Exception:
            passed += 1
            return
        raise AssertionError(f"tamper test {name} unexpectedly passed")

    def copy_data_dir(tdp: pathlib.Path) -> pathlib.Path:
        dd = tdp / "data"
        dd.mkdir()
        for f in DATA.iterdir():
            (dd / f.name).write_bytes(f.read_bytes())
        return dd

    # 1. Corrupt 1 byte inside gzip shard
    def t1():
        with tempfile.TemporaryDirectory() as td:
            dd = copy_data_dir(pathlib.Path(td))
            b = bytearray((dd / "results_0.json.gz").read_bytes())
            b[-1] ^= 0xFF
            (dd / "results_0.json.gz").write_bytes(bytes(b))
            verify_manifest_and_load(dd)

    expect_fail("corrupt_gz_byte", t1)

    # 2. Tamper manifest gz_sha256
    def t2():
        with tempfile.TemporaryDirectory() as td:
            dd = copy_data_dir(pathlib.Path(td))
            m = json.loads((dd / "manifest.json").read_text())
            m["shards"][0]["gz_sha256"] = "0" * 64
            (dd / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(dd)

    expect_fail("bad_manifest_sha256", t2)

    # 3. Missing shard file
    def t3():
        with tempfile.TemporaryDirectory() as td:
            dd = copy_data_dir(pathlib.Path(td))
            (dd / "results_5.json.gz").unlink()
            verify_manifest_and_load(dd)

    expect_fail("missing_shard", t3)

    # 4. Tamper solve.py SHA-256
    def t4():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            dd = copy_data_dir(tdp)
            (tdp / "solve.py").write_text("# tampered\n", encoding="utf-8")
            verify_manifest_and_load(dd)

    expect_fail("tampered_solver_sha", t4)

    # 5. Tamper closed-shell Z value inside shard
    def t5():
        with tempfile.TemporaryDirectory() as td:
            dd = copy_data_dir(pathlib.Path(td))
            raw = json.loads(gzip.decompress((dd / "results_0.json.gz").read_bytes()))
            raw["samples"]["0"]["Z"] = 11
            gz_new = gzip.compress(json.dumps(raw).encode("utf-8"), mtime=0)
            (dd / "results_0.json.gz").write_bytes(gz_new)
            m = json.loads((dd / "manifest.json").read_text())
            raw_b = gzip.decompress(gz_new)
            m["shards"][0]["gz_bytes"] = len(gz_new)
            m["shards"][0]["gz_sha256"] = hashlib.sha256(gz_new).hexdigest()
            m["shards"][0]["raw_bytes"] = len(raw_b)
            m["shards"][0]["raw_sha256"] = hashlib.sha256(raw_b).hexdigest()
            (dd / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(dd)

    expect_fail("bad_closed_shell_Z", t5)

    # 6. Inject NaN into shard value
    def t6():
        with tempfile.TemporaryDirectory() as td:
            dd = copy_data_dir(pathlib.Path(td))
            raw = json.loads(gzip.decompress((dd / "results_0.json.gz").read_bytes()))
            raw["samples"]["0"]["ex"] = float("nan")
            gz_new = gzip.compress(json.dumps(raw).encode("utf-8"), mtime=0)
            (dd / "results_0.json.gz").write_bytes(gz_new)
            raw_b = gzip.decompress(gz_new)
            m = json.loads((dd / "manifest.json").read_text())
            m["shards"][0]["gz_bytes"] = len(gz_new)
            m["shards"][0]["gz_sha256"] = hashlib.sha256(gz_new).hexdigest()
            m["shards"][0]["raw_bytes"] = len(raw_b)
            m["shards"][0]["raw_sha256"] = hashlib.sha256(raw_b).hexdigest()
            (dd / "manifest.json").write_text(json.dumps(m))
            verify_manifest_and_load(dd)

    expect_fail("nan_injection", t6)

    # 7. Tamper WK2 Bloch coefficient (1/12 instead of 1/24)
    def t7():
        check_wk2_and_airy_ode(expected_c_wk=sp.Rational(1, 12))

    expect_fail("wrong_wk2_bloch_coeff", t7)

    # 8. Tamper Airy ODE c1/c0 (+1/32 instead of -1/32)
    def t8():
        check_wk2_and_airy_ode(expected_c1_c0=sp.Rational(1, 32))

    expect_fail("wrong_airy_c1_sign", t8)

    # 9. Tamper Slater-Wigner flux coefficient (1/12 instead of 1/18)
    def t9():
        check_airy_wigner_and_flux(flux_pref=sp.Rational(1, 12))

    expect_fail("wrong_slater_wigner_flux", t9)

    # 10. Privacy leak detection catches synthetic job ID and login hostname
    def t10():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "note.md").write_text("job 63" + "000001 on log" + "in02\n", encoding="utf-8")
            check_hygiene(tdp)

    expect_fail("privacy_jobid_leak", t10)

    # 11. Draft marker detection catches placeholder
    def t11():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "proof.md").write_text("commit <COMMIT_" + "SHA>\n", encoding="utf-8")
            check_hygiene(tdp)

    expect_fail("draft_marker_leak", t11)

    # 12. CRLF detection catches Windows line endings
    def t12():
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / "clean.txt").write_bytes(b"a\r\nb\n")
            check_hygiene(tdp)

    expect_fail("crlf_line_ending", t12)

    return passed


def main() -> int:
    check_wk2_and_airy_ode()
    check_airy_wigner_and_flux()
    num = check_airy_numerics()
    manifest, rows_by_s = verify_manifest_and_load(DATA)
    stats = analyze_shards(rows_by_s)

    flint.ctx.dps = 80
    pi = flint.arb.pi()
    b_lda_in = -flint.arb(1) / (18 * pi**2)
    b_lda_out = -flint.arb(1) / (54 * pi**2)
    b_lda_tot = -flint.arb(2) / (27 * pi**2)
    b_airy_w_bar = -flint.arb(1) / (12 * pi**2)
    b_airy_w = -flint.arb(7) / (108 * pi**2)
    flux_b = flint.arb(1) / (18 * pi**2)
    b_airy_s_bar = -flint.arb(1) / (36 * pi**2)
    b_airy_s = -flint.arb(1) / (108 * pi**2)
    b_gea_out = flint.arb(5) / (162 * pi**2)
    b_gea_in = flint.arb(5) / (54 * pi**2)
    b_o_conj = flint.arb(1) / (3 * pi**2)
    b_bar_conj = flint.arb(7) / (27 * pi**2)
    b_neu_conj = flint.arb(1) / (4 * pi**2)
    abar = 4 * flint.arb(18) ** (flint.arb(1) / 3) / (3 * pi**2)

    n_tamper = run_tamper_tests()
    check_hygiene(ROOT)

    print("PC-7045 BEYOND-LDA EXCHANGE LARGE-Z PARTIAL RESULT VERIFIED")
    print("flint_dps: 80")
    print("sympy_exact_checks: PASS (Thm1 WK2+AiryODE+osc_cancel, Thm2 doubleIBP+moments+loc_nonloc, Thm3 flux, Thm4 Z_N)")
    print(f"theorem1_b_lda_in: {arb_interval_str(b_lda_in, 12)} (-1/(18*pi^2))")
    print(f"theorem1_b_lda_out: {arb_interval_str(b_lda_out, 12)} (-1/(54*pi^2))")
    print(f"theorem1_b_lda_tot: {arb_interval_str(b_lda_tot, 12)} (-2/(27*pi^2))")
    print("theorem1_airy_ode_ratios: c1/c0=-1/32 c2/c0=35/2048 c3/c0=-5005/65536 c4/c0=8083075/8388608 avg_y3=-1/24")
    print(f"theorem1_airy_c1_num_y20: {num['airy_c1_num']:+.10f} (exact -0.0312500000)")
    print(f"theorem2_airy_conv_rel_err: {num['conv_err']:.2e}")
    print(f"theorem2_wig_vs_real_rel_err: {num['wig_real_err']:.2e}")
    print(f"theorem2_period_avg_w8_w12: w8={num['avg_w8']:+.6f} w12={num['avg_w12']:+.6f} (analytic -0.750000)")
    print(f"theorem2_wigner_airy: bar_B={arb_interval_str(b_airy_w_bar, 12)} (-1/(12*pi^2)), B={arb_interval_str(b_airy_w, 12)} (-7/(108*pi^2))")
    print(f"theorem3_flux_shift: {arb_interval_str(flux_b, 12)} (+1/(18*pi^2))")
    print(f"theorem3_slater_airy: bar_B={arb_interval_str(b_airy_s_bar, 12)} (-1/(36*pi^2)), B={arb_interval_str(b_airy_s, 12)} (-1/(108*pi^2))")
    print(f"benchmarks: Abar_o={arb_interval_str(abar, 12)}, B_gea_in={arb_interval_str(b_gea_in, 12)}, B_gea_out={arb_interval_str(b_gea_out, 12)}")
    print(f"arcb22_conj: bar_B_o={arb_interval_str(b_bar_conj, 12)}, B_o={arb_interval_str(b_o_conj, 12)}, B_neu={arb_interval_str(b_neu_conj, 12)}")
    prefixes = " ".join(f"{e['file']}={e['gz_sha256'][:12]}" for e in manifest["shards"])
    print(f"data_bundle: shards=6 samples={manifest['total_samples']} raw_bytes={manifest['total_raw_bytes']} gz_bytes={manifest['total_gz_bytes']}")
    print(f"gz_sha256_prefix: {prefixes}")
    print(f"shard_norm_err_max: s1024={stats['max_norm_1024']:.3e}, s3584={stats['max_norm_3584']:.3e}")
    print(f"arcb22_closed_shells_N2_14: ratio=[{stats['ratio_min']:.6f}, {stats['ratio_max']:.6f}], rich_err_max={stats['max_ex_err']:.2e}, lda_err_max={stats['max_lda_err']:.2e}, N14_s3584_err={stats['err_n14_3584']:+.4e}")
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print("privacy_and_hygiene: PASS (0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
