# PC-7045 · Beyond-LDA Exchange Residual at Large $Z$ — Analytic Airy-Gas Theorems, Boundary-Flux Non-Invariance & Closed-Shell Bohr Audit

Self-contained **partial result** for Physics Commons problem [`PC-7045`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-007045) (`PC-007045`, *Analytic large-$Z$ coefficients of the beyond-LDA exchange residual in neutral atoms*).

> **Honest scope:** The interacting neutral-atom beyond-LDA coefficients $\Delta B_X$ (conjectured $\frac{1}{4\pi^2}$) and $\Delta C_X$, as well as a proof of the closed-shell Bohr-atom exact exchange coefficient $\bar B_o \stackrel{?}{=} \frac{7}{27\pi^2}$, remain **open**. This submission is strictly distinct from `PC-6156` (`#5260`), `#2865`, and `#5020` (`PC-90653`).

## Key Results (`proof.md`)

- **Theorem 1 (First-Principles Proof of $B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2}$):** Derives the inner-core Wigner–Kirkwood factor $-\frac{1}{64Zr}$ ($B_o^{\mathrm{LDA,in}} = -\frac{1}{18\pi^2}$) and proves via the exact 3D Airy-gas density ODE $P^{(5)} - 4zP''' - 2P'' = 0$ ($c_1/c_0 = -\frac{1}{32}$, $\dots$, $c_4/c_0 = \frac{8083075}{8388608}$) and exact oscillation cancellation ($\langle(n_{\mathrm{Ai}}/n_{\mathrm{TF}})^{4/3}-1\rangle = -\frac{1}{24y^3}+O(y^{-6})$) that $B_o^{\mathrm{LDA,out}} = -\frac{1}{54\pi^2} = \frac{1}{3}B_o^{\mathrm{LDA,in}}$, summing to $B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2} \in [-0.007505272863, -0.007505272862]$ (80-dps `arb`).
- **Theorem 2 (Exact 3D Airy-Gas Double-IBP Wigner Exchange Asymptotic):** Proves $e_X^{\mathrm{Ai,W}}(x) = -\frac{1}{8\pi^3}J(-2x)$ with $C^1$ kernel $F(a,b) = \sqrt{ab}(a+b)-\frac{1}{2}(a-b)^2\ln\left|\frac{\sqrt{a}+\sqrt{b}}{\sqrt{a}-\sqrt{b}}\right|$, exact $O(w^{-1})$ cancellation in $J_{\mathrm{poly}}(w)=2w^2+O(w^{-4})$, local $\mathrm{WK}_2$ term $-\frac{1}{2w}$, and non-local Airy-convolution Parseval term $-\frac{1}{4w}$, yielding $\bar B_{\mathrm{Airy}}^{\mathrm{W}} = -\frac{1}{12\pi^2}$ and $B_{\mathrm{Airy}}^{\mathrm{W}} = -\frac{7}{108\pi^2}$ (verified against real-space 1-RDM exchange to `5.71e-07` and $2\pi$-period averages in $\theta=\frac{2}{3}w^{3/2}$ to `<1e-3`; uniform remainder bound left explicitly open).
- **Theorem 3 (Slater–Wigner Boundary-Flux $Z\ln Z$ Theorem):** Proves that splitting $E_X$ across a matching sphere $r_0 \sim Z^{-1/3}$ ($k_F L \sim Z^{1/3}$) incurs an exact $\Phi_{\mathrm{sph}}(r_0) = -\frac{Z}{18\pi^2}\ln Z + O(Z)$ flux between Slater and Wigner gauges, shifting the 3D Airy-gas coefficients to $\bar B_{\mathrm{Airy}}^{\mathrm{S}} = -\frac{1}{36\pi^2}$ and $B_{\mathrm{Airy}}^{\mathrm{S}} = -\frac{1}{108\pi^2}$ — still opposite in sign to [ARCB22]'s heuristic $+\frac{1}{3}$ outer-edge conjecture ($+\frac{7}{108\pi^2}$ and $+\frac{1}{12\pi^2}$).
- **Theorem 4 & Full 6-Shard Audit:** Exact closed-shell scaling of $Z_N = \frac{1}{3}N(N+1)(2N+1)$, column-dependent $O(Z)$ shift criterion for $\Delta C_X$, and lossless audit of all 6 bundled production shards (`78` records, `13,497 B` raw → `4,950 B` gz). Exposes that `solve.py` computes the unscreened closed-shell Bohr atom with $O(s^{-2})$ quadrature bias (`-1.0042e-03` at $N=14, s=3584$); degree-3 Richardson extrapolation matches [ARCB22] Supp. Tables III & IV to `≤ 4.86e-09`.

## Reproduce Verification

```sh
sh verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint`. Runs deterministically in ~3 s, executes 12 fail-closed tamper tests plus hygiene/privacy scans, and matches `check_output.txt` byte-for-byte.
