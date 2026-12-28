# Certified Proofs — PC-1494

**Problem:** [PC-1494 · Observable Kaluza–Klein states from compact extra dimensions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1494)

**Scope:** Strictly scoped **partial result**. Whether observable Kaluza–Klein (KK) excitations exist within the reach of current or planned experiments remains **open**. No KK state has been observed as of LHC Run 2 / early Run 3, PDG 2026 Sec. 84, or sub-millimeter torsion-balance experiments. Below we establish five self-contained analytical and 80-dps interval-certified theorems (`SymPy 1.14.0`, `python-flint 0.9.0`, `mpmath 1.4.1`) paired with an independent ISO C++17 cross-check (`cpp/kk_crosscheck.cpp`) and a dynamic primary-source audit (`data/audit_report.json`).

---

## Theorem 1 — Flat ADD & $S^1/\mathbb{Z}_2$ UED Reduction, Spin-2 Yukawa Factor, and Gravity/Collider Scale Bounds

1. **Circle ($S^1$) and orbifold ($S^1/\mathbb{Z}_2$) reduction.** For a complex 5D scalar with action
   $$S_5 = -\int d^4x\,dy\, M_5 \left(|\partial_\mu\phi|^2 + |\partial_y\phi|^2 + \lambda_5 |\phi|^4\right)$$
   on $y \sim y + 2\pi R$, expanding $\phi(x,y) = (2\pi R M_5)^{-1/2}\sum_{n\in\mathbb{Z}} e^{iny/R}\phi^{(n)}(x)$ yields orthonormal modes with masses $m_n = |n|/R$ and zero-mode quartic coupling $\lambda_4 = \lambda_5/(2\pi R M_5)$. On the orbifold $S^1/\mathbb{Z}_2$ ($y \in [0,\pi R]$), Neumann-even modes are $f_0(y) = (\pi R)^{-1/2}$ and $f_n(y) = \sqrt{2/(\pi R)}\cos(ny/R)$ ($n\ge 1$), both unit-normalized on $[0,\pi R]$; any boundary-localized fermion at $y=0$ therefore couples to the $n\ge 1$ KK gauge modes with enhancement factor $f_n(0)/f_0(0) = \sqrt{2}$ relative to the zero mode.

2. **Exact massive spin-2 static potential ratio and toroidal Yukawa coefficient.** In metric signature $(+,-,-,-)$ with static source $T^{\mu\nu} = \mathrm{diag}(M,0,0,0)$, the massless 4D de Donder graviton propagator numerator contracts to
   $$c_{\mathrm{massless}} = \frac{1}{2}(\eta_{00}\eta_{00} + \eta_{00}\eta_{00} - \eta_{00}\eta_{00}) = \frac{1}{2},$$
   whereas a massive spin-2 Fierz–Pauli KK graviton ($k=(0,\vec{q})$, $B_{00}=\eta_{00}=1$) contracts to
   $$c_{\mathrm{massive}} = \frac{1}{2}(B_{00}^2 + B_{00}^2) - \frac{1}{3}B_{00}^2 = \frac{2}{3}.$$
   Their ratio is $c_{\mathrm{massive}}/c_{\mathrm{massless}} = 4/3$. On a flat $\delta$-torus $T^\delta$ of equal radii $R$, the first nonzero momentum shell $|\vec{n}|=1$ contains $2\delta$ states, producing the universal leading Yukawa amplitude $\alpha_1(\delta) = 2\delta \cdot \frac{4}{3} = \frac{8\delta}{3}$; at $\delta=2$ this gives $\alpha_1(2) = 16/3$ exactly (matching PDG 2026 Eq. (84.12)). For $\delta=1$ the full image sum satisfies the exact identity
   $$1 + 2\sum_{n=1}^{\infty} e^{-nx} = \coth\!\left(\frac{x}{2}\right), \qquad x = \frac{r}{R}.$$
   For $\delta=2$, the full 2D lattice sum $\alpha_{\mathrm{exact}}(r/R) = \frac{4}{3}\sum_{\vec{n}\neq 0} e^{-|\vec{n}|r/R}$ exceeds the single-shell term $(16/3)e^{-r/R}$ at $r \lesssim R$ and approaches the 6D continuum power law $\frac{8\pi}{3}(R/r)^2$ as $r/R \to 0$.

3. **ADD Planck-mass convention conversion and black-hole horizon.** From $M_P^2 = (2\pi R)^\delta \bar{M}_D^{2+\delta} \equiv R^\delta M_D^{2+\delta}$, the exact scale ratio is $M_D/\bar{M}_D = (2\pi)^{\delta/(2+\delta)}$. In the PDG/Giddings–Thomas convention $R^\delta M_D^{2+\delta} = M_P^2$, the $(4+\delta)$-dimensional Schwarzschild radius
   $$R_S = \frac{1}{M_D}\left[\frac{2^\delta \pi^{(\delta-3)/2}}{\delta+2}\,\Gamma\!\left(\frac{\delta+3}{2}\right)\frac{M_{\mathrm{BH}}}{M_D}\right]^{1/(\delta+1)}$$
   reduces at $\delta=0$ to $R_S = M_{\mathrm{BH}}/(4\pi M_P^2) = 2 G_N M_{\mathrm{BH}}$, with Hawking temperature $T_H = (\delta+1)/(4\pi R_S)$ and entropy $S_{\mathrm{BH}} = \frac{\delta+1}{\delta+2} M_{\mathrm{BH}}/T_H$.

---

## Theorem 2 — Warped RS1 / Bulk-RS Spectrum, Exact Spin-2 Decay Widths, and Perturbative Window

1. **AdS$_5$ geometry and KK reduction.** For $ds^2 = e^{-2ky}\eta_{\mu\nu}dx^\mu dx^\nu + dy^2$ on $S^1/\mathbb{Z}_2$ ($y \in [0,\pi R]$), explicit Christoffel/Ricci evaluation in signature $(+,-,-,-,-)$ yields $R_5 = +20k^2$ (equivalently $-20k^2$ in $(-,+,+,+,+)$). Integrating the Einstein–Hilbert and gauge kinetic terms over $[0,\pi R]$ yields
   $$M_P^2 = \frac{M_5^3}{2k}\left(1 - e^{-2k\pi R}\right), \qquad \frac{1}{g_4^2} = \frac{\pi R}{g_5^2}.$$
   Requiring the AdS curvature to lie below the 5D NDA cutoff $\ell_5^{1/3} M_5$ with $\ell_5 = 24\pi^3$ implies $k^3 < \ell_5 (2k M_P^2)$, hence
   $$\frac{k}{M_P} < \sqrt{2\ell_5} = \sqrt{48\pi^3} \approx 38.578.$$

2. **Exact Bessel quantization and UV logarithmic shift.** In conformal coordinate $u = e^{k(y-\pi R)} \in [\epsilon, 1]$ with $\epsilon = e^{-k\pi R}$ and $x_n = m_n/(k e^{-k\pi R})$, the exact Neumann–Neumann boundary conditions yield
   $$J_\nu(x_n) Y_\nu(\epsilon x_n) - Y_\nu(x_n) J_\nu(\epsilon x_n) = 0,$$
   with $\nu = 1$ (spin-2 graviton), $\nu = 0$ (spin-1 bulk gauge boson), and $\nu = |c_f - 1/2|$ (bulk fermion with $(+,+)$ left-handed zero mode $f_0 \propto e^{(1/2 - c_f)ky}$). For the spin-2 graviton at $L = k\pi R = 35$, $\epsilon^2 \sim e^{-70}$ is negligible so $x_n^{(G)} \to j_{1,n}$ ($j_{1,1} \approx 3.831706$). For the spin-1 gauge boson, $Y_0(\epsilon x_n) \sim \frac{2}{\pi}\ln(\epsilon x_n/2)$ produces a non-negligible $O(1/L)$ shift above $j_{0,1} \approx 2.404826$:
   $$\delta x_1^{(A)} \simeq +\frac{\pi Y_0(j_{0,1})}{2 L J_1(j_{0,1})} \approx +0.044083,$$
   lifting $x_1^{(A)}(L=35)$ to $\approx 2.449894$ (shift $+0.045069$, compared to $3\pi/4 \approx 2.356194$ in PDG Eq. (84.20), a $-3.82\%$ underestimate; graviton $5\pi/4 \approx 3.926991$ overestimates $j_{1,1} \approx 3.831706$ by $+2.49\%$).

3. **From-scratch covariant spin-2 partial widths.** Using the rest-frame massive spin-2 polarization sum projector $P_{\mu\nu,\rho\sigma} = \frac{1}{2}(B_{\mu\rho}B_{\nu\sigma} + B_{\mu\sigma}B_{\nu\rho}) - \frac{1}{3}B_{\mu\nu}B_{\rho\sigma}$ and interaction $\mathcal{L} = -\Lambda_\pi^{-1} h^{\mu\nu} T_{\mu\nu}$ (with $r = m_X^2/m_G^2$, $\beta = \sqrt{1-4r}$, and bulk gauge suppression factor $d_g$ multiplying $F_{\mu\lambda}F_\nu{}^\lambda$), exact symbolic contraction gives:
   $$\Gamma(G \to HH) = \frac{m_G^3}{960\pi \Lambda_\pi^2}\,\beta^5, \qquad \Gamma(G \to \gamma\gamma) = \frac{m_G^3}{80\pi \Lambda_\pi^2}\,d_g^2,$$
   $$\Gamma(G \to f\bar{f}) = \frac{N_c m_G^3}{160\pi \Lambda_\pi^2}\left(1 + \frac{8}{3}r\right)\beta^3,$$
   $$\Gamma(G \to ZZ) = \frac{m_G^3}{960\pi \Lambda_\pi^2}\left(A_Z + d_g B_Z + d_g^2 C_Z\right)\beta, \qquad \Gamma(G \to WW) = 2\,\Gamma(G \to ZZ)\big|_{Z\to W},$$
   with exact polynomials
   $$A_i = 1 + 12r + 56r^2, \qquad B_i = 80r(1 - r), \qquad C_i = 12(1 - 3r + 6r^2).$$
   In RS1 ($d_g = 1$), $A_i + B_i + C_i = 13 + 56r + 48r^2$ and $\mathrm{BR}(\gamma\gamma)/\mathrm{BR}(e^+e^-) = 2$; summing over SM modes with LH Weyl neutrinos gives numerator $1 + 13 + 26 + 12 + 96 + 18 + 9 + 108 = 283$ in units of $m_G(\tilde{k} x_1)^2/(960\pi)$. In the Bulk-RS Goldstone limit ($d_g \to 0, r \to 0$), $\Gamma(WW):\Gamma(ZZ):\Gamma(HH) = 2:1:1$ exactly. These derivations certify typos in Oliveira `arXiv:1404.0102v4` Eq. (A.4a) ($56r$ printed instead of $56r^2$) and Eq. (A.5) ($1 - \frac{8}{3}r$ and $1/(80\pi)$ printed instead of $1 + \frac{8}{3}r$ and $N_c/(160\pi)$ for a Dirac fermion).

---

## Theorem 3 — Clockwork / Linear Dilaton Spectrum and Peak-Resolvability Boundary

1. **Discrete $N$-site Clockwork chain.** For potential $V = \frac{1}{2} m^2 \sum_{j=0}^{N-1}(\phi_j - q\phi_{j+1})^2$, the $(N+1)\times(N+1)$ tridiagonal mass-squared matrix $M^2/m^2$ has an exact massless zero mode $v_0^{(j)} = q^{-j}$ (verified symbolically for $N=2,3,4$; site suppression $q^{-N}$) and exact massive gear eigenvalues
   $$m_k^2 = m^2\left[q^2 + 1 - 2q\cos\!\left(\frac{k\pi}{N+1}\right)\right], \qquad k = 1, \dots, N.$$

2. **Continuum Linear Dilaton reduction.** In the conformal linear-dilaton metric $ds^2 = e^{4k|y|/3}(\eta_{\mu\nu}dx^\mu dx^\nu + dy^2)$ (`arXiv:1610.07962v1`), the graviton KK equation $-\partial_y(e^{2ky}\partial_y h_n) = m_n^2 e^{2ky} h_n$ transforms under $h_n(y) = e^{-ky} u_n(y)$ exactly into the flat Schrödinger equation $-u_n''(y) + k^2 u_n(y) = m_n^2 u_n(y)$, yielding the gapped tower $m_n = \sqrt{k^2 + n^2/R^2}$ with near-threshold spacing $\Delta m_n \simeq \frac{2n+1}{2kR^2}$ and asymptotic spacing $\lim_{n\to\infty}\Delta m_n = 1/R$.

3. **Gaussian peak-to-valley resolvability.** Convolving two equal-strength Gaussian peaks of width $\sigma_m$ separated by $\Delta m$ gives visibility $\mathcal{V} = (P-V)/(P+V)$ with
   $$P = 1 + e^{-\Delta m^2/(2\sigma_m^2)}, \qquad V = 2 e^{-\Delta m^2/(8\sigma_m^2)}.$$
   The exact inflection-point merge threshold is $\Delta m/\sigma_m = 2$; at FWHM separation $\Delta m/\sigma_m = 2\sqrt{2\ln 2}$, the modes are cleanly separated. Applying $(m_3 - m_2)/m_{\mathrm{mid}} = 2\sigma_{\mathrm{frac}}$ fixes the critical $kR$ separating a resolvable periodic diphoton/dielectron comb ($\sigma_{\mathrm{frac}} \approx 1\%$) from a merged continuum excess, and contrasts sharply with dijets ($\sigma_{\mathrm{frac}} \approx 5\%$).

---

## Theorem 4 — Collider Mass-Reach Scaling Law and EFT Unitarity Windows

For a narrow resonance produced via parton luminosity $\mathcal{L}(\tau) = C \tau^{-a}(1-\tau)^p$ ($\tau = M^2/s$), constant yield $L_{\mathrm{int}} (c^2/s) \mathcal{L}(\tau) = N_{\mathrm{crit}}$ implies the exact implicit elasticity relations
$$\left.\frac{\partial \ln M}{\partial \ln L_{\mathrm{int}}}\right|_{\sqrt{s}} = \frac{1}{2\!\left(a + \frac{p\tau}{1-\tau}\right)}, \qquad \left.\frac{\partial \ln M}{\partial \ln \sqrt{s}}\right|_{L_{\mathrm{int}}} = 1 - \frac{1}{a + \frac{p\tau}{1-\tau}}.$$
Thus at fixed $L_{\mathrm{int}}/s$, $M_{\mathrm{reach}} \propto \sqrt{s}$ exactly; whenever $L_{\mathrm{int}}$ grows slower than $s$, $M_{\mathrm{reach}}/\sqrt{s}$ necessarily decreases with $\sqrt{s}$. This analytically explains Snowmass 2021 Table 5 (`arXiv:2209.13128v2`, p. 49), where RS graviton $M_{5\sigma}/\sqrt{s}$ decreases from $0.250$ (HL-LHC, $14\,\mathrm{TeV}, 3\,\mathrm{ab}^{-1}$) to $0.162$ (Collider-in-the-Sea, $500\,\mathrm{TeV}, 100\,\mathrm{ab}^{-1}$), a $35.2\%$ drift driven by the $38\times$ drop in $L_{\mathrm{int}}/s$. For non-resonant virtual-graviton EFT ($\sigma_{\mathrm{BSM}} \propto M_S^{-8}$ pure, $M_S^{-4}$ interference), upgrading from Run 2 ($138\,\mathrm{fb}^{-1}$) to HL-LHC ($3000\,\mathrm{fb}^{-1}$) boosts $M_S$ only by $(3000/138)^{1/8}$ (signal-limited pure dim-8) or $(3000/138)^{1/16}$ (background-dominated pure dim-8).

---

## Theorem 5 — Statistical Discovery–Exclusion Gap and Unified Extra-Dimension Map

1. **Exact Asimov $5\sigma$ vs $95\%$ CL gap.** For the Cowan–Cranmer–Gross–Vitells profile-likelihood significance $Z_0(s,b) = \sqrt{2[(s+b)\ln(1+s/b) - s]}$, Taylor expansion in $\varepsilon = s/b \ll 1$ gives $Z_0^2/b = \varepsilon^2 - \frac{1}{3}\varepsilon^3 + O(\varepsilon^4)$, recovering the Gaussian limit $s_{5\sigma}/s_{95\%} \to 5/\Phi^{-1}(0.95) \approx 3.03978$. For background-free Poisson counts ($b \ll 1$), $Z_0$ rises only as $\sqrt{2s\ln(s/b)}$, steepening the $s_{5\sigma}/s_{95\%}$ ratio, while in steep EFT tails ($\sigma \propto M^{-4}$ or $M^{-8}$) the corresponding mass gap shrinks to $(5/\Phi^{-1}(0.95))^{1/4} \approx 1.320$ (pure dim-6) and $(5/\Phi^{-1}(0.95))^{1/8} \approx 1.149$ (pure dim-8).

2. **Dark Dimension species-scale identity.** Setting $m_{\mathrm{KK}} = \lambda^{-1}\Lambda^{1/4}$ for one mesoscopic extra dimension ($\delta=1$, `arXiv:2205.12293v3`), the 5D species scale $\hat{M}^3 = m_{\mathrm{KK}} M_P^2$ obeys the exact exponent identity
   $$\hat{M} = \lambda^{-1/3}\,\Lambda^{1/12}\,M_P^{2/3},$$
   placing $l = 1/m_{\mathrm{KK}} \sim 0.088\text{–}8.77\,\mu\mathrm{m}$ ($\lambda \in [10^{-3}, 10^{-1}]$) and $\hat{M} \sim 5.11\times 10^8\text{–}2.37\times 10^9\,\mathrm{GeV}$ (with $v_H^2/\hat{M}(\lambda=1) \approx 0.256\,\mathrm{MeV}$, so Yukawa $y\sim 10^{-3}$ yields $m_\nu \sim 0.26\,\mathrm{eV}$) cleanly disjoint from flat TeV-scale ADD ($\delta \ge 2$, $M_D > 5.9\text{–}11.2\,\mathrm{TeV}$), UED ($1/R > 1.4\text{–}1.5\,\mathrm{TeV}$), flat boundary-fermion gauge KK modes ($1/R > 6\,\mathrm{TeV}$), and warped RS1/Bulk-RS ($k\pi R \approx 35$, $R \approx 9.03\times 10^{-34}\,\mathrm{m}$).

---

## Certified Numerical Summary Tables

### Table A — Flat ADD radii, convention conversion, and ATLAS `arXiv:2102.10874v2` bounds

| $\delta$ | $M_D / \bar{M}_D$ | $R$ at $M_D = 1\,\mathrm{TeV}$ | ATLAS $M_D$ 95% CL | $\bar{M}_D$ 95% CL | $R_{\max}$ | $m_{\mathrm{KK},1}^{\min}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | `1.845270` | `1.170e12 m` | — | — | — | — |
| 2 | `2.506628` | `0.480563 mm` | `11.2 TeV` | `4.468 TeV` | `3.831 um` | `51.51 meV` |
| 3 | `3.012367` | `3.572 nm` | `8.5 TeV` | `2.822 TeV` | `0.1009 nm` | `1.956 keV` |
| 4 | `3.405022` | `9.738 pm` | `7.1 TeV` | `2.085 TeV` | `0.5147 pm` | `383.4 keV` |
| 5 | `3.716452` | `0.2817 pm` | `6.4 TeV` | `1.722 TeV` | `20.95 fm` | `9.419 MeV` |
| 6 | `3.968578` | `26.55 fm` | `5.9 TeV` | `1.487 TeV` | `2.490 fm` | `79.24 MeV` |

Eöt-Wash (`arXiv:2002.11761v1`): $R < 30\,\mu\mathrm{m} \implies M_D > 4.002345\,\mathrm{TeV}$ ($\bar{M}_D > 1.596704\,\mathrm{TeV}$); $\lambda < 38.6\,\mu\mathrm{m} \implies m > 5.112098\,\mathrm{meV}$.

### Table B — Warped Bulk-RS graviton branching ratios at $m_G = 1.5\,\mathrm{TeV}$, $d_g = 1/35$

| Channel | With IR $t_R$ | No $t_R$ ($d_{\mathrm{top}}=0$) |
|---|---:|---:|
| $HH$ | `0.074777` | `0.223690` |
| $HH \to b\bar{b}b\bar{b}$ | `0.025363` | `0.075873` |
| $WW$ | `0.167743` | `0.501795` |
| $ZZ$ | `0.084691` | `0.253350` |
| $t\bar{t}$ | `0.665714` | `0` |
| $gg$ | `0.006289` | `0.018813` |
| $\gamma\gamma$ | `0.000786` | `0.002352` |

RS1 total width $\Gamma_G/m_G$ (LH Weyl neutrinos, numerator `283`): `0.00013777` ($\tilde{k}=0.01$), `0.013777` ($\tilde{k}=0.1$), `0.055107` ($\tilde{k}=0.2$), `0.344421` ($\tilde{k}=0.5$).

### Table C — Clockwork / Linear Dilaton & Snowmass 2021 Table 5 scaling

- Discrete $N=6, q=3$: zero-mode localization ratio $q^{-6} = 0.001371742$; gear masses $m_k/m \in [2.143405, 3.925024]$.
- Continuum LD diphoton ($\sigma_{\mathrm{frac}} = 0.01$): visibility $\mathcal{V}(kR=5) = 0.998278$, $\mathcal{V}(10) = 0.153180$, $\mathcal{V}(15) = 0.012162$, $\mathcal{V}(20) = -0.023806$; critical mode-2/3 separation $kR_c = 10.886345$ (diphoton $1\%$) vs $4.308422$ (dijet $5\%$).
- Snowmass Table 5 RS graviton dijet power-law fit $M_{5\sigma}/\sqrt{s} \propto (L_{\mathrm{int}}/s)^{0.117851}$ reproduces all 5 colliders (`HL-LHC 14`, `FNAL-SF 27`, `FCC-hh 100`, `VLHC 300`, `Collider-in-the-Sea 500 TeV`) with max relative residual `1.11%`.
- Asimov ratio $s_{5\sigma}/s_{95\%}$: `4.940977` ($b=0.1$), `4.059263` ($b=1$), `3.474631` ($b=10$), `3.197244` ($b=100$), `3.056643` ($b=10^4$), converging to Gaussian limit `3.039784`.
