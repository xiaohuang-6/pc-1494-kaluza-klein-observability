# PC-1494 — Observable Kaluza–Klein States from Compact Extra Dimensions

This repository contains a strictly scoped **`partial result`** toward OpenRSI Physics Commons problem **[PC-1494 (`PC-001494`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1494)** (*"Do such KK excitations exist within the reach of current or planned experiments?"*). That existence question remains strictly **open**.

## Contents

- `proof.md` — Complete analytical proofs and certified summary tables for Theorems 1–5.
- `sources.md` — Verified primary-source bibliography (PDF/HTML/PNG & Crossref metadata; no PDFs or `.tex` sources redistributed).
- `log.md` — Chronological research and bug-catch log.
- `scripts/compute_all.py` — `SymPy 1.14.0` exact proofs, 80-dps `python-flint 0.9.0` / `mpmath 1.4.1` interval certificates, and dynamic primary-source audit (zero hardcoded booleans).
- `cpp/kk_crosscheck.cpp` — Zero-dependency ISO C++17 (`g++ -O2 -std=c++17 -Wall -Wextra -Werror`) independent cross-check (ADD $T^2$ lattice sum, pole-free RS1 5D Sturm–Liouville RK4 shooting ODE solver, implicit-shift tridiagonal QR Clockwork eigensolver, Gauss–Legendre parton-luminosity quadrature, Asimov root-finder).
- `data/certificates.json`, `data/audit_report.json`, `data/cpp_results.json` — Computed outputs.
- `verify.py`, `verify.sh` — Independent verifier (refuses `-O`/`-OO`/`PYTHONOPTIMIZE`, validates SHA-256 manifest, leak scan, trace schema, SymPy identities, 80-dps certificates, live C++17 recompilation/residuals, and dynamic audit recomputation).
- `tamper_test.py` — 24 adversarial tamper tests (all must be rejected).
- `manifest.json` — `pc-manifest/1` SHA-256 and byte-size manifest.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `check_output.txt`, `summary.json` — Canonical deterministic verification output.

## Key Results Summary

1. **Theorem 1 (ADD & $S^1/\mathbb{Z}_2$ UED):** Exact circle/orbifold reduction ($\sqrt{2}$ boundary coupling), massive spin-2 static potential ratio `4/3` giving $\alpha_1(2) = 16/3$, exact $T^1$ image sum $\coth(x/2)$, full $T^2$ lattice vs single-shell deviation, exact $M_D/\bar{M}_D$ conversions, Myers–Perry horizons, Eöt-Wash $R < 30\,\mu\mathrm{m} \implies M_D > 4.002\,\mathrm{TeV}$, and ATLAS `arXiv:2102.10874v2` bounds ($R_{\max} = 3.831\,\mu\mathrm{m}$ at $\delta=2$ to $2.490\,\mathrm{fm}$ at $\delta=6$).
2. **Theorem 2 (Warped RS1 / Bulk-RS):** Exact $\mathrm{AdS}_5$ Ricci scalar, $k/M_P < \sqrt{48\pi^3} \approx 38.5785$, exact Bessel quantization ($x_1^{(G)} = 3.831706$, $x_1^{(A)}(L=35) = 2.449894$ with UV log shift $+0.045069$), bulk fermion symmetry around $c_f = 0.5$, and from-scratch covariant spin-2 decay widths ($A_i = 1+12r+56r^2$, $B_i = 80r(1-r)$, $C_i = 12(1-3r+6r^2)$, RS1 sum $13+56r+48r^2$, Dirac fermion $N_c(1+\frac{8}{3}r)\beta^3/(160\pi)$, Bulk $WW:ZZ:HH = 2:1:1$).
3. **Theorem 3 (Clockwork / Linear Dilaton):** Exact $N$-site zero mode ($q^{-N}$) and gear masses, exact continuum LD Schrödinger reduction $-u'' + k^2 u = m_n^2 u$, and Gaussian peak-to-valley resolvability boundary ($kR_c = 10.8863$ for $1\%$ diphoton vs $4.3084$ for $5\%$ dijet).
4. **Theorem 4 (Collider Mass-Reach Scaling):** Closed-form luminosity/energy elasticities explaining the Snowmass 2021 Table 5 RS graviton $M_{5\sigma}/\sqrt{s}$ drift from `0.250` ($14\,\mathrm{TeV}, 3\,\mathrm{ab}^{-1}$) to `0.162` ($500\,\mathrm{TeV}, 100\,\mathrm{ab}^{-1}$), plus HL-LHC virtual-graviton EFT gains (`1.469x` signal-limited, `1.212x` background-dominated pure dim-8).
5. **Theorem 5 (Statistics & Unified Phase Map):** Exact Cowan–Cranmer–Gross–Vitells Asimov $5\sigma/95\%$ CL ratio (`4.941` at $b=0.1$ down to Gaussian `3.040`) and Dark Dimension species-scale identity ($\hat{M} = \lambda^{-1/3}\Lambda^{1/12}M_P^{2/3}$, $l = 0.088\text{–}8.77\,\mu\mathrm{m}$).
6. **Dynamic Primary-Source Audit:** `10` calculation-checked entries (**`6` programmatically flagged**, zero hardcoded status booleans) and `10` manual/PNG/Crossref entries.

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Requires `g++` (C++17), `python3` with `sympy`, `mpmath`, and `python-flint`. Licensed CC BY 4.0 (text/data) and Apache-2.0 (code).
