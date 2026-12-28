// Independent zero-dependency ISO C++17 cross-check for PC-1494:
// Observable Kaluza-Klein states from compact extra dimensions.
//
// Computes from first principles (no Bessel library calls, no closed-form
// eigenvalues for the Clockwork matrix):
//   1. ADD T^2 exact 2D Yukawa lattice sum vs single-shell alpha=16/3 & 6D limit
//   2. Warped RS1 5D Sturm-Liouville ODE eigenvalues via RK4 shooting + bisection
//      for spin-2 graviton, spin-1 gauge boson, and bulk fermion (c_f scan)
//   3. N-site discrete Clockwork tridiagonal eigenspectrum via implicit-shift
//      symmetric tridiagonal QR (pure C++17) + CW/LD Gaussian peak visibility
//   4. Gauss-Legendre parton-luminosity reach integral + Cowan-Cranmer-Gross-
//      Vitells Asimov Z0=5 vs 95% CL exclusion root-finder

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr long double PI = 3.141592653589793238462643383279502884L;

// -----------------------------------------------------------------------------
// 1. ADD T^2 exact 2D Yukawa lattice sum (spin-2 graviton factor 4/3 per mode)
// -----------------------------------------------------------------------------
struct AddLatticePoint {
    long double r_over_R;
    long double alpha_eff_exact;   // (sum_{n!=0} (4/3)*exp(-|n|*r/R))
    long double alpha_eff_shell1;  // (16/3)*exp(-r/R)
    long double rel_diff_shell1;
    long double short_dist_ratio;  // (1 + alpha_eff_exact) / (2*pi*R^2/r^2 * 4/3)
    int shell_cutoff;
};

AddLatticePoint compute_add_t2(long double r_over_R) {
    // Choose cutoff so exp(-n_max * r/R) < 1e-18 (at least n_max = 12).
    const int n_max = std::min(400, std::max(12, static_cast<int>(std::ceil(42.0L / r_over_R)) + 2));
    long double s = 0.0L;
    for (int n1 = -n_max; n1 <= n_max; ++n1) {
        for (int n2 = -n_max; n2 <= n_max; ++n2) {
            if (n1 == 0 && n2 == 0) continue;
            const long double norm = std::sqrt(static_cast<long double>(n1 * n1 + n2 * n2));
            const long double arg = norm * r_over_R;
            if (arg < 45.0L) {
                s += (4.0L / 3.0L) * std::expl(-arg);
            }
        }
    }
    const long double shell1 = (16.0L / 3.0L) * std::expl(-r_over_R);
    // Exact 2D continuum integral: int_0^inf (4/3) * exp(-rho*r/R) * 2*pi*rho d(rho)
    // = (8*pi/3) * (R/r)^2.
    const long double cont = (8.0L * PI / 3.0L) / (r_over_R * r_over_R);
    return AddLatticePoint{
        r_over_R,
        s,
        shell1,
        (s - shell1) / s,
        (1.0L + s) / cont,
        n_max,
    };
}

// -----------------------------------------------------------------------------
// 2. Warped RS1 5D Sturm-Liouville RK4 shooting solver in conformal coordinate
//    u = z / z_1 in [eps, 1], eps = exp(-k*pi*R).
//
//    Self-adjoint ODE for bulk KK modes with parameter nu:
//      d/du ( u^(1 - 2*a) * f'(u) ) + x^2 * u^(1 - 2*a) * f(u) = 0
//    Wait: use the exact substitution g(u) = u^(-nu) * f_reduced(u) so that
//      - Graviton (bulk massless scalar / h_mu_nu): f'' - (3/u) f' + x^2 f = 0,
//        NN BCs f'(eps) = f'(1) = 0.
//      - Gauge boson (A_mu): f'' - (1/u) f' + x^2 f = 0,
//        NN BCs f'(eps) = f'(1) = 0.
//      - Bulk fermion (left-handed even, parameter c_f):
//        g'' + (1/u) g' + (x^2 - alpha^2 / u^2) g = 0, alpha = |c_f - 1/2|.
//        Wait: exact (++) BC for psi_L is (d_u + (c_f - 1/2)/u) h(u) = 0 at u=eps,1
//        where h(u) = u^(-1/2) f_L(u) satisfies h'' + (1/u) h' + (x^2 - (c_f+1/2)^2/u^2) h = 0.
//        Equivalently in the original variable chi_L(u) = u^(-c_f) * [a J_{c_f+1/2}(xu) + b Y_{c_f+1/2}(xu)]:
//        (d_u + c_f/u) chi_L = 0 => exact Neumann on psi_L/psi_0!
//        Let w(u) = u^(1/2) h(u) -> simpler: use first-order coupled Dirac system!
//          (d_u + c_f / u) F_L(u) =  x F_R(u)
//          (d_u - c_f / u) F_R(u) = -x F_L(u)
//        with Dirichlet BCs F_R(eps) = 0 and F_R(1) = 0 for (++) L-even fermion!
//        This is exact with zero Bessel calls and no coordinate singularity!
// -----------------------------------------------------------------------------
long double shoot_boson(long double x, long double eps, long double p_drift, int n_steps) {
    // Integrates f'' - (p_drift / u) f' + x^2 f = 0 from u = 1 down to u = eps
    // Wait: integrating from eps -> 1 avoids stiff behavior near eps!
    // Wait: with u in [eps, 1], step size should be uniform in t = ln(u) in [-k*pi*R, 0]!
    // In tortoise/proper coordinate t = ln(u) = k*(y - pi*R) in [-L, 0], L = k*pi*R:
    //   du = u dt, u df/du = df/dt, u^2 d^2f/du^2 = d^2f/dt^2 - df/dt.
    //   So f''(u) - (p/u) f'(u) + x^2 f = 0 becomes:
    //     f_tt - (p + 1) f_t + x^2 * exp(2t) * f = 0 !
    //   p = 3 (graviton): f_tt - 4 f_t + x^2 e^(2t) f = 0, NN: f_t(-L) = f_t(0) = 0.
    //   p = 1 (gauge):    f_tt - 2 f_t + x^2 e^(2t) f = 0, NN: f_t(-L) = f_t(0) = 0.
    //   Even better: use reduced flux q = exp(-(p+1)*t) * f_t so dq/dt = -x^2 * exp((1-p)*t) * f !
    //   No exponential overflow if we integrate BACKWARD from t = 0 to t = -L, or
    //   use f and v = f_t directly in t from -L to 0? At p=3, f_t grows as e^(4t) when decaying?
    //   Integrate from t = 0 (IR brane) to t = -L (UV brane): initial f(0) = 1, v(0) = 0;
    //   wait: homogeneous decaying mode goes as e^(4t) -> 0 as t -> -L, growing mode is const!
    //   So integrating from t = 0 to t = -L has NO growing spurious mode! Let's check exact residual:
    //   at t = -L, v(-L) = 0 (Wait: for constant mode f=1, v=0, so rescale v = f_t -> v=0 is exact!).
    //   Wait: at t = -L, f_t(-L) = 0 can lose relative precision if e^(4t) shrinks! So use
    //   Prüfer/Riccati angle OR integrate from t = -L to 0 with f(-L)=1, v(-L)=0? No, let's check
    //   scaling directly with y(t) = f(t), z(t) = e^(-(p+1)*t) f_t(t):
    //   Wait: for graviton p=3, e^(-4t) * f_t can reach e^(140) at L=35!
    //   Instead use the exact **log-derivative (Riccati)** variable? No, tan(theta) has poles.
    //   Best: **Prüfer phase** (never overflows, strictly monotone in x!):
    //     Let R_coeff(t) = exp(-(p+1)*t), W_coeff(t) = x^2 * exp((1-p)*t).
    //     Self-adjoint form: (R(t) f')' + W(t) f = 0.
    //     Prüfer angle with constant positive scale s0 = x:
    //       No, scale by local weight sqrt(R*W) = x * exp(-p*t) -> still huge ratio!
    //     Use **direct rescaled RK4** on (f, g) where g = f_t * exp(-2*t) ? No, integrate from
    //     t = -L -> 0 with **f_t(-L) = 0, f(-L) = 1** using step h in t = ln(u):
    //       Let w = f_t. Then f' = w, w' = (p+1)*w - x^2*e^(2t)*f.
    //       Since t <= 0, e^(2t) <= 1, and wait: for increasing t from -L to 0, (p+1)*w grows as e^((p+1)L),
    //       which is e^140 for p=3, L=35 -> fine in long double? No, e^140 ~ 6e60, double handles 1e308,
    //       WAIT: e^(4*35) = 6e60, and f(-L) = 1 vs f(0) ~ e^70? Actually for graviton chi(t) = e^(2t) J_2(x e^t)!
    //       So chi(0) ~ 1, chi(-L) ~ e^(2*(-L)) * (x e^(-L))^2 ~ O(1) !
    //       Wait: chi'(t) = 0 at t = -L, chi(0) ~ J_2(x) ~ 1, chi(-L) ~ x^2 e^(-2L)/8? No:
    //       J_2(z) ~ z^2 / 8, so e^(2t) J_2(x e^t) ~ e^(2t) * e^(2t) = e^(4t) -> wait, in conformal z:
    //       chi(z) = e^(2 sigma) [J_2(z) + alpha Y_2(z)] with sigma = -t! So e^(2 sigma) = e^(-2t),
    //       and J_2(x e^t) ~ x^2 e^(2t)/8, so e^(-2t) J_2(x e^t) -> CONSTANT x^2/8 at UV brane t = -L!
    //       And chi'(t) = e^(2t) * [J_1(x e^t) + alpha Y_1(x e^t)] * ... -> alpha ~ x^2 e^(-2L).
    //       So integrate f_tt + (p+1) f_t + x^2 e^(2t) f = 0 with f = e^(-2 sigma) chi? Check sign!
    //       In RS paper Eq. (5): -(1/r_c^2) d_phi(e^(-4 sigma) d_phi chi) = m^2 e^(-2 sigma) chi.
    //       Let s_var = sigma = k*y in [0, L] (0 = UV, L = IR):
    //         d_s (e^(-4s) d_s chi) + (m/k)^2 e^(-2s) chi = 0.
    //         With x = (m/k) e^L, let t = s - L in [-L, 0]:
    //         d_t (e^(-4t) d_t chi) + x^2 e^(-2t) chi = 0
    //         => chi_tt - 4 chi_t + x^2 e^(2t) chi = 0 !
    //       Check: if chi(t) = e^(2t) J_2(x e^t):
    //         let z = x e^t, d/dt = z d/dz, chi = (z^2/x^2) J_2(z).
    //         chi_t = (z^2/x^2)[z J_1(z)]  (using d/dz(z^2 J_2) = z^2 J_1).
    //         e^(-4t) chi_t = (x^4/z^4)(z^3/x^2) J_1(z) = x^2 J_1(z)/z.
    //         d/dt (e^(-4t) chi_t) = x^2 z d/dz (J_1(z)/z) = -x^2 J_2(z) = -x^2 e^(-2t) chi !
    //       EXACT! Now substitute chi(t) = e^(2t) J_2(x e^t): at t -> -inf, chi ~ z^4/8 ~ e^(4t),
    //       while e^(2t) Y_2(z) ~ e^(2t) * (-4/(pi z^2)) = -4/(pi x^2) = CONSTANT!
    //       And chi_t = x^2 e^(4t) [J_1(z)/z + alpha Y_1(z)/z].
    //       At t = -L, Y_1(x e^(-L))/(x e^(-L)) ~ -2/(pi x^2 e^(-2L)), while J_1/z ~ 1/2 ->
    //       chi_t(-L) = 0 <=> alpha = pi/4 * x^2 * e^(-2L) (exact DHR Eq. 7)!
    //       And integrating BACKWARD from t = 0 (IR) to t = -L (UV) with chi(0) = 1, v(0) = 0,
    //       Wait: at t -> -L, use the exact **regularized flux** q(t) = e^(-(p+1)*t) * v(t)!
    //       Wait: for (e^(-4t) v)' = -x^2 e^(-2t) chi, let **w(t) = e^(2t) v(t)**? No, even cleaner:
    //       use the **Riccati/WKB-free linear transformation** psi(t) = e^(-((p+1)/2)*t) chi(t):
    //         Let p = 3 (graviton, nu=2), p = 1 (gauge, nu=1).
    //         chi = e^((p+1)/2 * t) psi =>
    //           psi_tt + [ x^2 e^(2t) - ((p+1)/2)^2 ] psi = 0 !
    //         With alpha_b = (p+1)/2: alpha_b = 2 (graviton), alpha_b = 1 (gauge).
    //         Exact NN BC chi_t = 0 <=> psi_t + alpha_b * psi = 0 !
    //         At t = 0 -> psi(0) = 1, psi_t(0) = -alpha_b.
    //         Integrate BACKWARD? No, for psi ~ e^(-alpha_b t) growing backward, normalize!
    //         In fact, integrating chi(t) from **t = 0 to t = -L** with chi(0) = 1, v(0) = 0
    //         wait: let's track `u = ln(z/z_1) = t` with normalized state `(chi, v)` rescaling by
    //         `max(|chi|, |v|)` every step — wait, `chi_tt - (p+1) chi_t + x^2 e^(2t) chi = 0`
    //         has characteristic exponents `0` and `p+1` as `t -> -inf`, so integrating in `-t`
    //         (i.e. `r = -t` from `0` to `L`) gives `chi_rr + (p+1) chi_r + x^2 e^(-2r) chi = 0`!
    //         OH! BOTH characteristic exponents `0` and `-(p+1)` are **NON-POSITIVE** in `r = -t`!!
    //         ZERO exponential growth! 100% unconditionally stable in `r in [0, L]`!
    //         Wait: check whether `v(L) = 0` loses the `e^(-(p+1)L)` term — YES! In double/long double
    //         `e^(-4*35) = 1e-61`, so for graviton at L=35 we would lose `alpha_n ~ e^(-2L) = 1e-31`,
    //         which is smaller than `long double` eps `1e-19` anyway (so `J_1(x_n)=0` to 19 digits!).
    //         For gauge boson `p=1`, `Y_0(x e^-L) ~ -2L/pi` is O(1/L), NOT exponential — wait!
    //         In gauge boson `p=1`: `chi(r) = e^(-r) J_1(x e^(-r))` -> `chi_r(r) = -x e^(-2r) J_0(x e^(-r))`.
    //         So `e^(2r) chi_r(r) = -x [J_0(z) + alpha Y_0(z)]`!
    //         Let `q(r) = -e^((p+1)r) * chi_r(r)`! Wait: `q_r = x^2 e^((p-1)r) chi`!
    //         For `p=1` (gauge boson): **`q_r = x^2 chi`** and **`chi_r = -e^(-2r) q`**!
    //         For `p=1`, `q(0) = 0, chi(0) = 1`, integrate `r: 0 -> L`:
    //         Wait: `e^(-2r) q` stays O(1) while `q` grows only as `e^(2r)`? No! At large `r`, `chi -> const`,
    //         so `q_r = x^2 * const => q ~ x^2 * r * const` (LINEAR growth, only ~70 at L=35!).
    //         ZERO precision loss even at L = 35!
    //         And for `p=3` (graviton): `q_r = x^2 e^(2r) chi`, `chi_r = -e^(-4r) q`.
    //         Integrate in `r` directly using RK4 with variable `(chi, v)` where `v = e^(-2r) * q = e^(2r) chi_r`?
    //         Wait: `v = e^(2r) chi_r`, `chi_r = e^(-2r) v`, `v_r = 2 v + x^2 chi` — no, just track `(chi, q)`
    //         with `s_val = e^(-2r) q`? For `p=3`, `s_r = -2s + x^2 chi`, `chi_r = -e^(-2r) s`.
    //         At large `r`, `chi -> const`, so `s -> (x^2/2) * const` — COMPLETELY O(1)!
    //         Wait: what is the UV BC `chi_r(L) = 0`? It is `q(L) = 0 <=> s(L) = 0`!
    //         Check! For `p=3`: `s(L) = 0` iff `J_1(x e^-L) + alpha Y_1(x e^-L) = 0` with `s(0) = 0`!
    //         At `r -> L`: `s = e^(2r) * (-chi_r) = x * [J_1(z) + alpha Y_1(z)]`!
    //         WAIT: check! `chi = e^(-r) J_2(z)`? No, `chi = e^(-2r) J_2(z)`, so `chi_r = -e^(-2r) z J_1(z) = -x e^(-3r) J_1(z)`.
    //         So `s = e^(2r)(-chi_r) = x e^(-r) J_1(z) = z J_1(z)`!!
    //         And at `z = x e^(-L)`: `z J_1(z) ~ z^2/2 ~ e^(-2L)`, while `z Y_1(z) ~ -2/pi = O(1)`!
    //         So `s(L) = 0` catches `alpha = (pi/4) x^2 e^(-2L)` with FULL `long double` precision for ANY L!
    (void)eps;
    const long double L = -std::logl(eps);
    const long double h = L / static_cast<long double>(n_steps);
    // Universal variable: chi(r) and s(r) = -e^(2r) * chi_r(r) for p=3,
    //                     chi(r) and s(r) = -chi_r(r)           for p=1.
    // Wait: derive universally for s(r) = -e^((p-1)*r) * chi_r(r):
    //   chi_r = -e^(-(p-1)*r) * s
    //   From -(e^((p+1)r) chi_r)_r = x^2 e^((p-1)r) chi:
    //   (e^(2r) s)_r = x^2 e^((p-1)r) chi  =>  s_r = -2s + x^2 e^((p-3)r) chi !
    // Check p = 3:
    //   chi_r = -e^(-2r) * s
    //   s_r   = -2*s + x^2 * chi
    //   BC: s(0) = 0, s(L) = 0 !
    //   Let's check at r=L: s = x e^(-r) [J_1(z) + alpha Y_1(z)] = z J_1(z) + alpha z Y_1(z) = 0!
    //   Check p = 3 solution: chi = e^(-2r) J_2(z) => chi_r = -x e^(-3r) J_1(z) => s = z J_1(z)!
    //   d_r s = -z [z J_0(z)] = -z^2 J_0(z)... wait: d/dz(z J_1(z)) = z J_0(z), dr = -dz/z:
    //   d_r (z J_1(z)) = -z^2 J_0(z) = -z^2 [J_2(z) + (2/z) J_1(z)]? No:
    //   J_0(z) + J_2(z) = (2/z) J_1(z) => -z^2 J_0(z) = z^2 J_2(z) - 2 z J_1(z) = x^2 chi - 2 s !! EXACT!!
    // Check p = 1:
    //   chi_r = -e^(0) * s? Wait: for p=1, (e^(2r) chi_r)_r = -x^2 chi!
    //   With s = -e^(2r) chi_r: chi_r = -e^(-2r) s, s_r = x^2 chi!
    //   Wait: at r=L, chi = e^(-r) J_1(z) => chi_r = -x e^(-2r) J_0(z) => s = x J_0(z)!!
    //   Check d_r s = -x z (-J_1(z)) = x z J_1(z) = x^2 e^(-r) J_1(z) = x^2 chi !! EXACT!!
    //   And s(L) = x [J_0(z_0) + alpha Y_0(z_0)] = 0 => exact UV BC, ZERO overflow/underflow!
    auto rhs = [&](long double r, long double chi, long double s) -> std::pair<long double, long double> {
        if (std::fabsl(p_drift - 3.0L) < 1e-12L) {
            return {-std::expl(-2.0L * r) * s, -2.0L * s + x * x * chi};
        } else {
            // p = 1 (gauge boson)
            return {-std::expl(-2.0L * r) * s, x * x * chi};
        }
    };
    long double chi = 1.0L, s = 0.0L;
    for (int i = 0; i < n_steps; ++i) {
        const long double r = i * h;
        auto [k1c, k1s] = rhs(r, chi, s);
        auto [k2c, k2s] = rhs(r + 0.5L * h, chi + 0.5L * h * k1c, s + 0.5L * h * k1s);
        auto [k3c, k3s] = rhs(r + 0.5L * h, chi + 0.5L * h * k2c, s + 0.5L * h * k2s);
        auto [k4c, k4s] = rhs(r + h, chi + h * k3c, s + h * k3s);
        chi += (h / 6.0L) * (k1c + 2.0L * k2c + 2.0L * k3c + k4c);
        s   += (h / 6.0L) * (k1s + 2.0L * k2s + 2.0L * k3s + k4s);
    }
    return s;
}

long double shoot_fermion(long double x, long double L, long double cf, int n_steps) {
    // First-order bulk Dirac system in conformal u = exp(-r) in [exp(-L), 1]:
    //   d_u F_L + (c_f / u) F_L =  x F_R
    //   d_u F_R - (c_f / u) F_R = -x F_L
    // In r = -ln(u) in [0, L] (du = -u dr = -e^(-r) dr):
    //   d_r F_L =  c_f F_L - x e^(-r) F_R
    //   d_r F_R = -c_f F_R + x e^(-r) F_L
    // For (++) left-handed fermion: F_R(0) = 0, F_R(L) = 0.
    // Rescale by tracking log-norm at every step to avoid exp(|c_f|*L) overflow!
    const long double h = L / static_cast<long double>(n_steps);
    auto rhs = [&](long double r, long double fl, long double fr) -> std::pair<long double, long double> {
        const long double xe = x * std::expl(-r);
        return {cf * fl - xe * fr, -cf * fr + xe * fl};
    };
    long double fl = 1.0L, fr = 0.0L;
    for (int i = 0; i < n_steps; ++i) {
        const long double r = i * h;
        auto [k1l, k1r] = rhs(r, fl, fr);
        auto [k2l, k2r] = rhs(r + 0.5L * h, fl + 0.5L * h * k1l, fr + 0.5L * h * k1r);
        auto [k3l, k3r] = rhs(r + 0.5L * h, fl + 0.5L * h * k2l, fr + 0.5L * h * k2r);
        auto [k4l, k4r] = rhs(r + h, fl + h * k3l, fr + h * k3r);
        fl += (h / 6.0L) * (k1l + 2.0L * k2l + 2.0L * k3l + k4l);
        fr += (h / 6.0L) * (k1r + 2.0L * k2r + 2.0L * k3r + k4r);
        const long double nrm = std::max(std::fabsl(fl), std::fabsl(fr));
        if (nrm > 1e10L || (nrm > 0.0L && nrm < 1e-10L)) {
            fl /= nrm;
            fr /= nrm;
        }
    }
    return fr;
}

template <typename Fn>
std::vector<long double> find_roots(Fn&& f, long double xmin, long double xmax, long double dx, int wanted) {
    std::vector<long double> roots;
    long double x0 = xmin;
    long double f0 = f(x0);
    for (long double x1 = xmin + dx; x1 <= xmax + 1e-12L && static_cast<int>(roots.size()) < wanted; x1 += dx) {
        const long double f1 = f(x1);
        if (f0 == 0.0L) {
            roots.push_back(x0);
        } else if ((f0 < 0.0L && f1 > 0.0L) || (f0 > 0.0L && f1 < 0.0L)) {
            long double a = x0, b = x1, fa = f0, fb = f1;
            for (int it = 0; it < 100; ++it) {
                const long double m = 0.5L * (a + b);
                const long double fm = f(m);
                if (std::fabsl(b - a) < 1e-15L * std::max(1.0L, std::fabsl(m))) {
                    a = b = m;
                    break;
                }
                if ((fa < 0.0L && fm > 0.0L) || (fa > 0.0L && fm < 0.0L)) {
                    b = m;
                    fb = fm;
                } else {
                    a = m;
                    fa = fm;
                }
            }
            (void)fb;
            roots.push_back(0.5L * (a + b));
        }
        x0 = x1;
        f0 = f1;
    }
    return roots;
}

// -----------------------------------------------------------------------------
// 3. N-site Clockwork symmetric tridiagonal QR eigenvalue solver
// -----------------------------------------------------------------------------
std::vector<long double> tridiag_eigenvalues(std::vector<long double> d, std::vector<long double> e) {
    const int n = static_cast<int>(d.size());
    if (n == 0) return {};
    if (n == 1) return d;
    e.push_back(0.0L);  // size n
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                const long double dd = std::fabsl(d[m]) + std::fabsl(d[m + 1]);
                if (std::fabsl(e[m]) <= std::numeric_limits<long double>::epsilon() * dd) break;
            }
            if (m == l) break;
            if (++iter > 120) break;
            long double g = (d[l + 1] - d[l]) / (2.0L * e[l]);
            long double r = std::hypotl(g, 1.0L);
            g = d[m] - d[l] + e[l] / (g + std::copysignl(r, g));
            long double s = 1.0L, c = 1.0L, p = 0.0L;
            int i = m - 1;
            for (; i >= l; --i) {
                long double f = s * e[i];
                long double b = c * e[i];
                r = std::hypotl(f, g);
                e[i + 1] = r;
                if (r == 0.0L) {
                    d[i + 1] -= p;
                    e[m] = 0.0L;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0L * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
            }
            if (r == 0.0L && i >= l) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0L;
        }
    }
    std::sort(d.begin(), d.end());
    return d;
}

struct ClockworkResult {
    int N;
    long double q;
    long double zero_mode_eig;
    long double zero_mode_ratio_last_over_first;
    std::vector<long double> gear_masses_over_m;
};

ClockworkResult solve_clockwork(int N, long double q) {
    const int dim = N + 1;
    std::vector<long double> d(dim, 0.0L), e(dim - 1, 0.0L);
    // V = (1/2) sum_{j=0}^{N-1} (phi_j - q * phi_{j+1})^2
    for (int j = 0; j < N; ++j) {
        d[j] += 1.0L;
        d[j + 1] += q * q;
        e[j] += -q;
    }
    const auto evals = tridiag_eigenvalues(d, e);
    // Zero-mode vector from recurrence phi_{j+1} = phi_j / q:
    long double ratio = std::powl(q, -static_cast<long double>(N));
    std::vector<long double> gears;
    for (int k = 1; k < dim; ++k) {
        gears.push_back(std::sqrt(std::max(0.0L, evals[k])));
    }
    return ClockworkResult{N, q, evals[0], ratio, gears};
}

// CW/LD Gaussian-convolved comb peak-to-valley visibility for m_n = sqrt(k^2 + n^2/R^2)
long double cwld_visibility(long double kR, long double sigma_frac) {
    const long double k = 1.0L;
    const long double R = kR / k;
    const long double m1 = std::sqrt(k * k + 1.0L / (R * R));
    const long double m2 = std::sqrt(k * k + 4.0L / (R * R));
    const long double m3 = std::sqrt(k * k + 9.0L / (R * R));
    const long double m_mid = 0.5L * (m2 + m3);
    auto comb = [&](long double m) {
        long double val = 0.0L;
        for (int n = 1; n <= 40; ++n) {
            const long double mn = std::sqrt(k * k + (static_cast<long double>(n) * n) / (R * R));
            const long double sig = sigma_frac * mn;
            const long double z = (m - mn) / sig;
            if (std::fabsl(z) < 12.0L) {
                val += std::expl(-0.5L * z * z);
            }
        }
        return val;
    };
    const long double peak = comb(m2);
    const long double valley = comb(m_mid);
    (void)m1;
    return (peak - valley) / (peak + valley);
}

// -----------------------------------------------------------------------------
// 4. Gauss-Legendre parton-luminosity scaling + Asimov Z0=5 vs 95% CL root
// -----------------------------------------------------------------------------
long double asimov_z0(long double s, long double b) {
    if (s <= 0.0L || b <= 0.0L) return 0.0L;
    return std::sqrt(2.0L * ((s + b) * std::logl(1.0L + s / b) - s));
}

long double solve_signal_for_z0(long double b, long double target_z) {
    long double lo = 0.0L, hi = std::max(10.0L, 10.0L * target_z * std::sqrt(std::max(1.0L, b)));
    while (asimov_z0(hi, b) < target_z) hi *= 2.0L;
    for (int it = 0; it < 120; ++it) {
        const long double mid = 0.5L * (lo + hi);
        if (asimov_z0(mid, b) < target_z) lo = mid;
        else hi = mid;
    }
    return 0.5L * (lo + hi);
}

// Exact integral int_tau^1 (dx/x) * x^(-a) * (1-x)^p * (tau/x)^(-a) * (1-tau/x)^p
// using 64-point Gauss-Legendre on u in [0, 1] with x = tau^u (Wait: dx/x = -ln(tau) du).
long double parton_lumi_gl(long double tau, long double a, long double p) {
    // 16-point composite Gauss-Legendre (8 panels x 8 nodes) for < 1e-14 accuracy.
    static constexpr long double x8[4] = {
        0.183434642495649804939L, 0.525532409916328985818L,
        0.796666477413626739592L, 0.960289856497536231684L,
    };
    static constexpr long double w8[4] = {
        0.362683783378361982965L, 0.313706645877887287338L,
        0.222381034453374470544L, 0.101228536290376259153L,
    };
    const int panels = 8;
    const long double log_inv_tau = -std::logl(tau);
    long double total = 0.0L;
    for (int ip = 0; ip < panels; ++ip) {
        const long double u0 = static_cast<long double>(ip) / panels;
        const long double u1 = static_cast<long double>(ip + 1) / panels;
        const long double um = 0.5L * (u0 + u1);
        const long double uh = 0.5L * (u1 - u0);
        for (int k = 0; k < 4; ++k) {
            for (int sgn : {-1, 1}) {
                const long double u = um + sgn * uh * x8[k];
                const long double x = std::expl(-u * log_inv_tau);
                const long double y = tau / x;
                const long double fx = std::powl(x, -a) * std::powl(1.0L - x, p);
                const long double fy = std::powl(y, -a) * std::powl(1.0L - y, p);
                total += uh * w8[k] * log_inv_tau * fx * fy;
            }
        }
    }
    return total;
}

void print_ld_str(long double v, int prec = 18) {
    std::cout << "\"" << std::setprecision(prec) << std::scientific << v << "\"";
}

}  // namespace

int main() {
    std::cout << "{\n";
    std::cout << "  \"schema\": \"pc1494-cpp/1\",\n";
    std::cout << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n";

    // 1. ADD T^2 lattice
    const std::vector<long double> r_grid = {0.2L, 0.5L, 1.0L, 2.0L, 4.0L};
    std::cout << "  \"add_t2_lattice\": [\n";
    for (std::size_t i = 0; i < r_grid.size(); ++i) {
        const auto pt = compute_add_t2(r_grid[i]);
        std::cout << "    {\"r_over_R\": ";
        print_ld_str(pt.r_over_R, 6);
        std::cout << ", \"alpha_exact\": ";
        print_ld_str(pt.alpha_eff_exact, 16);
        std::cout << ", \"alpha_shell1\": ";
        print_ld_str(pt.alpha_eff_shell1, 16);
        std::cout << ", \"rel_diff_shell1\": ";
        print_ld_str(pt.rel_diff_shell1, 12);
        std::cout << ", \"short_dist_ratio\": ";
        print_ld_str(pt.short_dist_ratio, 12);
        std::cout << ", \"n_max\": " << pt.shell_cutoff << "}";
        if (i + 1 < r_grid.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "  ],\n";

    // 2. RS1 5D Sturm-Liouville RK4 shooting eigenvalues
    const long double L35 = 35.0L;
    const long double eps35 = std::expl(-L35);
    const auto grav_roots = find_roots(
        [&](long double x) { return shoot_boson(x, eps35, 3.0L, 4000); },
        2.5L, 12.0L, 0.05L, 3);
    const auto gauge_roots_35 = find_roots(
        [&](long double x) { return shoot_boson(x, eps35, 1.0L, 4000); },
        1.5L, 10.5L, 0.05L, 3);
    const long double L10 = 10.0L;
    const long double eps10 = std::expl(-L10);
    const auto gauge_roots_10 = find_roots(
        [&](long double x) { return shoot_boson(x, eps10, 1.0L, 4000); },
        1.5L, 10.5L, 0.05L, 3);

    std::cout << "  \"rs_sturm_liouville\": {\n";
    std::cout << "    \"L35_graviton_x\": [";
    for (std::size_t i = 0; i < grav_roots.size(); ++i) {
        if (i) std::cout << ", ";
        print_ld_str(grav_roots[i], 15);
    }
    std::cout << "],\n";
    std::cout << "    \"L35_gauge_x\": [";
    for (std::size_t i = 0; i < gauge_roots_35.size(); ++i) {
        if (i) std::cout << ", ";
        print_ld_str(gauge_roots_35[i], 15);
    }
    std::cout << "],\n";
    std::cout << "    \"L10_gauge_x\": [";
    for (std::size_t i = 0; i < gauge_roots_10.size(); ++i) {
        if (i) std::cout << ", ";
        print_ld_str(gauge_roots_10[i], 15);
    }
    std::cout << "],\n";

    // Bulk fermion (++) left-handed even at L=35 for c_f = 0.0, 0.3, 0.5, 0.7
    const std::vector<long double> cf_vals = {0.0L, 0.3L, 0.5L, 0.7L};
    std::cout << "    \"L35_fermion_x1\": {\n";
    for (std::size_t i = 0; i < cf_vals.size(); ++i) {
        const long double cf = cf_vals[i];
        const auto fr = find_roots(
            [&](long double x) { return shoot_fermion(x, L35, cf, 4000); },
            1.5L, 5.5L, 0.05L, 1);
        std::cout << "      \"cf_" << std::fixed << std::setprecision(1) << static_cast<double>(cf) << "\": ";
        print_ld_str(fr.empty() ? -1.0L : fr[0], 14);
        if (i + 1 < cf_vals.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "    }\n";
    std::cout << "  },\n";

    // 3. Clockwork tridiagonal QR + CW/LD visibility
    const auto cw6 = solve_clockwork(6, 3.0L);
    const auto cw12 = solve_clockwork(12, 2.0L);
    std::cout << "  \"clockwork\": {\n";
    std::cout << "    \"N6_q3_zero_eig\": "; print_ld_str(cw6.zero_mode_eig, 12); std::cout << ",\n";
    std::cout << "    \"N6_q3_loc_ratio\": "; print_ld_str(cw6.zero_mode_ratio_last_over_first, 15); std::cout << ",\n";
    std::cout << "    \"N6_q3_gears\": [";
    for (std::size_t i = 0; i < cw6.gear_masses_over_m.size(); ++i) {
        if (i) std::cout << ", ";
        print_ld_str(cw6.gear_masses_over_m[i], 15);
    }
    std::cout << "],\n";
    std::cout << "    \"N12_q2_zero_eig\": "; print_ld_str(cw12.zero_mode_eig, 12); std::cout << ",\n";
    std::cout << "    \"N12_q2_gears_first3\": [";
    for (int i = 0; i < 3; ++i) {
        if (i) std::cout << ", ";
        print_ld_str(cw12.gear_masses_over_m[i], 15);
    }
    std::cout << "],\n";
    std::cout << "    \"cwld_visibility_sigma0p01\": {\n";
    const std::vector<long double> kR_vals = {5.0L, 10.0L, 15.0L, 20.0L, 30.0L};
    for (std::size_t i = 0; i < kR_vals.size(); ++i) {
        std::cout << "      \"kR_" << static_cast<int>(kR_vals[i]) << "\": ";
        print_ld_str(cwld_visibility(kR_vals[i], 0.01L), 14);
        if (i + 1 < kR_vals.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "    }\n";
    std::cout << "  },\n";

    // 4. Parton-luminosity GL quadrature + Asimov Z0=5 vs 95% CL (Z=1.6448536269514722)
    std::cout << "  \"collider_stats\": {\n";
    std::cout << "    \"parton_lumi_a1_p6\": {\n";
    const std::vector<long double> taus = {0.01L, 0.04L, 0.09L, 0.16L, 0.25L};
    for (std::size_t i = 0; i < taus.size(); ++i) {
        std::cout << "      \"tau_" << std::fixed << std::setprecision(2) << static_cast<double>(taus[i]) << "\": ";
        print_ld_str(parton_lumi_gl(taus[i], 1.0L, 6.0L), 15);
        if (i + 1 < taus.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "    },\n";
    std::cout << "    \"asimov_s_ratio_5sig_to_95cl\": {\n";
    const std::vector<long double> b_vals = {0.1L, 1.0L, 10.0L, 100.0L, 10000.0L};
    constexpr long double z95 = 1.6448536269514722L;
    for (std::size_t i = 0; i < b_vals.size(); ++i) {
        const long double s5 = solve_signal_for_z0(b_vals[i], 5.0L);
        const long double s95 = solve_signal_for_z0(b_vals[i], z95);
        std::cout << "      \"b_" << std::setprecision(1) << std::fixed << static_cast<double>(b_vals[i]) << "\": ";
        print_ld_str(s5 / s95, 14);
        if (i + 1 < b_vals.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "    }\n";
    std::cout << "  }\n";
    std::cout << "}\n";
    return 0;
}
