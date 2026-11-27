"""
verify_novel_observation.py
===========================
Self-contained numerical verification suite for:
  "Acoustic-Horizon Extremality, the Critical Reaction Order nu_c = 1/2,
   and Spontaneous Extremality-Breaking Across ZND Detonations"

Dependencies: Python 3 + NumPy only.
Every theoretical equation, asymptotic law, multi-EOS identity, 4x4/5x5
linearized reactive Euler Frobenius spectrum, direct ODE integration, and
C_- characteristic peeling curve is checked with explicit assertions.
"""
import numpy as np

# ==============================================================================
# 1. MULTI-EOS VERIFICATION OF NEAR-CJ SQUARE-ROOT LAW & CRITICAL SURFACE GRAVITY
# ==============================================================================

def check_1_multi_eos():
    print("=" * 88)
    print("CHECK 1: EXACT GENERAL-EOS NEAR-CJ SQUARE-ROOT LAW & CRITICAL nu = 1/2 SURFACE GRAVITY")
    print("  Law (A): c(lam) - u(lam) = c_CJ * sqrt(G_CJ * sigma_CJ * (1 - lam)) + O(1 - lam)")
    print("  Law (B): kappa_CJ(nu=1/2) = (1/2) * sqrt(G_CJ * sigma_CJ) * k_CJ")
    print("=" * 88)

    # --- 1A & 1B: Ideal Gas (b=0) & Noble-Abel Dense-Explosive EOS (b>0) ---
    # e(p, v, lam) = p*(v - b)/(gamma - 1) - q*lam,   v1 = 1, p1 = 1
    # c^2 = gamma*p*v^2/(v - b),   G = ((gamma + 1)/2) * v/(v - b)
    # sigma = (v/c^2)*(dp/dlam)_{e,v} = (gamma - 1)*q / (gamma*p*v)
    print("\n[1A/1B] Ideal Gas (b = 0) and Noble-Abel Covolume EOS (b > 0, non-constant G):")
    cases = [
        ("Ideal gas (gamma=1.4)",       1.4,     0.00,  7.0),
        ("Ideal gas (gamma=4/3)",       4.0/3.0, 0.00, 13.333333333333334),
        ("Ideal gas (gamma=5/3)",       5.0/3.0, 0.00,  5.0),
        ("Noble-Abel (g=1.4, b=0.25)",  1.4,     0.25,  7.0),
        ("Noble-Abel HE (g=2.8,b=0.35)",2.8,     0.35, 15.0),
    ]
    for name, gamma, b, q in cases:
        w_b = 1.0 - b
        Q_b = 0.5 * (gamma**2 - 1.0) * q / (gamma * w_b)
        sqrt_x = np.sqrt(Q_b) + np.sqrt(Q_b + 1.0)
        m_cj = sqrt_x * np.sqrt(gamma / w_b)
        w_cj = (m_cj**2 * w_b - gamma) / ((gamma + 1.0) * m_cj**2)
        v_cj = 1.0 - w_cj
        p_cj = 1.0 + m_cj**2 * w_cj
        u_cj = m_cj * v_cj
        c_cj = np.sqrt(gamma * p_cj * v_cj**2 / (v_cj - b))
        assert abs(u_cj / c_cj - 1.0) < 1e-13, f"CJ sonic condition failed for {name}"

        G_cj = 0.5 * (gamma + 1.0) * v_cj / (v_cj - b)
        sigma_cj = (gamma - 1.0) * q / (gamma * p_cj * v_cj)

        delta = 1e-10
        w = w_cj * (1.0 + np.sqrt(delta))
        v = 1.0 - w
        p = 1.0 + m_cj**2 * w
        u = m_cj * v
        c = np.sqrt(gamma * p * v**2 / (v - b))

        alpha_pred = c_cj * np.sqrt(G_cj * sigma_cj)
        alpha_num = (c - u) / np.sqrt(delta)
        alpha_err = abs(alpha_num - alpha_pred) / alpha_pred
        assert alpha_err < 1e-5, f"Square-root law error too large: {alpha_err}"

        # Direct finite-difference check of kappa_CJ = d(u-c)/dx at nu=1/2 (k_cj=1):
        # lam = 1 - s^2 => dx/ds = -2*u / k_cj
        k_cj = 1.0
        ds = 1e-7
        def umc(sv):
            wv = w_cj * (1.0 + sv)
            vv = 1.0 - wv
            pv = 1.0 + m_cj**2 * wv
            return m_cj * vv - np.sqrt(gamma * pv * vv**2 / (vv - b))
        kappa_num = ((umc(ds) - umc(0.0)) / ds) / (-2.0 * u_cj / k_cj)
        kappa_pred = 0.5 * np.sqrt(G_cj * sigma_cj) * k_cj
        kappa_err = abs(kappa_num - kappa_pred) / kappa_pred
        assert kappa_err < 1e-6, f"kappa_CJ error too large: {kappa_err}"

        print(f"  {name:28s} | G_CJ={G_cj:.5f} | sigma_CJ={sigma_cj:.5f} "
              f"| alpha_err={alpha_err:.2e} | kappa_CJ={kappa_pred:.7f} (err={kappa_err:.2e})")

    # --- 1C: Astrophysical Ideal Gas + Blackbody Radiation Plasma EOS ---
    # p(v, T) = T/v + (a_rad/3)*T^4,  e(v, T, lam) = 1.5*T + a_rad*T^4*v - q*lam
    print("\n[1C] Ideal Gas + Blackbody Radiation EOS (Type Ia SN Plasma, state-dependent Gamma_1 & G):")
    for a_rad, q in [(0.05, 25.0), (0.50, 40.0), (2.00, 80.0)]:
        v1, T1 = 1.0, 1.0
        p1 = T1 / v1 + (a_rad / 3.0) * T1**4
        e1 = 1.5 * T1 + a_rad * T1**4 * v1

        def p_eos(v, T): return T / v + (a_rad / 3.0) * T**4
        def e_eos(v, T, lam): return 1.5 * T + a_rad * T**4 * v - q * lam
        def gamma1_eos(v, T):
            p = p_eos(v, T)
            br = (T / v) / p
            return (32.0 - 24.0 * br - 3.0 * br**2) / (24.0 - 21.0 * br)
        def c2_eos(v, T): return gamma1_eos(v, T) * p_eos(v, T) * v

        def T_from_vp(v, p):
            T = min(p * v, (3.0 * p / a_rad)**0.25)
            for _ in range(35):
                f = T / v + (a_rad / 3.0) * T**4 - p
                df = 1.0 / v + (4.0 * a_rad / 3.0) * T**3
                T -= f / df
                if abs(f) < 1e-14 * p: break
            return T

        def hug_res(v, m, lam):
            p = p1 + m**2 * (v1 - v)
            T = T_from_vp(v, p)
            return e_eos(v, T, lam) - e1 - 0.5 * (p + p1) * (v1 - v)

        def max_hug_rayleigh(m):
            vs = np.linspace(0.15, 0.95, 160)
            vals = [hug_res(vv, m, 1.0) for vv in vs]
            idx = int(np.argmax(vals))
            lo, hi = vs[max(0, idx - 2)], vs[min(len(vs) - 1, idx + 2)]
            phi = 0.5 * (np.sqrt(5.0) - 1.0)
            for _ in range(65):
                x1, x2 = hi - phi * (hi - lo), lo + phi * (hi - lo)
                if hug_res(x1, m, 1.0) < hug_res(x2, m, 1.0): lo = x1
                else: hi = x2
            vm = 0.5 * (lo + hi)
            return hug_res(vm, m, 1.0), vm

        m_lo, m_hi = np.sqrt(c2_eos(v1, T1)) * 1.1, 100.0
        while max_hug_rayleigh(m_hi)[0] < 0.0: m_hi *= 2.0
        for _ in range(60):
            mm = 0.5 * (m_lo + m_hi)
            if max_hug_rayleigh(mm)[0] > 0.0: m_hi = mm
            else: m_lo = mm
        m_cj = 0.5 * (m_lo + m_hi)
        _, v_cj = max_hug_rayleigh(m_cj)
        p_cj = p1 + m_cj**2 * (v1 - v_cj)
        T_cj = T_from_vp(v_cj, p_cj)
        u_cj = m_cj * v_cj
        c_cj = np.sqrt(c2_eos(v_cj, T_cj))
        br_cj = (T_cj / v_cj) / p_cj
        G1_cj = gamma1_eos(v_cj, T_cj)
        assert abs(u_cj / c_cj - 1.0) < 1e-7, "Gas+rad CJ sonic check failed"

        # Numerical isentrope second derivative -> exact Thompson G_CJ
        def isentrope_p(dv):
            n = 24; h = dv / n; vv, TT = v_cj, T_cj
            def dTdv(v_, T_):
                return -T_ * (1.0/v_ + (4.0/3.0)*a_rad*T_**3) / (1.5 + 4.0*a_rad*T_**3*v_)
            for _ in range(n):
                k1 = dTdv(vv, TT)
                k2 = dTdv(vv + 0.5*h, TT + 0.5*h*k1)
                k3 = dTdv(vv + 0.5*h, TT + 0.5*h*k2)
                k4 = dTdv(vv + h, TT + h*k3)
                vv += h; TT += (h/6.0)*(k1 + 2*k2 + 2*k3 + k4)
            return p_eos(vv, TT)

        dv_fd = 1e-4 * v_cj
        G_cj = (v_cj**3 / (2.0 * c_cj**2)) * (isentrope_p(+dv_fd) - 2.0*p_cj + isentrope_p(-dv_fd)) / dv_fd**2
        dpdT = 1.0/v_cj + (4.0/3.0)*a_rad*T_cj**3
        dedT = 1.5 + 4.0*a_rad*T_cj**3*v_cj
        sigma_cj = (v_cj / c_cj**2) * (dpdT * q / dedT)

        delta = 1e-8
        v_lo, v_hi = 0.05, v_cj
        for _ in range(75):
            vm = 0.5 * (v_lo + v_hi)
            if hug_res(vm, m_cj, 1.0 - delta) > 0.0: v_hi = vm
            else: v_lo = vm
        v_d = 0.5 * (v_lo + v_hi)
        p_d = p1 + m_cj**2 * (v1 - v_d)
        T_d = T_from_vp(v_d, p_d)
        alpha_pred = c_cj * np.sqrt(G_cj * sigma_cj)
        alpha_num = (np.sqrt(c2_eos(v_d, T_d)) - m_cj * v_d) / np.sqrt(delta)
        alpha_err = abs(alpha_num - alpha_pred) / alpha_pred
        assert alpha_err < 1e-4, f"Gas+rad square-root law error: {alpha_err}"
        print(f"  a_rad={a_rad:4.2f}, q={q:4.1f} | beta_CJ={br_cj:.4f}, Gamma_1={G1_cj:.5f}, G_CJ={G_cj:.5f}, "
              f"sigma_CJ={sigma_cj:.5f} | alpha_err={alpha_err:.2e}")


# ==============================================================================
# 2. THREE-REGIME ACOUSTIC-HORIZON TRICHOTOMY (nu_c = 1/2) & C_- RAY PEELING
# ==============================================================================

def check_2_nu_phase_transition_and_4x4():
    print("\n" + "=" * 88)
    print("CHECK 2: CRITICAL REACTION ORDER nu_c = 1/2 — CAUSAL-ISOLATION PHASE TRANSITION")
    print("         & FULL 4x4 LINEARIZED REACTIVE EULER FROBENIUS SPECTRUM AT nu = 1/2")
    print("=" * 88)
    gamma = 1.4
    q_tilde = 5.0
    q = q_tilde * gamma
    Q0 = 0.5 * (gamma**2 - 1.0) * q_tilde
    M_cj = np.sqrt(Q0) + np.sqrt(Q0 + 1.0)
    D_cj = M_cj * np.sqrt(gamma)
    w_cj = (M_cj**2 - 1.0) / ((gamma + 1.0) * M_cj**2)
    v_cj = 1.0 - w_cj
    p_cj = 1.0 + gamma * M_cj**2 * w_cj
    T_cj = p_cj * v_cj
    c_cj = np.sqrt(gamma * T_cj)
    u_cj = D_cj * v_cj
    G_cj = 0.5 * (gamma + 1.0)
    sigma_cj = (gamma - 1.0) * q / (c_cj**2)
    kappa_half = 0.5 * np.sqrt(G_cj * sigma_cj)  # k = 1

    def integrate_x_and_tau(nu, delta):
        y_min = np.sqrt(delta)
        edges = np.geomspace(y_min, 1.0, 200)
        nodes, weights = np.polynomial.legendre.leggauss(16)
        x_tot = 0.0; tau_tot = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            ys = 0.5 * (b - a) * nodes + 0.5 * (b + a)
            ws = 0.5 * (b - a) * weights
            w_arr = w_cj * (1.0 + ys)
            v_arr = 1.0 - w_arr
            p_arr = 1.0 + gamma * M_cj**2 * w_arr
            u_arr = D_cj * v_arr
            c_arr = np.sqrt(gamma * p_arr * v_arr)
            dx_int = 2.0 * u_arr * (ys**(1.0 - 2.0 * nu))
            x_tot += np.sum(ws * dx_int)
            tau_tot += np.sum(ws * dx_int / (c_arr - u_arr))
        return x_tot, tau_tot

    print(f"\n[2A] Reaction-zone length x(1-delta) and upstream acoustic return time tau_ac(1-delta)")
    print(f"     (Ideal gas gamma={gamma}, q/c1^2={q_tilde}, M_CJ={M_cj:.5f}, k=1, kappa_CJ(1/2)={kappa_half:.6f}):")
    print(f"  {'nu':>5s} | {'x(1e-4)':>10s} {'x(1e-8)':>10s} {'x(1e-12)':>10s} | "
          f"{'tau(1e-4)':>11s} {'tau(1e-8)':>11s} {'tau(1e-12)':>12s} | Horizon Class")
    print("  " + "-" * 105)
    for nu, label in [
        (0.0,   "Singular (kappa=inf, finite tau_ac)"),
        (0.25,  "Singular (kappa=inf, finite tau_ac)"),
        (0.5,   "CRITICAL (0<kappa<inf, log tau_ac)"),
        (2/3,   "Extremal (kappa=0, finite x, alg tau)"),
        (1.0,   "Extremal (kappa=0, inf x, alg tau)"),
        (2.0,   "Extremal (kappa=0, inf x, alg tau)"),
    ]:
        x4, t4 = integrate_x_and_tau(nu, 1e-4)
        x8, t8 = integrate_x_and_tau(nu, 1e-8)
        x12, t12 = integrate_x_and_tau(nu, 1e-12)
        print(f"  {nu:5.3f} | {x4:10.4f} {x8:10.4f} {x12:10.4f} | "
              f"{t4:11.4f} {t8:11.4f} {t12:12.4f} | {label}")
        if nu == 0.0:
            assert abs(t12 - t8) < 1e-3, "nu=0 tau_ac must converge to finite value"
        if nu == 0.5:
            slope_num = (t12 - t8) / np.log(1e4)
            slope_pred = 1.0 / (2.0 * kappa_half)
            err_slope = abs(slope_num - slope_pred) / slope_pred
            assert err_slope < 1e-5, f"nu=1/2 log slope mismatch: {err_slope}"
            print(f"        --> nu=1/2 log slope check: d(tau)/d(ln 1/delta) = {slope_num:.8f} "
                  f"vs 1/(2*kappa_CJ) = {slope_pred:.8f} (rel err {err_slope:.2e})")
        if abs(nu - 2/3) < 1e-9:
            ratio_num = (t12 - t8) / (t8 - t4)
            ratio_pred = (1e-12**(-1/6) - 1e-8**(-1/6)) / (1e-8**(-1/6) - 1e-4**(-1/6))
            assert abs(ratio_num - ratio_pred) / ratio_pred < 0.03
            print(f"        --> nu=2/3 shrinking-sphere check: FINITE x_CJ={x12:.4f}, "
                  f"algebraic tau_ac ratio={ratio_num:.4f} vs delta^(-1/6) pred={ratio_pred:.4f}")

    # --- 2B: Full 4x4 Linearized Reactive Euler Frobenius Spectrum at nu = 1/2 ---
    print("\n[2B] Exact 4x4 Linearized Reactive Euler Frobenius Spectrum at nu = 1/2 (E_act = 0 and 5.0):")
    print("     Theoretical spec = { -1 - s/kappa_CJ,  +1,  0,  0 } (exact for ALL E_act!)")
    for E_act in [0.0, 5.0]:
        k_cj = np.exp(-E_act / T_cj)
        kappa_pred = 0.5 * np.sqrt(G_cj * sigma_cj) * k_cj
        delta = 1e-10
        s_sq = np.sqrt(delta)
        w = w_cj * (1.0 + s_sq); v = 1.0 - w; rho = 1.0 / v
        p = 1.0 + gamma * M_cj**2 * w; u = D_cj * v; c = np.sqrt(gamma * p * v)
        eta = 1.0 - (u / c)**2
        r_val = np.exp(-E_act * rho / p) * s_sq
        u_x = ((gamma - 1.0) * q * r_val / c**2) / eta
        rho_x = -rho * u_x / u; p_x = -rho * u * u_x; lam_x = r_val / u

        nodes, weights = np.polynomial.legendre.leggauss(24)
        s_pts = 0.5 * s_sq * (nodes + 1.0); w_pts = 0.5 * s_sq * weights
        w_p = w_cj * (1.0 + s_pts); v_p = 1.0 - w_p; p_p = 1.0 + gamma * M_cj**2 * w_p
        u_p = D_cj * v_p; T_p = p_p * v_p
        x_rem = np.sum(w_pts * (2.0 * u_p / np.exp(-E_act / T_p)))

        A = np.array([[u, rho, 0, 0], [0, u, 1/rho, 0], [0, rho*c**2, u, 0], [0, 0, 0, u]])
        J_Ay = np.array([[u_x, rho_x, 0, 0], [-p_x/rho**2, u_x, 0, 0], [0, p_x, gamma*u_x, 0], [0, lam_x, 0, 0]])
        dr_drho = r_val * (-E_act / p); dr_dp = r_val * (E_act * rho / p**2); dr_dlam = -0.5 * r_val / delta
        gq = (gamma - 1.0) * q
        J_S = np.zeros((4, 4))
        J_S[2, :] = [gq * (r_val + rho * dr_drho), 0.0, gq * rho * dr_dp, gq * rho * dr_dlam]
        J_S[3, :] = [dr_drho, 0.0, dr_dp, dr_dlam]

        for s_val in [0.0, 1.0, 2.0 + 1.5j, -0.3]:
            M_xi = x_rem * np.linalg.solve(A, s_val * np.eye(4) + J_Ay - J_S)
            eigs = np.linalg.eigvals(M_xi)
            r_pred = -1.0 - s_val / kappa_pred
            err_r1 = min(abs(e - r_pred) for e in eigs)
            err_p1 = min(abs(e - 1.0) for e in eigs)
            assert err_r1 < 5e-5 and err_p1 < 5e-4, f"4x4 nu=1/2 Frobenius error: {err_r1}, {err_p1}"
            e_r1 = min(eigs, key=lambda e: abs(e - r_pred))
            e_p1 = min(eigs, key=lambda e: abs(e - 1.0))
            print(f"  E={E_act:3.1f}, s={str(s_val):>8s} | r_1={e_r1.real:+.6f}{e_r1.imag:+.6f}j "
                  f"(pred {r_pred.real:+.6f}{r_pred.imag:+.6f}j, err={err_r1:.2e}) | r_2={e_p1.real:+.6f}")


# ==============================================================================
# 3. QUASI-1D CURVED ZND (DSD): EXTREMALITY BREAKING K^(1 - 1/(2*nu))
# ==============================================================================

def check_3_curved_dsd():
    print("\n" + "=" * 88)
    print("CHECK 3: QUASI-1D CURVED ZND (DSD, nu = 1 ARRHENIUS) — SPONTANEOUS EXTREMALITY BREAKING")
    print("  Law (A): kappa_*(K) = sqrt((1/2) * G_CJ * k_CJ * (D_CJ - c_CJ) * K) + O(K)")
    print("  Law (B): 4x4 exact Frobenius exponent r_Frob(s) = -1 - (s - mu_curved) / kappa_*")
    print("  Law (C): General-nu exponent kappa_*(K) ~ K^(1 - 1/(2*nu)) for nu >= 1/2")
    print("=" * 88)
    gamma = 1.4; q_tilde = 5.0; q = q_tilde * gamma; E_act = 2.0; k0 = 1.0
    c1 = np.sqrt(gamma); G_s = 0.5 * (gamma + 1.0)
    Q0 = 0.5 * (gamma**2 - 1.0) * q_tilde
    M_cj = np.sqrt(Q0) + np.sqrt(Q0 + 1.0); D_cj = M_cj * c1
    w_cj = (M_cj**2 - 1.0) / ((gamma + 1.0) * M_cj**2)
    v_cj = 1.0 - w_cj; p_cj = 1.0 + gamma * M_cj**2 * w_cj
    T_cj = p_cj * v_cj; c_cj = np.sqrt(gamma * T_cj)
    k_cj = k0 * np.exp(-E_act / T_cj)
    C_asymp = np.sqrt(0.5 * G_s * k_cj * (D_cj - c_cj))
    print(f"  Planar CJ (nu=1, extremal kappa_CJ=0): D_CJ={D_cj:.6f}, c_CJ={c_cj:.6f}, C_asymp={C_asymp:.8f}")

    def integrate_curved(D, K):
        M1 = D / c1
        w_vn = 2.0 * (M1**2 - 1.0) / ((gamma + 1.0) * M1**2)
        v = 1.0 - w_vn
        y = np.array([1.0/v, D*v, 1.0 + gamma*M1**2*w_vn, 0.0])
        def rhs(yv):
            rh, uu, pp, lm = yv
            if rh <= 0 or pp <= 0 or uu <= 0: return None
            T = pp / rh; cc2 = gamma * T; eta = 1.0 - uu**2 / cc2
            r = k0 * np.exp(-E_act / T) * max(0.0, 1.0 - lm)
            seff = ((gamma - 1.0) * q / cc2) * r - K * (D - uu)
            if eta <= 1e-6: return None
            u_x = seff / eta
            return np.array([-(rh*u_x + K*rh*(D - uu))/uu, u_x, -rh*uu*u_x, r/uu]), eta, seff

        for _ in range(4000):
            o1 = rhs(y)
            if o1 is None: return +1.0, y
            dy1, eta, seff = o1
            if seff <= 0.0: return -1.0, y
            rate_u = abs(dy1[1]) / max(y[1], 1e-6)
            rate_l = abs(dy1[3]) / max(1.0 - y[3], 1e-12)
            dx = min(0.15, 0.15 * eta / max(rate_u, 1e-3), 0.15 / max(rate_l, 1e-3))
            dx = max(dx, 1e-6)
            o2 = rhs(y + 0.5*dx*dy1)
            if o2 is None: return +1.0, y
            if o2[2] <= 0.0: return -1.0, y
            o3 = rhs(y + 0.5*dx*o2[0])
            if o3 is None: return +1.0, y
            if o3[2] <= 0.0: return -1.0, y
            o4 = rhs(y + dx*o3[0])
            if o4 is None: return +1.0, y
            if o4[2] <= 0.0: return -1.0, y
            y = y + (dx/6.0)*(dy1 + 2*o2[0] + 2*o3[0] + o4[0])
        return -1.0, y

    for K in [1e-5, 1e-4, 1e-3, 1e-2, 5e-2]:
        D_lo, D_hi = D_cj * 0.6, D_cj
        for _ in range(42):
            Dm = 0.5 * (D_lo + D_hi)
            if integrate_curved(Dm, K)[0] > 0.0: D_lo = Dm
            else: D_hi = Dm
        D_s = 0.5 * (D_lo + D_hi)
        _, y_s = integrate_curved(D_hi, K)
        rho, _, p, _ = y_s
        T = p / rho; c = np.sqrt(gamma * T); kf = k0 * np.exp(-E_act / T)
        sdot_s = K * (D_s - c)
        lam_s = 1.0 - sdot_s * c**2 / ((gamma - 1.0) * q * kf)
        r_s = kf * (1.0 - lam_s)

        A2 = 2.0 * G_s
        A1 = -K * (D_s - c) - sdot_s * (E_act/T - 1.0) * (gamma - 1.0) + K * c
        A0 = sdot_s * (E_act/T - 1.0) * K * (D_s - c) - sdot_s * kf
        u_x_s = (-A1 + np.sqrt(A1**2 - 4.0*A2*A0)) / (2.0*A2)
        kappa_s = G_s * u_x_s - 0.5 * K * (D_s - c)
        mu_curved = 0.5 * K * (D_s - c) * ((gamma - 1.0)*(E_act/T - 1.0) - 1.0) - 0.5 * K * c

        xi = 1e-7
        rho_x_s = -(rho*u_x_s + K*rho*(D_s - c)) / c
        p_x_s = -rho*c*u_x_s; lam_x_s = r_s / c
        rho_l = rho - rho_x_s*xi; u_l = c - u_x_s*xi; p_l = p - p_x_s*xi; lam_l = lam_s - lam_x_s*xi
        T_l = p_l/rho_l; c_l = np.sqrt(gamma*T_l); eta_l = 1.0 - (u_l/c_l)**2
        r_l = k0*np.exp(-E_act/T_l)*(1.0 - lam_l)
        u_x_l = (((gamma - 1.0)*q/c_l**2)*r_l - K*(D_s - u_l)) / eta_l
        rho_x_l = -(rho_l*u_x_l + K*rho_l*(D_s - u_l)) / u_l
        p_x_l = -rho_l*u_l*u_x_l; lam_x_l = r_l / u_l

        A = np.array([[u_l, rho_l, 0, 0], [0, u_l, 1/rho_l, 0], [0, rho_l*c_l**2, u_l, 0], [0, 0, 0, u_l]])
        J_Ay = np.array([[u_x_l, rho_x_l, 0, 0], [-p_x_l/rho_l**2, u_x_l, 0, 0], [0, p_x_l, gamma*u_x_l, 0], [0, lam_x_l, 0, 0]])
        dr_drh = r_l*(-E_act/p_l); dr_dp = r_l*(E_act*rho_l/p_l**2); dr_dl = -k0*np.exp(-E_act/T_l)
        J_S = np.zeros((4, 4))
        J_S[0, 0] = -K*(D_s - u_l); J_S[0, 1] = +K*rho_l
        J_S[2, :] = [(gamma-1)*q*(r_l + rho_l*dr_drh), gamma*p_l*K, (gamma-1)*q*rho_l*dr_dp - gamma*K*(D_s - u_l), (gamma-1)*q*rho_l*dr_dl]
        J_S[3, :] = [dr_drh, 0.0, dr_dp, dr_dl]

        s_test = 0.5
        M_xi = xi * np.linalg.solve(A, s_test*np.eye(4) + J_Ay - J_S)
        eig0 = sorted(np.linalg.eigvals(M_xi), key=lambda z: abs(z), reverse=True)[0].real
        r_pred = -1.0 - (s_test - mu_curved) / kappa_s
        rel_err = abs(eig0 - r_pred) / abs(r_pred)
        assert rel_err < 1e-5, f"Curved 4x4 error too large: {rel_err}"
        if K == 1e-5:
            assert abs(kappa_s / np.sqrt(K) - C_asymp) / C_asymp < 0.01
        print(f"  K={K:7.1e} | D*/D_CJ={D_s/D_cj:.6f} | kappa*={kappa_s:.6f} | kappa*/sqrt(K)={kappa_s/np.sqrt(K):.6f} "
              f"| 4x4 eig={eig0:+.7f} | pred={r_pred:+.7f} (rel err {rel_err:.2e})")

    # --- 3B: Full curved shock-to-saddle shooting for general nu = 2/3, 1, 2 (consistent E=2.0) ---
    # Verifies BOTH:
    #   (i)  kappa_*(K) = C(nu) * K^(1 - 1/(2*nu)) as K -> 0+ via FULL curved ZND shooting,
    #   (ii) Eq. (17) 4x4 Frobenius exponent r_Frob(s) = -1 - (s - mu_curved)/kappa_* for general nu != 1!
    print("\n[3B] Full Curved Shock-to-Saddle Shooting for General nu (E_act = 2.0):")
    print("     Verifying kappa_*(K) ~ C(nu) * K^(1 - 1/(2*nu)) AND 4x4 Eq. (17) for nu = 2/3, 1, 2")
    sigma_cj = (gamma - 1.0) * q / (c_cj**2)

    def solve_curved_general_nu(nu_val, K):
        def integ(D):
            M1 = D / c1
            w_vn = 2.0 * (M1**2 - 1.0) / ((gamma + 1.0) * M1**2)
            v = 1.0 - w_vn
            y = np.array([1.0/v, D*v, 1.0 + gamma*M1**2*w_vn, 0.0])
            def rhs(yv):
                rh, uu, pp, lm = yv
                if rh <= 0 or pp <= 0 or uu <= 0 or lm >= 1.0: return None
                T = pp / rh; cc2 = gamma * T; eta = 1.0 - uu**2 / cc2
                r = k0 * np.exp(-E_act / T) * ((1.0 - lm)**nu_val)
                seff = ((gamma - 1.0) * q / cc2) * r - K * (D - uu)
                if eta <= 1e-6: return None
                u_x = seff / eta
                return np.array([-(rh*u_x + K*rh*(D - uu))/uu, u_x, -rh*uu*u_x, r/uu]), eta, seff

            for _ in range(5000):
                o1 = rhs(y)
                if o1 is None: return +1.0, y
                dy1, eta, seff = o1
                if seff <= 0.0: return -1.0, y
                rate_u = abs(dy1[1]) / max(y[1], 1e-6)
                rate_l = abs(dy1[3]) / max(1.0 - y[3], 1e-12)
                dx = min(0.25, 0.15 * eta / max(rate_u, 1e-3), 0.15 / max(rate_l, 1e-3))
                dx = max(dx, 1e-6)
                o2 = rhs(y + 0.5*dx*dy1)
                if o2 is None: return +1.0, y
                if o2[2] <= 0.0: return -1.0, y
                o3 = rhs(y + 0.5*dx*o2[0])
                if o3 is None: return +1.0, y
                if o3[2] <= 0.0: return -1.0, y
                o4 = rhs(y + dx*o3[0])
                if o4 is None: return +1.0, y
                if o4[2] <= 0.0: return -1.0, y
                y = y + (dx/6.0)*(dy1 + 2*o2[0] + 2*o3[0] + o4[0])
            return -1.0, y

        D_lo, D_hi = D_cj * 0.55, D_cj
        for _ in range(42):
            Dm = 0.5 * (D_lo + D_hi)
            if integ(Dm)[0] > 0.0: D_lo = Dm
            else: D_hi = Dm
        D_s = 0.5 * (D_lo + D_hi)
        _, y_s = integ(D_hi)
        rho, _, p, _ = y_s
        T = p / rho; c = np.sqrt(gamma * T); kf = k0 * np.exp(-E_act / T)
        sdot_s = K * (D_s - c)
        delta_s = (sdot_s * c**2 / ((gamma - 1.0) * q * kf))**(1.0 / nu_val)
        lam_s = 1.0 - delta_s
        r_s = kf * (delta_s**nu_val)

        A2 = 2.0 * G_s
        A1 = -K * (D_s - c) - sdot_s * (E_act/T - 1.0) * (gamma - 1.0) + K * c
        A0 = sdot_s * (E_act/T - 1.0) * K * (D_s - c) - sdot_s * nu_val * kf * (delta_s**(nu_val - 1.0))
        u_x_s = (-A1 + np.sqrt(A1**2 - 4.0*A2*A0)) / (2.0*A2)
        kappa_s = G_s * u_x_s - 0.5 * K * (D_s - c)
        mu_curved = 0.5 * K * (D_s - c) * ((gamma - 1.0)*(E_act/T - 1.0) - 1.0) - 0.5 * K * c

        # Full 4x4 residue check at xi = 1e-7:
        xi = 1e-7
        rho_x_s = -(rho*u_x_s + K*rho*(D_s - c)) / c
        p_x_s = -rho*c*u_x_s; lam_x_s = r_s / c
        rho_l = rho - rho_x_s*xi; u_l = c - u_x_s*xi; p_l = p - p_x_s*xi; lam_l = lam_s - lam_x_s*xi
        T_l = p_l/rho_l; c_l = np.sqrt(gamma*T_l); eta_l = 1.0 - (u_l/c_l)**2
        r_l = k0*np.exp(-E_act/T_l)*((1.0 - lam_l)**nu_val)
        u_x_l = (((gamma - 1.0)*q/c_l**2)*r_l - K*(D_s - u_l)) / eta_l
        rho_x_l = -(rho_l*u_x_l + K*rho_l*(D_s - u_l)) / u_l
        p_x_l = -rho_l*u_l*u_x_l; lam_x_l = r_l / u_l
        A = np.array([[u_l, rho_l, 0, 0], [0, u_l, 1/rho_l, 0], [0, rho_l*c_l**2, u_l, 0], [0, 0, 0, u_l]])
        J_Ay = np.array([[u_x_l, rho_x_l, 0, 0], [-p_x_l/rho_l**2, u_x_l, 0, 0], [0, p_x_l, gamma*u_x_l, 0], [0, lam_x_l, 0, 0]])
        dr_drh = r_l*(-E_act/p_l); dr_dp = r_l*(E_act*rho_l/p_l**2)
        dr_dl = -nu_val * k0 * np.exp(-E_act/T_l) * ((1.0 - lam_l)**(nu_val - 1.0))
        J_S = np.zeros((4, 4))
        J_S[0, 0] = -K*(D_s - u_l); J_S[0, 1] = +K*rho_l
        J_S[2, :] = [(gamma-1)*q*(r_l + rho_l*dr_drh), gamma*p_l*K, (gamma-1)*q*rho_l*dr_dp - gamma*K*(D_s - u_l), (gamma-1)*q*rho_l*dr_dl]
        J_S[3, :] = [dr_drh, 0.0, dr_dp, dr_dl]
        s_test = 0.5
        M_xi = xi * np.linalg.solve(A, s_test*np.eye(4) + J_Ay - J_S)
        eig0 = sorted(np.linalg.eigvals(M_xi), key=lambda z: abs(z), reverse=True)[0].real
        r_pred = -1.0 - (s_test - mu_curved) / kappa_s
        rel_err = abs(eig0 - r_pred) / abs(r_pred)
        return D_s, kappa_s, eig0, r_pred, rel_err

    for nu_test, label_nu, K_pair in [
        (2.0/3.0, "Shrinking-sphere (nu=2/3)", [1e-5, 1e-4]),
        (1.0,     "Arrhenius 1st-ord (nu=1)",  [1e-5, 1e-4]),
        (2.0,     "Bimolecular C+C (nu=2)",    [1e-5, 1e-4]),
    ]:
        beta_K = 1.0 - 1.0 / (2.0 * nu_test)
        C_nu = (np.sqrt(0.5 * nu_test * G_s) * (sigma_cj**((1.0 - nu_test)/(2.0*nu_test)))
                * (k_cj**(1.0/(2.0*nu_test))) * ((D_cj - c_cj)**beta_K))
        D1, k1_v, e1_v, p1_v, err1 = solve_curved_general_nu(nu_test, K_pair[0])
        D2, k2_v, e2_v, p2_v, err2 = solve_curved_general_nu(nu_test, K_pair[1])
        emp_exp = np.log(k2_v / k1_v) / np.log(K_pair[1] / K_pair[0])
        emp_pref = k1_v / (K_pair[0]**beta_K)
        assert err1 < 5e-5 and err2 < 5e-5, f"Curved 4x4 Eq.(17) mismatch for nu={nu_test}: {err1}, {err2}"
        assert abs(emp_exp - beta_K) < 0.08 and abs(emp_pref - C_nu) / C_nu < 0.12
        print(f"  {label_nu:26s} | K={K_pair[0]:.0e}..{K_pair[1]:.0e} | beta_K={emp_exp:.4f} (pred {beta_K:.4f}) "
              f"| C(nu)={emp_pref:.5f} (pred {C_nu:.5f}) | 4x4 Eq.(17) rel err={err2:.2e}")


# ==============================================================================
# 4. TWO-STEP PATHOLOGICAL DETONATION: EXACT 5x5 FROBENIUS, THERMO-ACOUSTIC
#    HORIZON BOUND (kappa_* > mu_chem ALWAYS), L^2 CROSSOVER, & DIRECT 5x5 ODE
# ==============================================================================

def check_4_pathological_5x5_and_l2_crossover():
    print("\n" + "=" * 88)
    print("CHECK 4: TWO-STEP PATHOLOGICAL DETONATION — EXACT 5x5 FROBENIUS SPECTRUM,")
    print("         UNIVERSAL BOUND kappa_* > mu_chem, L^2 REGULARITY CROSSOVER, & DIRECT ODE")
    print("=" * 88)

    def run_and_verify(label, gamma, q1, q2_abs, M_target_frac, theta1, theta2, do_direct_ode=False):
        c1 = np.sqrt(gamma); G_s = 0.5 * (gamma + 1.0)
        def Q_sonic(M1): return (gamma / (2.0*(gamma**2 - 1.0))) * (M1 - 1.0/M1)**2
        def sonic_state(M1):
            w_s = (M1**2 - 1.0) / ((gamma + 1.0)*M1**2)
            v_s = 1.0 - w_s; p_s = 1.0 + gamma*M1**2*w_s; T_s = p_s*v_s
            return 1.0/v_s, M1*c1*v_s, p_s, T_s, np.sqrt(gamma*T_s)
        def M_cj(Qv):
            Q0 = 0.5*(gamma**2 - 1.0)*(Qv/gamma)
            return np.sqrt(Q0) + np.sqrt(Q0 + 1.0)

        M_eq = M_cj(q1 - q2_abs); M_max = M_cj(q1)
        M_s = M_eq + M_target_frac * (M_max - M_eq)
        rho, u, p, T_s, c = sonic_state(M_s)
        Qs = Q_sonic(M_s)
        E1 = theta1 * T_s; E2 = theta2 * T_s

        def state_T(Qn):
            disc = max(0.0, 1.0 - Qn / Qs)
            w_s = (M_s**2 - 1.0) / ((gamma + 1.0)*M_s**2)
            w = w_s * (1.0 + np.sqrt(disc))
            return (1.0 + gamma*M_s**2*w)*(1.0 - w)

        def saddle_of_rk(rk):
            denom = q1 + q2_abs * rk * (1.0 - q1 / q2_abs)
            if denom <= 1e-12: return None
            l1 = (q1 - rk * Qs) / denom
            l2 = (q1 * l1 - Qs) / q2_abs
            if 0.0 < l2 < l1 < 1.0: return l1, l2
            return None

        def shoot_rk(rk, n_steps=400):
            sd = saddle_of_rk(rk)
            if sd is None: return None
            l1_e, l2_e = sd
            dl = l1_e / n_steps
            l1, l2 = 0.0, 0.0
            for _ in range(n_steps):
                def f(a, b):
                    Qn = q1*a - q2_abs*b
                    if Qn > Qs + 1e-11: return None
                    T = state_T(Qn)
                    arg1 = np.clip(theta1 * (1.0 - T_s/T), -500.0, 500.0)
                    arg2 = np.clip(theta2 * (1.0 - T_s/T), -500.0, 500.0)
                    r1 = np.exp(arg1) * (1.0 - a)
                    r2 = rk * np.exp(arg2) * max(0.0, a - b)
                    if r1 <= 1e-30: return None
                    return r2 / r1
                f1 = f(l1, l2)
                if f1 is None: return -1.0
                f2 = f(l1 + 0.5*dl, l2 + 0.5*dl*f1)
                if f2 is None: return -1.0
                f3 = f(l1 + 0.5*dl, l2 + 0.5*dl*f2)
                if f3 is None: return -1.0
                f4 = f(l1 + dl, l2 + dl*f3)
                if f4 is None: return -1.0
                l1 += dl; l2 += (dl/6.0)*(f1 + 2*f2 + 2*f3 + f4)
            return l2 - l2_e

        rks = np.geomspace(1e-3, 50.0, 80)
        prev = None; br = None
        for rk in rks:
            val = shoot_rk(rk, n_steps=120)
            if val is not None and prev is not None and prev[1] * val < 0:
                br = (prev[0], rk, prev[1]); break
            if val is not None: prev = (rk, val)
        assert br is not None, f"Failed to bracket global saddle for {label}"
        lo, hi, vlo = br
        for _ in range(48):
            mid = 0.5*(lo + hi)
            vm = shoot_rk(mid, n_steps=400)
            if vm is None or vm * vlo > 0: lo = mid
            else: hi = mid
        rk_s = hi if vlo < 0.0 else lo
        l1_s, l2_s = saddle_of_rk(rk_s)
        shoot_err_same = abs(shoot_rk(rk_s, n_steps=400))
        shoot_err_conv = abs(shoot_rk(rk_s, n_steps=800))
        assert shoot_err_same < 2e-4 and shoot_err_conv < 2e-4, f"Global shock-to-saddle residual: {shoot_err_same}, {shoot_err_conv}"

        k1 = np.exp(theta1); k2 = rk_s * np.exp(theta2)
        kf1 = 1.0; kf2 = rk_s
        r1 = kf1 * (1.0 - l1_s); r2 = kf2 * (l1_s - l2_s)
        assert abs(q1*r1 - q2_abs*r2) < 1e-13

        alpha_chem = ((gamma - 1.0) / c**2) * (q1 * kf1 * r1 + q2_abs * kf2 * (r1 - r2))
        assert alpha_chem > 0.0, "alpha_chem must be positive at saddle"
        mu_chem = ((gamma - 1.0)**2 * q1 * r1 / (2.0 * c**2 * T_s)) * (E1 - E2)
        kappa_s = 0.5 * (mu_chem + np.sqrt(mu_chem**2 + 2.0 * G_s * alpha_chem))
        assert kappa_s > mu_chem, "Universal bound kappa_* > mu_chem violated!"

        r0 = -1.0 + mu_chem / kappa_s
        s_Linf = mu_chem - kappa_s
        s_L2 = mu_chem - 0.5 * kappa_s

        xi = 1e-7; u_x_s = kappa_s / G_s
        rho_l = rho + (rho*u_x_s/u)*xi; u_l = u - u_x_s*xi; p_l = p + (rho*u*u_x_s)*xi
        l1_l = l1_s - (r1/u)*xi; l2_l = l2_s - (r2/u)*xi
        T_l = p_l/rho_l; c_l = np.sqrt(gamma*T_l); eta_l = 1.0 - (u_l/c_l)**2
        r1_l = k1*np.exp(-E1/T_l)*(1.0 - l1_l); r2_l = k2*np.exp(-E2/T_l)*(l1_l - l2_l)
        ux_l = (((gamma - 1.0)/c_l**2)*(q1*r1_l - q2_abs*r2_l)) / eta_l
        rhx_l = -rho_l*ux_l/u_l; px_l = -rho_l*u_l*ux_l; l1x_l = r1_l/u_l; l2x_l = r2_l/u_l

        A = np.array([[u_l, rho_l, 0, 0, 0], [0, u_l, 1/rho_l, 0, 0], [0, rho_l*c_l**2, u_l, 0, 0],
                      [0, 0, 0, u_l, 0], [0, 0, 0, 0, u_l]])
        J_Ay = np.array([[ux_l, rhx_l, 0, 0, 0], [-px_l/rho_l**2, ux_l, 0, 0, 0],
                         [0, px_l, gamma*ux_l, 0, 0], [0, l1x_l, 0, 0, 0], [0, l2x_l, 0, 0, 0]])
        dr1_drh = r1_l*(-E1/p_l); dr1_dp = r1_l*(E1*rho_l/p_l**2); dr1_dl1 = -k1*np.exp(-E1/T_l)
        dr2_drh = r2_l*(-E2/p_l); dr2_dp = r2_l*(E2*rho_l/p_l**2); dr2_dl1 = +k2*np.exp(-E2/T_l); dr2_dl2 = -dr2_dl1
        J_S = np.zeros((5, 5)); g1 = gamma - 1.0
        J_S[2, :] = [g1*((q1*r1_l - q2_abs*r2_l) + rho_l*(q1*dr1_drh - q2_abs*dr2_drh)), 0.0,
                     g1*rho_l*(q1*dr1_dp - q2_abs*dr2_dp), g1*rho_l*(q1*dr1_dl1 - q2_abs*dr2_dl1), g1*rho_l*(-q2_abs*dr2_dl2)]
        J_S[3, :] = [dr1_drh, 0, dr1_dp, dr1_dl1, 0]
        J_S[4, :] = [dr2_drh, 0, dr2_dp, dr2_dl1, dr2_dl2]

        max_err = 0.0
        for s_test in [0.0, 0.5 + 0.5j]:
            M_xi = xi * np.linalg.solve(A, s_test*np.eye(5) + J_Ay - J_S)
            eig0 = sorted(np.linalg.eigvals(M_xi), key=lambda z: abs(z), reverse=True)[0]
            r_pred = -1.0 - (s_test - mu_chem) / kappa_s
            max_err = max(max_err, abs(eig0 - r_pred))
        assert max_err < 5e-5, f"5x5 Frobenius mismatch: {max_err}"

        tag = "L2 CROSSOVER!" if r0 > -0.5 else ("Widened gap" if mu_chem < 0 else "Narrowed gap" if mu_chem > 0 else "Pure acoustic")
        print(f"  {label:24s} | g={gamma:.3f} | E1/T*={theta1:4.1f}, E2/T*={theta2:4.1f} | rk={rk_s:5.3f} | l1*={l1_s:.4f} "
              f"| k*={kappa_s:.5f} | mu_c={mu_chem:+.5f} | r(0)={r0:+.5f} | s_L2={s_L2:+.5f} | s_Linf={s_Linf:+.5f} | err={max_err:.1e} [{tag}]")

        if do_direct_ode:
            def steady_rhs_xi(yv):
                rh, uu, pp, l1, l2 = yv
                TT = pp/rh; cc2 = gamma*TT; eta = 1.0 - uu**2/cc2
                rr1 = k1*np.exp(-E1/TT)*(1.0 - l1); rr2 = k2*np.exp(-E2/TT)*(l1 - l2)
                ux = (((gamma - 1.0)/cc2)*(q1*rr1 - q2_abs*rr2)) / eta
                return np.array([+rh*ux/uu, -ux, +rh*uu*ux, -rr1/uu, -rr2/uu])

            n_grid = 2400
            t_grid = np.linspace(np.log(1e-7), np.log(1e-3), n_grid)
            xi0 = np.exp(t_grid[0]); dt = t_grid[1] - t_grid[0]
            y_st = np.zeros((n_grid, 5))
            y_st[0] = np.array([rho + (rho*u_x_s/u)*xi0, u - u_x_s*xi0, p + (rho*u*u_x_s)*xi0, l1_s - (r1/u)*xi0, l2_s - (r2/u)*xi0])
            for i in range(n_grid - 1):
                xi_i, xi_m, xi_n = np.exp(t_grid[i]), np.exp(t_grid[i]+0.5*dt), np.exp(t_grid[i+1])
                yi = y_st[i]
                k_1 = xi_i * steady_rhs_xi(yi)
                k_2 = xi_m * steady_rhs_xi(yi + 0.5*dt*k_1)
                k_3 = xi_m * steady_rhs_xi(yi + 0.5*dt*k_2)
                k_4 = xi_n * steady_rhs_xi(yi + dt*k_3)
                y_st[i+1] = yi + (dt/6.0)*(k_1 + 2*k_2 + 2*k_3 + k_4)

            def lin_mat(yv, xi_val, s_val):
                rh, uu, pp, l1, l2 = yv
                TT = pp/rh; cc2 = gamma*TT; eta = 1.0 - uu**2/cc2
                rr1 = k1*np.exp(-E1/TT)*(1.0 - l1); rr2 = k2*np.exp(-E2/TT)*(l1 - l2)
                ux = (((gamma - 1.0)/cc2)*(q1*rr1 - q2_abs*rr2)) / eta
                rhx = -rh*ux/uu; px = -rh*uu*ux; l1x = rr1/uu; l2x = rr2/uu
                Al = np.array([[uu, rh, 0, 0, 0], [0, uu, 1/rh, 0, 0], [0, rh*cc2, uu, 0, 0], [0, 0, 0, uu, 0], [0, 0, 0, 0, uu]])
                JA = np.array([[ux, rhx, 0, 0, 0], [-px/rh**2, ux, 0, 0, 0], [0, px, gamma*ux, 0, 0], [0, l1x, 0, 0, 0], [0, l2x, 0, 0, 0]])
                d1r = rr1*(-E1/pp); d1p = rr1*(E1*rh/pp**2); d1l = -k1*np.exp(-E1/TT)
                d2r = rr2*(-E2/pp); d2p = rr2*(E2*rh/pp**2); d2l1 = +k2*np.exp(-E2/TT); d2l2 = -d2l1
                JS = np.zeros((5, 5))
                JS[2, :] = [g1*((q1*rr1 - q2_abs*rr2) + rh*(q1*d1r - q2_abs*d2r)), 0,
                            g1*rh*(q1*d1p - q2_abs*d2p), g1*rh*(q1*d1l - q2_abs*d2l1), g1*rh*(-q2_abs*d2l2)]
                JS[3, :] = [d1r, 0, d1p, d1l, 0]; JS[4, :] = [d2r, 0, d2p, d2l1, d2l2]
                return xi_val * np.linalg.solve(Al, s_val*np.eye(5) + JA - JS)

            print(f"\n  [Direct 5x5 ODE Integration toward horizon xi: 1e-3 -> 1e-7 on '{label}']:")
            for s_val in [0.0, 0.2, 0.5]:
                rh0, uu0, pp0 = y_st[-1, 0], y_st[-1, 1], y_st[-1, 2]
                cc0 = np.sqrt(gamma * pp0 / rh0)
                z = np.array([0.5/(cc0**2), -0.5/(rh0*cc0), 0.5, 0.0, 0.0], dtype=float)
                psi_v, xi_v = [], []
                for i in range(n_grid - 1, 0, -1):
                    M_i = lin_mat(y_st[i], np.exp(t_grid[i]), s_val)
                    M_n = lin_mat(y_st[i-1], np.exp(t_grid[i-1]), s_val)
                    h = -dt
                    z = np.linalg.solve(np.eye(5) - 0.5*h*M_n, (np.eye(5) + 0.5*h*M_i) @ z)
                    rh, uu, pp = y_st[i-1, 0], y_st[i-1, 1], y_st[i-1, 2]
                    psi_v.append(abs(z[2] - rh * np.sqrt(gamma*pp/rh) * z[1]))
                    xi_v.append(np.exp(t_grid[i-1]))
                slope_emp = np.polyfit(np.log(xi_v[-500:]), np.log(psi_v[-500:]), 1)[0]
                r_pred = -1.0 - (s_val - mu_chem) / kappa_s
                err_ode = abs(slope_emp - r_pred)
                assert err_ode < 2e-3, f"Direct ODE slope mismatch: {err_ode}"
                print(f"    s={s_val:4.2f} | empirical d(ln|psi_-|)/d(ln xi) = {slope_emp:+.6f} "
                      f"| exact r_Frob = {r_pred:+.6f} (err {err_ode:.2e})")

    # Five physically distinct benchmark regimes (all globally realizable shock-to-saddle solutions):
    run_and_verify("SN Ia photodis (E2>>E1)", 4.0/3.0, 15.0,  7.5, 0.35,  1.0,  8.0)
    run_and_verify("State-indep (E1=E2=0)",   1.4,     15.0,  7.5, 0.45,  0.0,  0.0)
    run_and_verify("Moderate E1 (below L2)",  1.4,     15.0,  7.5, 0.45,  5.0,  0.0)
    run_and_verify("High E1 (L2 CROSSOVER!)", 1.4,     15.0, 11.0, 0.25, 10.0,  0.0, do_direct_ode=True)
    run_and_verify("Stiff HE (deep L2!)",     5.0/3.0, 15.0, 12.0, 0.20, 12.0,  0.0)

    # --- 4B: Exact 5x5 Verification of Composition-Dependent Sound Speed (b_* != 0) ---
    # Variable adiabatic index gamma(lam1, lam2) = g0 + g1_c*lam1 + g2_c*lam2
    # Exact b_* = (d(eta)/dlam_i)_{p,v,*} r_{i,*} = (g1_c*r1 + g2_c*r2) / gamma_*
    # Exact kappa_* = G_* u_{x,*} - 0.5*b_*
    # Exact 5x5 Frobenius exponent: r_Frob(s) = -1 - (s - mu_chem + 0.5*b_*) / kappa_* = -(s + G_* u_{x,*} - mu_chem)/kappa_*
    # And s_Linf = mu_chem - (kappa_* + 0.5*b_*) > 0 IFF G_* alpha_chem + b_* mu_chem < 0!
    print("\n[4B] Exact 5x5 Verification of Composition-Dependent Sound Speed (b_* != 0, variable gamma(lam)):")
    print("     Testing r_Frob(s) = -1 - (s - mu_chem + 0.5*b_*)/kappa_* and s_Linf > 0 when |b_*|*mu > G_* alpha_chem!")
    for label_b, g1_c, g2_c, theta1_b, q1_b, l2_val, expect_b_pos, expect_s_pos in [
        ("b_* > 0 (gamma rises)",       +0.05, +0.05,  4.0, 15.0, 0.15, True,  False),
        ("b_* < 0 (s_Linf < 0 still)",  -0.05, -0.05,  4.0, 15.0, 0.15, False, False),
        ("b_* < 0 (s_Linf > 0 CROSS!)", -0.35, -0.10, 15.0, 20.0, 0.45, False, True),
    ]:
        g_star = 1.4; rho = 1.0; p = 2.0; T = p / rho; c = np.sqrt(g_star * T); u = c
        G_s = 0.5 * (g_star + 1.0)
        l1_s, l2_s = 0.65, l2_val
        q2_b = 8.0
        g0_c = g_star - g1_c * l1_s - g2_c * l2_s
        E1_b = theta1_b * T; E2_b = 0.0
        def q_effs(Tv, gv):
            q1e = q1_b + g1_c * Tv / ((gv - 1.0)**2)
            q2e = q2_b - g2_c * Tv / ((gv - 1.0)**2)
            return q1e, q2e

        q1e_s, q2e_s = q_effs(T, g_star)
        kf1_b = 1.0
        r1_s = kf1_b * (1.0 - l1_s)
        r2_s = (q1e_s / q2e_s) * r1_s
        kf2_b = r2_s / (l1_s - l2_s)
        k1_b = kf1_b * np.exp(E1_b / T); k2_b = kf2_b
        b_star = (g1_c * r1_s + g2_c * r2_s) / g_star

        def F_src(rh, pp, l1, l2):
            gv = g0_c + g1_c * l1 + g2_c * l2
            Tv = pp / rh
            q1e, q2e = q_effs(Tv, gv)
            rr1 = k1_b * np.exp(-E1_b / Tv) * (1.0 - l1)
            rr2 = k2_b * (l1 - l2)
            return rh * (gv - 1.0) * (q1e * rr1 - q2e * rr2)

        assert abs(F_src(rho, p, l1_s, l2_s)) < 1e-13
        eps = 1e-7
        dF_drh = (F_src(rho+eps, p, l1_s, l2_s) - F_src(rho-eps, p, l1_s, l2_s)) / (2*eps)
        dF_dp  = (F_src(rho, p+eps, l1_s, l2_s) - F_src(rho, p-eps, l1_s, l2_s)) / (2*eps)
        dF_dl1 = (F_src(rho, p, l1_s+eps, l2_s) - F_src(rho, p, l1_s-eps, l2_s)) / (2*eps)
        dF_dl2 = (F_src(rho, p, l1_s, l2_s+eps) - F_src(rho, p, l1_s, l2_s-eps)) / (2*eps)

        mu_c = 0.5 * dF_dp + (0.5 / c**2) * dF_drh
        alpha_c = -(dF_dl1 * r1_s + dF_dl2 * r2_s) / (rho * c**2)
        assert alpha_c > 0.0, f"alpha_chem <= 0 in b_* test: {alpha_c}"

        X_s = 0.25 * ((2.0*mu_c + b_star) + np.sqrt((2.0*mu_c + b_star)**2 + 8.0*G_s*alpha_c))
        u_x_s = X_s / G_s
        kappa_s = X_s - 0.5 * b_star
        assert kappa_s > 0.0 and kappa_s > mu_c, "kappa_* > mu_chem should still hold!"
        crit_Linf = G_s * alpha_c + b_star * mu_c
        s_Linf_pred = mu_c - (kappa_s + 0.5 * b_star)

        xi = 1e-8
        rh_l = rho + (rho*u_x_s/u)*xi; u_l = u - u_x_s*xi; p_l = p + (rho*u*u_x_s)*xi
        l1_l = l1_s - (r1_s/u)*xi; l2_l = l2_s - (r2_s/u)*xi
        g_l = g0_c + g1_c*l1_l + g2_c*l2_l; T_l = p_l/rh_l; c_l = np.sqrt(g_l*T_l); eta_l = 1.0 - (u_l/c_l)**2
        ux_l = (F_src(rh_l, p_l, l1_l, l2_l) / (rh_l * c_l**2)) / eta_l
        rhx_l = -rh_l*ux_l/u_l; px_l = -rh_l*u_l*ux_l
        r1_l = k1_b*np.exp(-E1_b/T_l)*(1.0 - l1_l); r2_l = k2_b*(l1_l - l2_l)
        l1x_l = r1_l/u_l; l2x_l = r2_l/u_l

        A = np.array([[u_l, rh_l, 0, 0, 0], [0, u_l, 1/rh_l, 0, 0], [0, g_l*p_l, u_l, 0, 0],
                      [0, 0, 0, u_l, 0], [0, 0, 0, 0, u_l]])
        J_Ay = np.array([[ux_l, rhx_l, 0, 0, 0], [-px_l/rh_l**2, ux_l, 0, 0, 0],
                         [0, px_l, g_l*ux_l, g1_c*p_l*ux_l, g2_c*p_l*ux_l],
                         [0, l1x_l, 0, 0, 0], [0, l2x_l, 0, 0, 0]])
        J_S = np.zeros((5, 5))
        J_S[2, 0] = (F_src(rh_l+eps, p_l, l1_l, l2_l) - F_src(rh_l-eps, p_l, l1_l, l2_l)) / (2*eps)
        J_S[2, 2] = (F_src(rh_l, p_l+eps, l1_l, l2_l) - F_src(rh_l, p_l-eps, l1_l, l2_l)) / (2*eps)
        J_S[2, 3] = (F_src(rh_l, p_l, l1_l+eps, l2_l) - F_src(rh_l, p_l, l1_l-eps, l2_l)) / (2*eps)
        J_S[2, 4] = (F_src(rh_l, p_l, l1_l, l2_l+eps) - F_src(rh_l, p_l, l1_l, l2_l-eps)) / (2*eps)
        J_S[3, :] = [r1_l*(-E1_b/p_l), 0, r1_l*(E1_b*rh_l/p_l**2), -k1_b*np.exp(-E1_b/T_l), 0]
        J_S[4, :] = [0, 0, 0, +k2_b, -k2_b]

        M_xi = xi * np.linalg.solve(A, J_Ay - J_S)
        eig0 = sorted(np.linalg.eigvals(M_xi), key=lambda z: abs(z), reverse=True)[0].real
        r0_pred = -1.0 - (-mu_c + 0.5 * b_star) / kappa_s
        err_b = abs(eig0 - r0_pred)
        assert err_b < 5e-5, f"b_* != 0 5x5 Frobenius error: {err_b}"
        assert (b_star > 0.0) == expect_b_pos, f"Unexpected b_* sign: {b_star}"
        assert (s_Linf_pred > 0.0) == expect_s_pos and (eig0 > 0.0) == expect_s_pos, f"Unexpected s_Linf sign: {s_Linf_pred}, eig={eig0}"
        assert (s_Linf_pred > 0.0) == (crit_Linf < 0.0), "Sign equivalence of s_Linf and G*alpha + b*mu failed!"
        print(f"  {label_b:27s} | b*={b_star:+.4f}, mu={mu_c:+.4f}, k*={kappa_s:.4f} "
              f"| G*a+b*mu={crit_Linf:+.4f} | r(0)={eig0:+.6f} (pred {r0_pred:+.6f}, err={err_b:.1e}) | s_Linf={s_Linf_pred:+.4f}")


# ==============================================================================
# 5. DIMENSIONAL PHYSICAL ESTIMATES FOR CROSS-DOMAIN PREDICTIONS
# ==============================================================================

def check_5_physical_estimates():
    print("\n" + "=" * 88)
    print("CHECK 5: ORDER-OF-MAGNITUDE DIMENSIONAL ESTIMATES OF ACOUSTIC SURFACE GRAVITY kappa_*")
    print("=" * 88)
    G_he = 1.9; sigma_he = 0.14; D_he = 7980.0; c_he = 5880.0; k_he = 1.0e7
    for K_he in [5.0, 20.0, 50.0]:
        kappa_he_1 = np.sqrt(0.5 * G_he * k_he * (D_he - c_he) * K_he)
        kappa_he_23 = np.sqrt(G_he / 3.0) * (sigma_he**0.25) * (k_he**0.75) * (((D_he - c_he) * K_he)**0.25)
        print(f"  [Condensed HE / DND]  K={K_he:4.0f} m^-1 | nu=1: kappa_*={kappa_he_1:.3e} s^-1 (1/k={1e9/kappa_he_1:6.1f} ns) "
              f"| nu=2/3: kappa_*={kappa_he_23:.3e} s^-1 (1/k={1e9/kappa_he_23:5.1f} ns)")

    G_rde = 1.125; D_rde = 2000.0; c_rde = 1100.0; k_rde = 2.0e5; K_rde = 10.0
    kappa_rde = np.sqrt(0.5 * G_rde * k_rde * (D_rde - c_rde) * K_rde)
    print(f"  [RDE Annulus H2-air]  K={K_rde:4.0f} m^-1 | kappa_* = {kappa_rde:.3e} s^-1 | peeling time 1/kappa_* = {1e6/kappa_rde:.2f} us")

    c_sn = 7.5e6
    for l_path in [1e-3, 1e-2, 1e-1]:
        kappa_sn = 0.2 * c_sn / l_path
        print(f"  [Type Ia SN C-O path] l*={l_path*100:5.1f} cm | kappa_* ~ {kappa_sn:.3e} s^-1 | peeling time 1/kappa_* ~ {1e9/kappa_sn:.1f} ns")

if __name__ == "__main__":
    check_1_multi_eos()
    check_2_nu_phase_transition_and_4x4()
    check_3_curved_dsd()
    check_4_pathological_5x5_and_l2_crossover()
    check_5_physical_estimates()
    print("\n" + "=" * 88)
    print("ALL VERIFICATION CHECKS AND ASSERTIONS PASSED SUCCESSFULLY!")
    print("=" * 88)
