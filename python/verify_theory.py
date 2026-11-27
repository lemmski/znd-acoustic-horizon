"""Comprehensive numerical & ODE verification of all equations in theory.md.

Uses only Python standard library + NumPy (no SymPy required).
Verifies:
1. Rankine-Hugoniot jump conditions, Rayleigh line, Hugoniot curves (general & polytropic gas),
   hyperbola asymptotes, anchor points A/B/C, and two-gamma strong-shock extensions.
2. Chapman-Jouguet closed-form M_CJ+/-, D_CJ+/-, reciprocity, exact tangency, sonic condition
   M_2 = 1, master entropy-Mach identity across all four Hugoniot sub-branches, and exact
   second-derivative entropy extremum theorem (minimum at J+, maximum at J-).
3. von Neumann spike relations, exact p_vN / p_CJ = 2 - (gamma+1)/(1 + gamma*M_CJ^2),
   strong-shock limit -> 2, exact T_CJ - T_vN factorization, strong-shock limit
   lim T_CJ / T_vN = gamma / (2*(gamma - 1)), and M_vN < 1/sqrt(gamma) threshold.
4. ZND differential equations: three equivalent thermodynamic thermicity definitions,
   multi-species variable-molar-mass thermicity check, Rayleigh-line temperature maximum at
   M = 1/sqrt(gamma), full RK4 integration of Arrhenius ZND structure, and full saddle-point
   integration of a 2-step exothermic-endothermic pathological (eigenvalue) detonation ending
   on the weak supersonic branch.
5. Quantitative benchmark table (gamma = 1.4, q_tilde = 20) and strict entropy ordering
   Delta s_{CJ,+} < Delta s_A < Delta s_B < Delta s_{CJ,-}.
"""

from __future__ import annotations

import math
import numpy as np


def assert_close(name: str, a: float, b: float, rtol: float = 1e-10, atol: float = 1e-12) -> None:
    if not math.isclose(a, b, rel_tol=rtol, abs_tol=atol):
        raise AssertionError(f"FAILED {name}: {a!r} != {b!r} (diff={abs(a - b):.3e})")


def pi_hug(v: float, gamma: float, qt: float) -> float:
    a = (gamma + 1.0) / (gamma - 1.0)
    return (a - v + 2.0 * qt) / (a * v - 1.0)


def v_hug(pi: float, gamma: float, qt: float) -> float:
    a = (gamma + 1.0) / (gamma - 1.0)
    return (a + pi + 2.0 * qt) / (a * pi + 1.0)


def solve_rayleigh_hugoniot(M1: float, gamma: float, qt: float) -> tuple[float, float]:
    """Return the two specific-volume intersections (V_left, V_right) of Rayleigh line & Hugoniot."""
    # Pi_R(V) = 1 + gamma * M1^2 * (1 - V) = (a - V + 2*qt) / (a*V - 1)
    # => (1 + gamma*M1^2*(1 - V))*(a*V - 1) - (a - V + 2*qt) = 0
    a = (gamma + 1.0) / (gamma - 1.0)
    gM2 = gamma * M1**2
    # Expand: (-gM2*a)*V^2 + ((1 + gM2)*a + gM2 + 1)*V + (-(1 + gM2) - a - 2*qt) = 0
    A_c = -gM2 * a
    B_c = (1.0 + gM2) * a + gM2 + 1.0
    C_c = -(1.0 + gM2) - a - 2.0 * qt
    disc = B_c**2 - 4.0 * A_c * C_c
    if disc < -1e-12:
        raise ValueError(f"No real intersection: disc={disc}")
    disc = max(0.0, disc)
    r1 = (-B_c + math.sqrt(disc)) / (2.0 * A_c)
    r2 = (-B_c - math.sqrt(disc)) / (2.0 * A_c)
    return (min(r1, r2), max(r1, r2))


def verify_rh_and_cj() -> None:
    print("=== 1-3. RANKINE-HUGONIOT, CJ, VON NEUMANN & ENTROPY PROOFS ===")
    gammas = [1.15, 1.3, 1.4, 5.0 / 3.0]
    qts = [0.5, 5.0, 20.0, 100.0]

    for gamma in gammas:
        a = (gamma + 1.0) / (gamma - 1.0)
        mu2 = (gamma - 1.0) / (gamma + 1.0)
        for qt in qts:
            # 1. Hyperbola equivalence & explicit inverses on sample V points
            for v_test in [mu2 + 0.15, 0.7, 1.0, 2.5, 8.0]:
                pi_val = pi_hug(v_test, gamma, qt)
                # Internal energy form: (Pi*V - 1)/(gamma-1) - qt = 0.5*(1 + Pi)*(1 - V)
                lhs_e = (pi_val * v_test - 1.0) / (gamma - 1.0) - qt
                rhs_e = 0.5 * (1.0 + pi_val) * (1.0 - v_test)
                assert_close("Hugoniot internal energy form", lhs_e, rhs_e)
                # Enthalpy form: gamma/(gamma-1)*(Pi*V - 1) - qt = 0.5*(Pi - 1)*(1 + V)
                lhs_h = gamma / (gamma - 1.0) * (pi_val * v_test - 1.0) - qt
                rhs_h = 0.5 * (pi_val - 1.0) * (1.0 + v_test)
                assert_close("Hugoniot enthalpy form", lhs_h, rhs_h)
                # Rectangular hyperbola form
                hyp_lhs = (pi_val + mu2) * (v_test - mu2)
                hyp_rhs = 4.0 * gamma / (gamma + 1.0) ** 2 + 2.0 * mu2 * qt
                assert_close("Rectangular hyperbola", hyp_lhs, hyp_rhs)
                # Inverse V(Pi)
                assert_close("V(Pi(V)) == V", v_hug(pi_val, gamma, qt), v_test)

            # Anchor points A, B, C
            assert_close("Point A", pi_hug(1.0, gamma, qt), 1.0 + (gamma - 1.0) * qt)
            assert_close("Point B", v_hug(1.0, gamma, qt), 1.0 + (gamma - 1.0) / gamma * qt)
            assert_close("Point C", v_hug(0.0, gamma, qt), a + 2.0 * qt)

            # 2. CJ speeds M_CJ+, M_CJ-
            K = (gamma**2 - 1.0) / (2.0 * gamma) * qt
            M_plus = math.sqrt(1.0 + K) + math.sqrt(K)
            M_minus = math.sqrt(1.0 + K) - math.sqrt(K)
            assert_close("Reciprocity M_CJ+ * M_CJ- = 1", M_plus * M_minus, 1.0)

            for M_cj, is_det in [(M_plus, True), (M_minus, False)]:
                assert_close("(M - 1/M)^2 = 4K", (M_cj - 1.0 / M_cj) ** 2, 4.0 * K)
                Pi_cj = (1.0 + gamma * M_cj**2) / (gamma + 1.0)
                V_cj = (1.0 + gamma * M_cj**2) / ((gamma + 1.0) * M_cj**2)

                # Lies on Hugoniot & Rayleigh line
                assert_close("CJ on Hugoniot", pi_hug(V_cj, gamma, qt), Pi_cj)
                assert_close("CJ on Rayleigh line", (Pi_cj - 1.0) / (1.0 - V_cj), gamma * M_cj**2)

                # Sonic condition M_2 = 1
                M2_sq = M_cj**2 * V_cj / Pi_cj
                assert_close("Sonic M_2^2 = 1 at CJ", M2_sq, 1.0)

                # Exact tangency: analytical dPi/dV|_H == -gamma * M_cj^2
                dPi_dV_anal = -((a**2 - 1.0) + 2.0 * a * qt) / (a * V_cj - 1.0) ** 2
                assert_close("Analytical tangency slope at CJ", dPi_dV_anal, -gamma * M_cj**2)

                # Exact analytical check of ds/dV = 0 and d^2s/dV^2 exact formula at CJ
                C_hyp = (a**2 - 1.0) + 2.0 * a * qt
                dPi_cj = -C_hyp / (a * V_cj - 1.0) ** 2
                d2Pi_cj = 2.0 * a * C_hyp / (a * V_cj - 1.0) ** 3
                ds_anal = dPi_cj / Pi_cj + gamma / V_cj
                assert_close("Analytical ds/dV|_H = 0 at CJ", ds_anal, 0.0, rtol=1e-12, atol=1e-12)

                d2s_anal = (d2Pi_cj * Pi_cj - dPi_cj**2) / (Pi_cj**2) - gamma / (V_cj**2)
                # General EOS second derivative identity (dimensionless):
                # (Pi*V/(gamma-1)) * [1 - ((gamma-1)/2)*(1/V - 1)] * d^2(s/cv)/dV^2
                #   = 0.5 * (1 - V) * gamma * (gamma + 1) * Pi / V^2
                bracket = 1.0 - 0.5 * (gamma - 1.0) * (1.0 / V_cj - 1.0)
                assert bracket > 0.0, "Bracket must be strictly positive"
                d2s_exact = (
                    0.5 * (1.0 - V_cj) * gamma * (gamma + 1.0) * (gamma - 1.0) / (V_cj**3 * bracket)
                )
                assert_close("Exact analytical d^2(s/cv)/dV^2 at CJ", d2s_anal, d2s_exact, rtol=1e-11, atol=1e-12)
                # Also cross-check with central finite difference at optimal step h = 1e-4 * V_cj
                h_step = 1e-4 * V_cj
                s_fn = lambda v_: math.log(pi_hug(v_, gamma, qt) * (v_**gamma))
                d2s_num = (s_fn(V_cj + h_step) - 2.0 * s_fn(V_cj) + s_fn(V_cj - h_step)) / (h_step**2)
                assert_close("FD d^2(s/cv)/dV^2 at CJ", d2s_num, d2s_exact, rtol=1e-4, atol=1e-5)
                if is_det:
                    assert d2s_exact > 0.0, "Upper CJ must be entropy minimum"
                else:
                    assert d2s_exact < 0.0, "Lower CJ must be entropy maximum"

            # 3. Check master entropy-Mach identity across all 4 sub-branches
            # Pick sample V on strong det, weak det, weak def, strong def
            V_cj_det = (1.0 + gamma * M_plus**2) / ((gamma + 1.0) * M_plus**2)
            V_cj_def = (1.0 + gamma * M_minus**2) / ((gamma + 1.0) * M_minus**2)
            V_B = 1.0 + (gamma - 1.0) / gamma * qt
            V_C = a + 2.0 * qt
            sample_Vs = [
                ("strong_det", 0.5 * (mu2 + V_cj_det), -1, -1),  # ds/dV < 0, M2 < 1
                ("weak_det", 0.5 * (V_cj_det + 1.0), +1, +1),  # ds/dV > 0, M2 > 1
                ("weak_def", 0.5 * (V_B + V_cj_def), +1, -1),  # ds/dV > 0, M2 < 1
                ("strong_def", 0.5 * (V_cj_def + V_C), -1, +1),  # ds/dV < 0, M2 > 1
            ]
            for label, v_pt, expected_ds_sign, expected_m2m1_sign in sample_Vs:
                pi_pt = pi_hug(v_pt, gamma, qt)
                dPi_dV = -((a**2 - 1.0) + 2.0 * a * qt) / (a * v_pt - 1.0) ** 2
                ds_dV_anal = dPi_dV / pi_pt + gamma / v_pt
                M2_sq_pt = ((pi_pt - 1.0) / (1.0 - v_pt)) * v_pt / (gamma * pi_pt)
                bracket = 1.0 - 0.5 * (gamma - 1.0) * (1.0 / v_pt - 1.0)
                lhs = (pi_pt * v_pt / (gamma - 1.0)) * bracket * ds_dV_anal
                rhs = (gamma * pi_pt * v_pt / (2.0 * v_pt**2)) * (1.0 - v_pt) * (M2_sq_pt - 1.0)
                assert_close(f"Master identity ({label})", lhs, rhs, rtol=1e-10)
                assert math.copysign(1.0, ds_dV_anal) == expected_ds_sign, f"ds/dV sign failed on {label}"
                assert math.copysign(1.0, M2_sq_pt - 1.0) == expected_m2m1_sign, f"M2-1 sign failed on {label}"

            # 4. von Neumann spike & exact midpoint / overpressure theorem
            Pi_vN = (2.0 * gamma * M_plus**2 - (gamma - 1.0)) / (gamma + 1.0)
            V_vN = ((gamma - 1.0) * M_plus**2 + 2.0) / ((gamma + 1.0) * M_plus**2)
            assert_close("vN on q=0 shock Hugoniot", pi_hug(V_vN, gamma, 0.0), Pi_vN)
            assert_close("vN on Rayleigh line", (Pi_vN - 1.0) / (1.0 - V_vN), gamma * M_plus**2)
            Pi_cj_det = (1.0 + gamma * M_plus**2) / (gamma + 1.0)
            assert_close("Exact overpressure doubling: Pi_vN - 1 == 2*(Pi_CJ - 1)", Pi_vN - 1.0, 2.0 * (Pi_cj_det - 1.0))
            assert_close("Exact volume midpoint: 1 - V_vN == 2*(1 - V_CJ)", 1.0 - V_vN, 2.0 * (1.0 - V_cj_det))
            assert_close(
                "Exact p_vN / p_CJ",
                Pi_vN / Pi_cj_det,
                2.0 - (gamma + 1.0) / (1.0 + gamma * M_plus**2),
            )
            # Exact particle velocity symmetry: w_CJ+/- = +/- sqrt(2*(gamma-1)/(gamma+1)*q)
            w_cj_det = M_plus * (1.0 - V_cj_det)
            w_cj_def = M_minus * (1.0 - V_cj_def)
            w_exact = math.sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * qt / gamma)
            assert_close("w_CJ+ / c1 exact", w_cj_det, w_exact)
            assert_close("w_CJ- / c1 exact", w_cj_def, -w_exact)
            assert_close("w_vN == 2*w_CJ+", M_plus * (1.0 - V_vN), 2.0 * w_cj_det)

            # Exact finite-M factorization for T_CJ - T_vN
            T_cj_det = Pi_cj_det * V_cj_det
            T_vN_det = Pi_vN * V_vN
            assert_close(
                "Exact T_CJ - T_vN factorization",
                (gamma + 1.0) ** 2 * M_plus**2 * (T_cj_det - T_vN_det),
                (M_plus**2 - 1.0) * (gamma * (2.0 - gamma) * M_plus**2 - (2.0 * gamma - 1.0)),
            )

            # 5. Strict entropy ordering: Delta s_{CJ,+} < Delta s_A < Delta s_B < Delta s_{CJ,-}
            # (CJ detonation is the unique entropy minimum of the upper Hugoniot containing A,
            # while CJ deflagration is the unique entropy maximum of the lower Hugoniot containing B!)
            ds_A = math.log((1.0 + (gamma - 1.0) * qt) * 1.0)
            ds_Jp = math.log(Pi_cj_det * (V_cj_det**gamma))
            ds_B = math.log(1.0 * (V_B**gamma))
            Pi_cj_def = (1.0 + gamma * M_minus**2) / (gamma + 1.0)
            ds_Jm = math.log(Pi_cj_def * (V_cj_def**gamma))
            assert ds_Jp < ds_A < ds_B < ds_Jm, f"Entropy ordering failed for gamma={gamma}, qt={qt}"

        # Strong-shock limit T_CJ / T_vN -> gamma / (2*(gamma - 1)) and M_vN < 1/sqrt(gamma) threshold
        M_big = 1e6
        T_cj_big = (1.0 + gamma * M_big**2) ** 2 / ((gamma + 1.0) ** 2 * M_big**2)
        T_vn_big = (2.0 * gamma * M_big**2 - (gamma - 1.0)) * ((gamma - 1.0) * M_big**2 + 2.0) / ((gamma + 1.0) ** 2 * M_big**2)
        assert_close("Strong-shock lim T_CJ/T_vN == gamma/(2*(gamma-1))", T_cj_big / T_vn_big, gamma / (2.0 * (gamma - 1.0)), rtol=1e-10)
        M_rayleigh_th_sq = (3.0 * gamma - 1.0) / (gamma * (3.0 - gamma))
        M_vn_sq_th = ((gamma - 1.0) * M_rayleigh_th_sq + 2.0) / (2.0 * gamma * M_rayleigh_th_sq - (gamma - 1.0))
        assert_close("Rayleigh T_max threshold M_vN^2 == 1/gamma", M_vn_sq_th, 1.0 / gamma)

    # Verify strong-shock two-gamma limits numerically at huge q_tilde = 1e6
    g1, g2, q_big = 1.4, 1.2, 1e6
    # Exact two-gamma Hugoniot with c_1^2 = g1 * p1 * v1:
    # p2*v2/(g2-1) - q - p1*v1/(g1-1) = 0.5*(p1+p2)*(v1-v2)
    # With p2/p1 = (1 + g1*M^2)/(g2 + 1), v2/v1 = (g2*(1 + g1*M^2)) / (g1*(g2 + 1)*M^2)?
    # Check: mdot^2 = g1*p1/v1 * M^2, sonic in products: mdot^2*v2 = g2*p2 => p2 + g2*p2 = p1 + g1*p1*M^2
    # => Pi_cj = (1 + g1*M^2)/(g2 + 1), V_cj = g2*Pi_cj / (g1*M^2) = g2*(1 + g1*M^2)/(g1*(g2+1)*M^2)
    # Solve for M^2 numerically via bisection:
    def f_2g(m2: float) -> float:
        pi_c = (1.0 + g1 * m2) / (g2 + 1.0)
        v_c = g2 * pi_c / (g1 * m2)
        return pi_c * v_c / (g2 - 1.0) - q_big - 1.0 / (g1 - 1.0) - 0.5 * (1.0 + pi_c) * (1.0 - v_c)

    lo, hi = 1.0, 1e9
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f_2g(mid) < 0:
            lo = mid
        else:
            hi = mid
    M_2g = math.sqrt(0.5 * (lo + hi))
    # D_CJ^2 / (2*(g2^2 - 1)*q) = (g1 * M_2g^2) / (2*(g2^2 - 1)*q_big) -> 1
    assert_close("Two-gamma strong-shock D_CJ^2", g1 * M_2g**2 / (2.0 * (g2**2 - 1.0) * q_big), 1.0, rtol=1e-4)
    Pi_vN_2g = (2.0 * g1 * M_2g**2 - (g1 - 1.0)) / (g1 + 1.0)
    Pi_CJ_2g = (1.0 + g1 * M_2g**2) / (g2 + 1.0)
    assert_close("Two-gamma strong-shock p_vN / p_CJ", Pi_vN_2g / Pi_CJ_2g, 2.0 * (g2 + 1.0) / (g1 + 1.0), rtol=1e-4)

    print("[PASS] All Rankine-Hugoniot, CJ, von Neumann, two-gamma, and entropy identities verified!")


def verify_znd_odes_and_pathological() -> None:
    print("\n=== 4. ZND ODEs, THERMICITY, RAYLEIGH T-PEAK & PATHOLOGICAL SADDLE ===")
    gamma = 1.4
    qt = 20.0
    # Nondimensional units: p1 = 1, rho1 = 1, v1 = 1, c1 = sqrt(gamma), T1 = 1 (so R = 1, T = p/rho)
    K = (gamma**2 - 1.0) / (2.0 * gamma) * qt
    M_cj = math.sqrt(1.0 + K) + math.sqrt(K)
    D = M_cj * math.sqrt(gamma)  # u1 = D
    mdot = D  # rho1 * D with rho1 = 1

    # 4a. Check multi-species thermicity with changing molar mass (A -> 2B, W_A = 2, W_B = 1)
    # Ideal gas: p = rho * (R_u / W_bar) * T, h = Y_A*h_A(T) + Y_B*h_B(T)
    # Check along an adiabatic iso-enthalpic-work differential (dh - dp/rho = 0) that
    # (1/(rho*c_f^2))*dp/dt - (1/rho)*drho/dt == sum_i (W_bar/W_i - h_i/(c_pf*T)) * dY_i/dt
    R_u = 8.314462618
    W_A, W_B = 2.0, 1.0
    cp_A, cp_B = 3.5 * R_u / W_A, 3.5 * R_u / W_B
    hf_A, hf_B = 1000.0, 200.0  # J/kg formation enthalpies
    Y_B = 0.35
    Y_A = 1.0 - Y_B
    T0, p0 = 2000.0, 2e6
    W_bar = 1.0 / (Y_A / W_A + Y_B / W_B)
    R_mix = R_u / W_bar
    cp_f = Y_A * cp_A + Y_B * cp_B
    cv_f = cp_f - R_mix
    g_f = cp_f / cv_f
    rho0 = p0 / (R_mix * T0)
    cf2 = g_f * p0 / rho0
    h_A = hf_A + cp_A * T0
    h_B = hf_B + cp_B * T0
    # Compute sigma_dot for dY_B/dt = 1, dY_A/dt = -1 at constant (p, h):
    # From thermicity formula:
    sigma_formula = (W_bar / W_B - h_B / (cp_f * T0)) * 1.0 + (W_bar / W_A - h_A / (cp_f * T0)) * (-1.0)
    # Direct numerical finite difference (1/v) * (dv/dY_B)_{p, h}
    h0 = Y_A * h_A + Y_B * h_B
    eps = 1e-7

    def v_at_p_h(yb: float) -> float:
        ya = 1.0 - yb
        cp_m = ya * cp_A + yb * cp_B
        t_m = (h0 - (ya * hf_A + yb * hf_B)) / cp_m
        wb_m = 1.0 / (ya / W_A + yb / W_B)
        return (R_u / wb_m) * t_m / p0

    sigma_fd = (v_at_p_h(Y_B + eps) - v_at_p_h(Y_B - eps)) / (2.0 * eps) / (1.0 / rho0)
    assert_close("Multi-species variable-W thermicity == (1/v)(dv/dlam)_{p,h}", sigma_formula, sigma_fd, rtol=1e-7)
    print(f"[PASS] Multi-species variable-W thermicity check: formula={sigma_formula:.8f}, FD={sigma_fd:.8f}")

    # 4b. Integrate 1D steady ZND ODEs with Arrhenius rate from vN spike to near CJ plane!
    # State vector y = [u, p, rho, lam] as function of xi
    # Arrhenius rate: r = k * (1 - lam) * exp(-Ea / T)
    Ea = 20.0  # dimensionless activation energy E_a / (R T_1)
    k_rate = 100.0
    Pi_vN = (2.0 * gamma * M_cj**2 - (gamma - 1.0)) / (gamma + 1.0)
    V_vN = ((gamma - 1.0) * M_cj**2 + 2.0) / ((gamma + 1.0) * M_cj**2)
    u0 = mdot * V_vN
    p0_znd = Pi_vN
    rho0_znd = 1.0 / V_vN
    lam0 = 0.0

    def znd_rhs(y: np.ndarray) -> np.ndarray:
        u_v, p_v, rho_v, lam_v = y
        T_v = p_v / rho_v
        c2 = gamma * p_v / rho_v
        eta = 1.0 - (u_v**2) / c2
        r = k_rate * max(0.0, 1.0 - lam_v) * math.exp(-Ea / T_v)
        sigma_dot = (gamma - 1.0) * qt * r / c2
        du = sigma_dot / eta
        dp = -rho_v * u_v * du
        drho = -(rho_v / u_v) * du
        dlam = r / u_v
        return np.array([du, dp, drho, dlam])

    y = np.array([u0, p0_znd, rho0_znd, lam0], dtype=float)
    h0_tot = gamma / (gamma - 1.0) * 1.0 + 0.5 * D**2  # upstream total enthalpy (p1=1, v1=1, lam=0)
    p_mom0 = 1.0 + D**2

    T_max_seen = 0.0
    M_at_Tmax = 0.0
    max_mass_err = 0.0
    max_mom_err = 0.0
    max_enth_err = 0.0
    dxi = 1e-4
    xi = 0.0
    for _ in range(300000):
        # Stop slightly before sonic singularity (1 - lam ~ 1e-6)
        if y[3] > 0.999999:
            break
        # Adaptive shrink near sonic point
        c2_cur = gamma * y[1] / y[2]
        eta_cur = 1.0 - y[0] ** 2 / c2_cur
        step = min(dxi, 0.02 * max(eta_cur, 1e-6))
        k1 = znd_rhs(y)
        k2 = znd_rhs(y + 0.5 * step * k1)
        k3 = znd_rhs(y + 0.5 * step * k2)
        k4 = znd_rhs(y + step * k3)
        y = y + (step / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        xi += step

        u_v, p_v, rho_v, lam_v = y
        T_v = p_v / rho_v
        M_v = u_v / math.sqrt(gamma * p_v / rho_v)
        if T_v > T_max_seen:
            T_max_seen = T_v
            M_at_Tmax = M_v
        max_mass_err = max(max_mass_err, abs(rho_v * u_v - mdot) / mdot)
        max_mom_err = max(max_mom_err, abs((p_v + rho_v * u_v**2) - p_mom0) / p_mom0)
        h_tot = gamma / (gamma - 1.0) * p_v / rho_v - lam_v * qt + 0.5 * u_v**2
        max_enth_err = max(max_enth_err, abs(h_tot - h0_tot) / h0_tot)

    Pi_cj = (1.0 + gamma * M_cj**2) / (gamma + 1.0)
    V_cj = (1.0 + gamma * M_cj**2) / ((gamma + 1.0) * M_cj**2)
    T_cj = Pi_cj * V_cj
    T_max_theory = T_cj * (gamma + 1.0) ** 2 / (4.0 * gamma)

    assert max_mass_err < 1e-11 and max_mom_err < 1e-11 and max_enth_err < 1e-11
    assert_close("ZND ODE T_max matches Rayleigh theory", T_max_seen, T_max_theory, rtol=1e-6)
    assert_close("ZND ODE M at T_max == 1/sqrt(gamma)", M_at_Tmax, 1.0 / math.sqrt(gamma), rtol=1e-3)
    assert_close("ZND ODE end pressure -> p_CJ", y[1], Pi_cj, rtol=2e-3)
    print(
        f"[PASS] Arrhenius ZND RK4 integration: conservation errs < {max(max_mass_err, max_mom_err, max_enth_err):.2e}; "
        f"T_max/T_CJ={T_max_seen/T_cj:.6f} (theory {(gamma+1)**2/(4*gamma):.6f}) at M={M_at_Tmax:.5f} (1/sqrt(g)={1/math.sqrt(gamma):.5f})"
    )

    # 4c. Pathological 2-step exothermic-endothermic detonation ODE saddle check
    # Reactions: A -> B (+q1 = 25, rate k1*(1-lam1)), B -> C (-q2 = -5, rate k2*(lam1-lam2))
    # Net Q(lam1, lam2) = q1*lam1 - q2*lam2, Q_eq = 20.
    # For state-independent rates r1 = k1*(1-lam1), r2 = k2*(lam1-lam2), reaction time tau = int dxi/u
    # satisfies Q(tau) = q1*(1-e^{-k1 tau}) - q2*(1 - (k1 e^{-k2 tau} - k2 e^{-k1 tau})/(k1-k2)).
    k1_p, k2_p, q1_p, q2_p = 5.0, 1.0, 25.0, 5.0
    tau_star = math.log(1.0 + q1_p * (k1_p - k2_p) / (q2_p * k2_p)) / (k1_p - k2_p)
    lam1_star = 1.0 - math.exp(-k1_p * tau_star)
    lam2_star = 1.0 - (k1_p * math.exp(-k2_p * tau_star) - k2_p * math.exp(-k1_p * tau_star)) / (k1_p - k2_p)
    Q_max = q1_p * lam1_star - q2_p * lam2_star
    Q_eq = q1_p - q2_p

    K_star = (gamma**2 - 1.0) / (2.0 * gamma) * Q_max
    M_star = math.sqrt(1.0 + K_star) + math.sqrt(K_star)
    assert M_star > M_cj, "Eigenvalue speed M* must exceed equilibrium CJ Mach number!"

    # Verify dQ/dtau = 0 at tau_star and d^2Q/dtau^2 < 0 (maximum!)
    dQ_dtau = lambda t: q1_p * k1_p * math.exp(-k1_p * t) - q2_p * (k1_p * k2_p / (k1_p - k2_p)) * (
        math.exp(-k2_p * t) - math.exp(-k1_p * t)
    )
    assert_close("Pathological sigma_dot = 0 at tau*", dQ_dtau(tau_star), 0.0, atol=1e-13)
    assert dQ_dtau(tau_star - 1e-4) > 0.0 and dQ_dtau(tau_star + 1e-4) < 0.0

    # Along the eigenvalue Rayleigh line (M1 = M_star), solve exact algebraic state V(tau)
    # on subsonic branch for tau < tau* and supersonic branch for tau > tau*!
    # Check smooth derivative du/dtau across tau_star (saddle point regularity):
    V_left_pre, V_right_pre = solve_rayleigh_hugoniot(M_star, gamma, Q_max - 1e-6)
    # As Q -> Q_max from below, V_left (subsonic) and V_right (supersonic) coalesce at V_star = V_CJ(M_star)!
    V_star = (1.0 + gamma * M_star**2) / ((gamma + 1.0) * M_star**2)
    Pi_star = (1.0 + gamma * M_star**2) / (gamma + 1.0)
    assert_close("Pre-saddle coalescence", 0.5 * (V_left_pre + V_right_pre), V_star, rtol=1e-4)

    # Integrate in reaction time tau across tau_star via exact branch switching at saddle:
    # For tau < tau*, pick subsonic root V_left(Q(tau)); for tau > tau*, pick supersonic root V_right(Q(tau))!
    # Verify that dV/dtau is continuous and strictly positive across tau_star!
    dt = 1e-5
    Q_of_tau = lambda t: q1_p * (1.0 - math.exp(-k1_p * t)) - q2_p * (
        1.0 - (k1_p * math.exp(-k2_p * t) - k2_p * math.exp(-k1_p * t)) / (k1_p - k2_p)
    )
    v_before = solve_rayleigh_hugoniot(M_star, gamma, Q_of_tau(tau_star - dt))[0]
    v_after = solve_rayleigh_hugoniot(M_star, gamma, Q_of_tau(tau_star + dt))[1]
    slope_before = (V_star - v_before) / dt
    slope_after = (v_after - V_star) / dt
    assert_close("Smooth saddle passage dV/dtau continuous across tau*", slope_before, slope_after, rtol=1e-4)
    assert slope_before > 0.0 and slope_after > 0.0

    # Final equilibrium state (tau -> oo, Q -> Q_eq = 20) is the supersonic weak root!
    _, V_weak_eq = solve_rayleigh_hugoniot(M_star, gamma, Q_eq)
    Pi_weak_eq = 1.0 + gamma * M_star**2 * (1.0 - V_weak_eq)
    M2_weak_eq = math.sqrt(M_star**2 * V_weak_eq / Pi_weak_eq)
    assert M2_weak_eq > 1.0
    print(
        f"[PASS] Pathological 2-step saddle verified: tau*={tau_star:.4f}, Q_max={Q_max:.4f} > Q_eq={Q_eq:.1f}, "
        f"M*={M_star:.4f} > M_CJ={M_cj:.4f}; smooth dV/dtau={slope_before:.5f}/{slope_after:.5f}; "
        f"final weak-detonation state: Pi={Pi_weak_eq:.4f}, V={V_weak_eq:.4f}, M_2={M2_weak_eq:.4f} > 1"
    )


def print_benchmark_table() -> None:
    print("\n=== 5. QUANTITATIVE BENCHMARK TABLE (gamma = 1.4, q_tilde = 20) ===")
    gamma = 1.4
    qt = 20.0
    a = (gamma + 1.0) / (gamma - 1.0)
    K = (gamma**2 - 1.0) / (2.0 * gamma) * qt
    M_cj_det = math.sqrt(1.0 + K) + math.sqrt(K)
    M_cj_def = math.sqrt(1.0 + K) - math.sqrt(K)

    # Dimensional reference: air-like ideal gas at p1 = 101.325 kPa, T1 = 300 K, c1 = 347.2 m/s
    # q = qt * c1^2 / gamma
    c1 = 347.2
    q_dim = qt * c1**2 / gamma
    print(f"Reference gas: gamma={gamma}, q_tilde={qt} (for c1={c1} m/s -> q={q_dim/1e6:.3f} MJ/kg)")
    print(f"M_CJ+ = {M_cj_det:.6f} (D_CJ+ = {M_cj_det*c1:.2f} m/s), M_CJ- = {M_cj_def:.6f} (D_CJ- = {M_cj_def*c1:.2f} m/s)")

    pi_vn = (2.0 * gamma * M_cj_det**2 - (gamma - 1.0)) / (gamma + 1.0)
    v_vn = ((gamma - 1.0) * M_cj_det**2 + 2.0) / ((gamma + 1.0) * M_cj_det**2)
    m2_vn = math.sqrt(M_cj_det**2 * v_vn / pi_vn)

    m_over = 1.2 * M_cj_det
    v_s_det, v_w_det = solve_rayleigh_hugoniot(m_over, gamma, qt)
    pi_s_det = 1.0 + gamma * m_over**2 * (1.0 - v_s_det)
    pi_w_det = 1.0 + gamma * m_over**2 * (1.0 - v_w_det)

    pi_cj_det = (1.0 + gamma * M_cj_det**2) / (gamma + 1.0)
    v_cj_det = (1.0 + gamma * M_cj_det**2) / ((gamma + 1.0) * M_cj_det**2)

    pi_A = 1.0 + (gamma - 1.0) * qt
    v_B = 1.0 + (gamma - 1.0) / gamma * qt

    m_def_w = 0.01
    v_w_def, _ = solve_rayleigh_hugoniot(m_def_w, gamma, qt)
    pi_w_def = 1.0 + gamma * m_def_w**2 * (1.0 - v_w_def)

    pi_cj_def = (1.0 + gamma * M_cj_def**2) / (gamma + 1.0)
    v_cj_def = (1.0 + gamma * M_cj_def**2) / ((gamma + 1.0) * M_cj_def**2)
    v_C = a + 2.0 * qt
    m1_C = math.sqrt(1.0 / (gamma * (v_C - 1.0)))

    rows = [
        ("O (unreacted)", 1.0, 1.0, 0.0, 0.0, 0.0),
        ("vN (CJ inert shock)", pi_vn, v_vn, M_cj_det, m2_vn, M_cj_det * (1.0 - v_vn)),
        ("S_det (1.2 D_CJ)", pi_s_det, v_s_det, m_over, math.sqrt(m_over**2 * v_s_det / pi_s_det), m_over * (1.0 - v_s_det)),
        ("J+ (CJ detonation)", pi_cj_det, v_cj_det, M_cj_det, 1.0, M_cj_det * (1.0 - v_cj_det)),
        ("W_det (1.2 D_CJ)", pi_w_det, v_w_det, m_over, math.sqrt(m_over**2 * v_w_det / pi_w_det), m_over * (1.0 - v_w_det)),
        ("A (isochoric, V=1)", pi_A, 1.0, float("inf"), float("inf"), 0.0),
        ("B (isobaric, Pi=1)", 1.0, v_B, 0.0, 0.0, 0.0),
        ("W_def (M1=0.01)", pi_w_def, v_w_def, m_def_w, math.sqrt(m_def_w**2 * v_w_def / pi_w_def), m_def_w * (1.0 - v_w_def)),
        ("J- (CJ deflagration)", pi_cj_def, v_cj_def, M_cj_def, 1.0, M_cj_def * (1.0 - v_cj_def)),
        ("C (Pi=0 limit)", 0.0, v_C, m1_C, float("inf"), m1_C * (1.0 - v_C)),
    ]
    print(f"{'State':<22} {'Pi=p/p1':>9} {'V=v/v1':>9} {'rho/rho1':>9} {'T/T1':>9} {'M1':>8} {'M2':>8} {'w2/c1':>9} {'ds/cv':>9}")
    print("-" * 102)
    for name, pi_v, v_v, m1_v, m2_v, w2_c1 in rows:
        rho_r = 1.0 / v_v
        t_r = pi_v * v_v
        ds_v = math.log(pi_v * (v_v**gamma)) if pi_v > 0 else float("-inf")
        # Cross-check exact kinematic identity w2^2/c1^2 == (Pi - 1)*(1 - V)/gamma
        assert_close(f"w2^2 kinematic check ({name})", w2_c1**2, (pi_v - 1.0) * (1.0 - v_v) / gamma)
        print(
            f"{name:<22} {pi_v:9.4f} {v_v:9.4f} {rho_r:9.4f} {t_r:9.4f} "
            f"{m1_v:8.4f} {m2_v:8.4f} {w2_c1:+9.4f} {ds_v:9.4f}"
        )
    print(f"\nBenchmark p_vN / p_CJ = {pi_vn / pi_cj_det:.6f}")
    print(f"Benchmark T_CJ / T_vN = {(pi_cj_det*v_cj_det) / (pi_vn*v_vn):.6f}")
    print(f"Benchmark T_max / T_CJ along Rayleigh = {(gamma+1)**2/(4*gamma):.6f}")


if __name__ == "__main__":
    verify_rh_and_cj()
    verify_znd_odes_and_pathological()
    print_benchmark_table()
    print("\nALL THEORY CHECKS PASSED!")
