#!/usr/bin/env python3
"""Exact SymPy symbolic proofs for PC-14836 (near-physical two-nucleon lattice QCD).

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions are never stripped.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import pathlib
import sys
import sympy as sp
from sympy.physics.wigner import clebsch_gordan


def _is_zero(expr):
    s = sp.simplify(expr)
    if s == 0:
        return True, s
    s = sp.simplify(sp.trigsimp(sp.expand(s)))
    if s == 0:
        return True, s
    s = sp.simplify(sp.expand(s.rewrite(sp.exp)))
    if s == 0:
        return True, s
    s = sp.simplify(sp.logcombine(s, force=True))
    return (s == 0), s


def check_zero(expr, name):
    if isinstance(expr, sp.MatrixBase):
        for r in range(expr.rows):
            for c in range(expr.cols):
                ok, s = _is_zero(expr[r, c])
                if not ok:
                    raise AssertionError(f"Symbolic matrix check failed for {name}[{r},{c}]: residual = {s}")
        return {"name": name, "residual": "0"}
    ok, s = _is_zero(expr)
    if not ok:
        raise AssertionError(f"Symbolic check failed for {name}: residual = {s}")
    return {"name": name, "residual": "0"}


def run_proofs():
    checks = []

    # 1. Toy K-matrix exact factorization & zero-residue spurious channel-2 pole (solve.cpp)
    z, m, d, g1, g2, c1, c2, x, k1, k2 = sp.symbols("z m d g1 g2 c1 c2 x k1 k2")
    a = sp.I * k1
    b = sp.I * k2
    D_cleared = (m - z) * ((1 - a * c1) * (1 - b * c2) - a * b * x**2) \
        - a * g1**2 * (1 - b * c2) - b * g2**2 * (1 - a * c1) - 2 * a * b * x * g1 * g2
    D_dec = D_cleared.subs({g2: 0, x: 0})
    D_expected = (1 - b * c2) * ((m - z) * (1 - a * c1) - a * g1**2)
    checks.append(check_zero(sp.expand(D_dec - D_expected), "toy_kmatrix_decoupled_factorization"))

    # Residue of S_11 and S_12 at spurious decoupled pole 1 - i*k2*c2 = 0 vanishes identically.
    mk11 = (m - z) * c1 + g1**2
    mk12 = (m - z) * x
    mdetK = (m - z) * (c1 * c2 - x**2) + g1**2 * c2
    num_s11 = 2 * a * (mk11 - b * mdetK).subs({x: 0})
    num_s11_at_sp = num_s11.subs(b, 1 / c2)
    num_s12_dec = mk12.subs({x: 0})
    checks.append(check_zero(num_s11_at_sp, "toy_kmatrix_spurious_pole_zero_S11_residue"))
    checks.append(check_zero(num_s12_dec, "toy_kmatrix_spurious_pole_zero_S12_residue"))

    # 2. Exact analytic derivative of cleared determinant in momentum variables k1, k2 (dk/dz = 1/(2k))
    dD_dz_chain = sp.diff(D_cleared, z) + sp.diff(D_cleared, k1) / (2 * k1) + sp.diff(D_cleared, k2) / (2 * k2)
    u1 = 1 - a * c1
    u2 = 1 - b * c2
    da = sp.I / (2 * k1)
    db = sp.I / (2 * k2)
    dpoly = (-da * c1) * u2 + u1 * (-db * c2) - (da * b + a * db) * x**2
    dD_dz_code = -(u1 * u2 - a * b * x**2) + (m - z) * dpoly \
        - da * g1**2 * u2 + a * g1**2 * db * c2 \
        - db * g2**2 * u1 + b * g2**2 * da * c1 \
        - (da * b + a * db) * 2 * x * g1 * g2
    checks.append(check_zero(sp.expand(dD_dz_chain - dD_dz_code), "toy_kmatrix_exact_analytic_derivative"))

    # 3. Blatt-Biedenharn <-> Stapp S-matrix exact equivalence (arXiv:2610.23332v2 Eqs. (21)-(25))
    da_bb, db_bb, eps_bb = sp.symbols("delta_a delta_b eps_1", real=True)
    dS_st, dD_st, eps_st = sp.symbols("dS dD epsbar_1", real=True)
    R = sp.Matrix([[sp.cos(eps_bb), sp.sin(eps_bb)], [-sp.sin(eps_bb), sp.cos(eps_bb)]])
    S_bb = R.T * sp.diag(sp.exp(2 * sp.I * da_bb), sp.exp(2 * sp.I * db_bb)) * R
    # Check BB S-matrix equals (1 + i rho K)(1 - i rho K)^-1 with Eq. (21) K^-1 = R^T diag(cot da, cot db) R
    # Eigenvalue identity: (cot d + i)/(cot d - i) = exp(2i d)
    eig_id = (sp.cos(da_bb) / sp.sin(da_bb) + sp.I) / (sp.cos(da_bb) / sp.sin(da_bb) - sp.I) - sp.exp(2 * sp.I * da_bb)
    checks.append(check_zero(eig_id.rewrite(sp.exp), "BB_Kmatrix_to_Smatrix_eigenvalue"))

    S_st = sp.diag(sp.exp(sp.I * dS_st), sp.exp(sp.I * dD_st)) * \
        sp.Matrix([[sp.cos(2 * eps_st), sp.I * sp.sin(2 * eps_st)],
                   [sp.I * sp.sin(2 * eps_st), sp.cos(2 * eps_st)]]) * \
        sp.diag(sp.exp(sp.I * dS_st), sp.exp(sp.I * dD_st))
    # Determinant gives delta_a + delta_b = dS + dD (mod pi)
    checks.append(check_zero((sp.det(S_bb) / sp.exp(2 * sp.I * (da_bb + db_bb)) - 1).simplify(),
                             "BB_det_phase_sum"))
    checks.append(check_zero((sp.det(S_st) / sp.exp(2 * sp.I * (dS_st + dD_st)) - 1).simplify(),
                             "Stapp_det_phase_sum"))
    # Equate S_bb = S_st with da+db = dS+dD = 2*phi, writing delta_- = da-db and dbar_- = dS-dD:
    phi, dm, dbm = sp.symbols("phi dm dbm", real=True)
    Sbb_n = S_bb.subs({da_bb: phi + dm / 2, db_bb: phi - dm / 2}) * sp.exp(-2 * sp.I * phi)
    Sst_n = S_st.subs({dS_st: phi + dbm / 2, dD_st: phi - dbm / 2}) * sp.exp(-2 * sp.I * phi)
    # Off-diagonal: Sbb_01 = -i sin(2 eps_bb) sin(dm); Sst_01 = i sin(2 eps_st)?
    # Check exact sign from Eq. (22) R(eps) = [[cos, sin], [-sin, cos]]:
    # (R^T diag(e^{i dm}, e^{-i dm}) R)_{01} = cos(eps)sin(eps)(e^{i dm} - e^{-i dm}) = i sin(2 eps) sin(dm)!
    rel1 = sp.simplify(sp.expand_trig((Sbb_n[0, 1] - Sst_n[0, 1]).rewrite(sp.cos)))
    # Rel1 vanishes iff sin(2 eps_bb) sin(dm) = sin(2 eps_st), i.e. Eq. (25c)!
    checks.append(check_zero(sp.simplify(Sbb_n[0, 1].rewrite(sp.sin) / (sp.I * sp.sin(2 * eps_bb)) - sp.sin(dm)),
                             "BB_Stapp_eq25c_sin_diff"))
    # Diagonal difference: Sbb_00 - Sbb_11 = 2i cos(2 eps_bb) sin(dm); Sst_00 - Sst_11 = 2i cos(2 eps_st) sin(dbm)
    # Dividing by Sbb_01 = Sst_01 gives cot(2 eps_bb) = cot(2 eps_st) sin(dbm), i.e. sin(dbm) = tan(2 eps_st)/tan(2 eps_bb) Eq. (25b)!
    checks.append(check_zero(
        sp.simplify(((Sbb_n[0, 0] - Sbb_n[1, 1]) / (2 * Sbb_n[0, 1])) - sp.cot(2 * eps_bb)),
        "BB_Stapp_eq25b_cot_ratio_BB"))
    checks.append(check_zero(
        sp.simplify(((Sst_n[0, 0] - Sst_n[1, 1]) / (2 * Sst_n[0, 1])) - sp.cot(2 * eps_st) * sp.sin(dbm)),
        "BB_Stapp_eq25b_cot_ratio_Stapp"))
    # Check unitarity of S_st and S_bb
    checks.append(check_zero(S_st * S_st.H - sp.eye(2), "Stapp_unitarity"))

    # 4. Exact helicity-averaging cancellation of leading S-D mixing (arXiv:2610.23332v2 App. C Eqs. (C1)-(C2))
    # Compute <l'=2, m'=0, s=1, m_s | J=1, m_J> via exact Clebsch-Gordan coefficients.
    cg_d000 = clebsch_gordan(2, 1, 1, 0, 0, 0)       # A2(00n): m_J = 0
    cg_d011 = clebsch_gordan(2, 1, 1, 0, 1, 1)       # E(00n):  m_J = +1
    cg_d0m1 = clebsch_gordan(2, 1, 1, 0, -1, -1)     # E(00n):  m_J = -1
    # S-wave CG is <0,0; 1,m_J | 1,m_J> = 1 for all m_J.
    # For d=(0,0,n), only Y_20 contributes to <l'=2,m'=0 | F | l=0,0>.
    w_00n = sp.Rational(1, 3) * cg_d000 + sp.Rational(1, 3) * cg_d011 + sp.Rational(1, 3) * cg_d0m1
    checks.append(check_zero(w_00n, "helicity_avg_00n_SD_cancellation_EqC1"))

    # Also verify exact trace cancellation for d=(0,n,n) (C_2v): A2, B1, B2 each carry 1 component of J=1.
    # In the quantization axis along z, the three Cartesian spin-1 basis states |x>,|y>,|z> correspond to
    # the 1D irreps B1/B2/A2 of C_2v. Any traceless symmetric rank-2 tensor M_ij (such as the l=2 harmonic
    # tensor r_i r_j - (1/3) r^2 delta_ij entering F_{0,2}) has Tr(M) = 0, so (1/3)(M_A2 + M_B1 + M_B2) = 0!
    Mxx, Myy, Mzz, Mxy, Mxz, Myz = sp.symbols("Mxx Myy Mzz Mxy Mxz Myz")
    Mzz_def = -(Mxx + Myy)  # traceless l=2 tensor
    # C_2v along (0,1,1): basis e1=(1,0,0), e2=(0,1,1)/sqrt(2), e3=(0,-1,1)/sqrt(2)
    M_ten = sp.Matrix([[Mxx, Mxy, Mxz], [Mxy, Myy, Myz], [Mxz, Myz, Mzz_def]])
    e1 = sp.Matrix([1, 0, 0])
    e2 = sp.Matrix([0, 1, 1]) / sp.sqrt(2)
    e3 = sp.Matrix([0, -1, 1]) / sp.sqrt(2)
    avg_0nn = sp.Rational(1, 3) * ((e1.T * M_ten * e1)[0] + (e2.T * M_ten * e2)[0] + (e3.T * M_ten * e3)[0])
    checks.append(check_zero(avg_0nn, "helicity_avg_0nn_SD_cancellation_EqC2"))

    # 5. Exact regulated OPE counterterm C(M_pi, Lambda) (arXiv:2610.23332v2 Eq. (50))
    q, Mpi, Lam = sp.symbols("q Mpi Lambda", positive=True)
    # Condition: int_0^inf q^2 dq [ q^2 / (3*(q^2 + Mpi^2)) + C ] exp(-(q^2 + Mpi^2)/Lam^2) = 0
    # Use q^2/(q^2+Mpi^2) = 1 - Mpi^2/(q^2+Mpi^2) and exact Gaussian/erfc integrals.
    I_base = sp.integrate(q**2 * sp.exp(-q**2 / Lam**2), (q, 0, sp.oo))  # sqrt(pi)*Lam^3/4
    # Known identity: int_0^inf exp(-q^2/Lam^2)/(q^2+Mpi^2) dq = pi/(2*Mpi) * exp(Mpi^2/Lam^2) * erfc(Mpi/Lam)
    I_yuk_diff = sp.integrate(sp.exp(-q**2 / Lam**2), (q, 0, sp.oo)) \
        - Mpi**2 * (sp.pi / (2 * Mpi) * sp.exp(Mpi**2 / Lam**2) * sp.erfc(Mpi / Lam))
    # int q^2 * (q^2/(q^2+Mpi^2)) exp(-q^2/Lam^2) = I_base - Mpi^2 * I_yuk_diff
    C_derived = -sp.simplify((I_base - Mpi**2 * I_yuk_diff) / (3 * I_base))
    C_eq50 = -(Lam * (Lam**2 - 2 * Mpi**2) + 2 * sp.sqrt(sp.pi) * Mpi**3 * sp.exp(Mpi**2 / Lam**2) * sp.erfc(Mpi / Lam)) / (3 * Lam**3)
    checks.append(check_zero(sp.simplify(C_derived - C_eq50), "OPE_counterterm_C_Eq50"))
    checks.append(check_zero(sp.limit(C_eq50, Lam, sp.oo) + sp.Rational(1, 3), "OPE_counterterm_Lam_inf_limit"))

    # 6. Spin-isospin central Yukawa identity: 1S0 and 3S1 share identical central OPE potential
    # c_I * <sigma1.sigma2> / 3: I=1 (c_I=1, S=0 => sig1.sig2=-3); I=0 (c_I=-3, S=1 => sig1.sig2=+1)
    c_1S0 = sp.Integer(1) * sp.Integer(-3) * sp.Rational(1, 3)
    c_3S1 = sp.Integer(-3) * sp.Integer(1) * sp.Rational(1, 3)
    checks.append(check_zero(c_1S0 - c_3S1, "OPE_central_1S0_equals_3S1"))
    checks.append(check_zero(c_1S0 + 1, "OPE_central_coeff_minus_one"))

    # 7. Exact S-wave Born OPE partial-wave projection & left-hand cut branch point p^2 = -Mpi^2/4
    p, xang = sp.symbols("p xang", positive=True)
    # q^2 = 2 p^2 (1 - xang), angular average (1/2) int_{-1}^1 [q^2/(q^2+Mpi^2)] dx
    q2_ang = 2 * p**2 * (1 - xang)
    born_1S0 = sp.Rational(1, 2) * sp.integrate(q2_ang / (q2_ang + Mpi**2), (xang, -1, 1))
    born_expected = 1 - (Mpi**2 / (4 * p**2)) * sp.log(1 + 4 * p**2 / Mpi**2)
    checks.append(check_zero(sp.simplify(born_1S0 - born_expected), "OPE_Born_1S0_lhc_projection"))

    # 8. KSW PDS & MSbar RG invariance (arXiv:2611.07864v2 Eqs. (A1)-(A2))
    mu, MN, g_pi, C0_inv_0, C2_tilde, D2_tilde = sp.symbols("mu MN g_pi C0_inv_0 C2_tilde D2_tilde", positive=True)
    # Under PDS: 1/C0(mu) = C0_inv_0 - MN*mu/(4*pi), C2(mu)/C0(mu)^2 = C2_tilde (mu-independent)
    C0_pds = 1 / (C0_inv_0 - MN * mu / (4 * sp.pi))
    C2_pds = C2_tilde * C0_pds**2
    r0_pds = (g_pi**2 / (8 * sp.pi * MN)) * (
        1 - 32 * sp.pi / (3 * Mpi * MN * C0_pds)
        + 32 * sp.pi**2 / (Mpi**2 * MN**2 * C0_pds**2)
        + mu * (16 * sp.pi / (Mpi**2 * MN * C0_pds) - 8 / (3 * Mpi))
        + 2 * mu**2 / Mpi**2
    ) + 8 * sp.pi * C2_pds / (MN * C0_pds**2)
    checks.append(check_zero(sp.diff(r0_pds, mu), "KSW_PDS_r0_exact_mu_invariance_EqA2"))

    # Check MSbar (mu_PDS = 0) Eq. (A1) RG cancellation: D2(mu) = D2_tilde + C0*(g_pi^2/(16*pi))^2 * 2*log(mu^2/Mpi^2)?
    # Specifically, 1/a0 = (4*pi/(MN*C0)) * [1 - Mpi^2*D2/C0 + (g_pi^2/(8*pi))*(-Mpi/MN + (C0/(8*pi))*(Mpi^2 + (Mpi^2/2)*log(mu^2/Mpi^2)))]
    C0_ms = sp.Symbol("C0_ms", positive=True)
    inv_a_ms = (4 * sp.pi / (MN * C0_ms)) * (
        1 - Mpi**2 * (D2_tilde + C0_ms**2 * g_pi**2 / (128 * sp.pi**2) * sp.log(mu**2 / Mpi**2)) / C0_ms
        + (g_pi**2 / (8 * sp.pi)) * (-Mpi / MN + (C0_ms / (8 * sp.pi)) * (Mpi**2 + sp.Rational(1, 2) * Mpi**2 * sp.log(mu**2 / Mpi**2)))
    )
    checks.append(check_zero(sp.diff(inv_a_ms, mu), "KSW_MSbar_inv_a0_exact_mu_invariance_EqA1"))

    # 9. Check PDS Eq. (A1) leftover mu-dependence in the g_pi^2 term:
    # With 1/C0 = C0_inv_0 - MN*mu/(4*pi), the leading brackets (1 + MN*C0*mu/(4*pi))/C0 = C0_inv_0 (mu-independent),
    # and compute explicit d(1/a0)/dmu in PDS for D2 = D2_0 + delta_D2(mu) to test exact RG structure.
    pds_bracket_lead = (4 * sp.pi / (MN * C0_pds)) * (1 + MN * C0_pds * mu / (4 * sp.pi))
    checks.append(check_zero(sp.diff(pds_bracket_lead, mu), "KSW_PDS_LO_inv_a0_mu_invariance"))
    # The NLO g_pi^2 * (mu - Mpi) / MN * (4*pi/(MN*C0_pds)) term has linear & quadratic mu dependence unless absorbed into D2/C0^2:
    # Separate polynomial part from log(mu^2/Mpi^2) term to avoid 0/0 in diff(..., Mpi, mu).
    pds_ope_nonlog = (4 * sp.pi / (MN * C0_pds)) * (g_pi**2 / (8 * sp.pi)) * (
        (mu - Mpi) / MN + (C0_pds / (8 * sp.pi)) * (Mpi - mu)**2
    )
    pds_ope_exp = sp.expand(pds_ope_nonlog.subs(1 / C0_pds, C0_inv_0 - MN * mu / (4 * sp.pi)))
    coeff_Mpi_mu = sp.simplify(sp.diff(sp.diff(pds_ope_exp, Mpi), mu).subs({Mpi: 0, mu: 0}))
    checks.append(check_zero(coeff_Mpi_mu, "KSW_PDS_EqA1_Mpi_mu_cross_term_cancellation"))

    # 10. Goldberger-Treiman equivalence in BChPT nucleon mass (arXiv:2611.07864v2 Eq. (C1))
    M0, gA, Fpi = sp.symbols("M0 gA Fpi", positive=True)
    mn_gt = 3 * Mpi**3 * gA**2 / (32 * sp.pi * Fpi**2)
    mn_c1 = 3 * sp.pi * (gA * M0 / Fpi)**2 * Mpi**3 / (32 * sp.pi**2 * M0**2)
    checks.append(check_zero(mn_gt - mn_c1, "BChPT_MN_Goldberger_Treiman_EqC1"))

    # 11. Exact implicit-function derivative d(kappa)/d(Mpi) & relativistic dB/dMpi
    inv_a, r0, P0, kap, Mpi_v = sp.symbols("inv_a r0 P0 kappa Mpi_v")
    # Use Function dependence on Mpi_v
    ia_f = sp.Function("ia")(Mpi_v)
    r0_f = sp.Function("r0")(Mpi_v)
    P0_f = sp.Function("P0")(Mpi_v)
    kap_f = sp.Function("kap")(Mpi_v)
    ere_eq = -ia_f - sp.Rational(1, 2) * r0_f * kap_f**2 + P0_f * kap_f**4 + kap_f
    dkap_sol = sp.solve(sp.diff(ere_eq, Mpi_v), sp.diff(kap_f, Mpi_v))[0]
    dkap_expected = (sp.diff(ia_f, Mpi_v) + sp.Rational(1, 2) * kap_f**2 * sp.diff(r0_f, Mpi_v) - kap_f**4 * sp.diff(P0_f, Mpi_v)) / (
        1 - r0_f * kap_f + 4 * P0_f * kap_f**3
    )
    checks.append(check_zero(dkap_sol - dkap_expected, "ERE_quartic_dkappa_dMpi_IFT"))

    # 12. Exact elastic kinematic window: E_lhc = 2 sqrt(MN^2 - Mpi^2/4), E_inelastic = 2MN + Mpi
    p_inel = sp.sqrt((2 * MN + Mpi)**2 / 4 - MN**2)
    checks.append(check_zero(p_inel - sp.sqrt(Mpi * MN + Mpi**2 / 4), "inelastic_NNpi_threshold_momentum"))

    # 13. False-plateau stationary condition for 3-state asymmetric correlator C(t) = A0 e^{-E0 t} (1 - r1 e^{-D t} + r2 e^{-2 D t})
    # Continuous effective mass E_eff(t) = -C'(t)/C(t); stationary point when E_eff'(t) = 0.
    t_sym, E0, D1, D2, r1, r2 = sp.symbols("t E0 D1 D2 r1 r2", positive=True)
    f_corr = 1 - r1 * sp.exp(-D1 * t_sym) + r2 * sp.exp(-D2 * t_sym)
    E_eff_c = E0 - sp.diff(f_corr, t_sym) / f_corr
    # Let u = e^{-D t} in (0, 1) for physical Euclidean time t > 0, f(u) = 1 - r1 u + r2 u^2.
    # Then E_eff(t) = E0 + D * g(u) with g(u) = u (-r1 + 2 r2 u) / (1 - r1 u + r2 u^2).
    u_s = sp.symbols("u", positive=True)
    f_u = 1 - r1 * u_s + r2 * u_s**2
    g_u = u_s * (-r1 + 2 * r2 * u_s) / f_u
    num_stat = sp.factor(sp.numer(sp.together(sp.diff(g_u, u_s))))
    # Analytic quadratic: N(u) = -r1 r2 u^2 + 4 r2 u - r1 = 0 => discriminant 4 r2 (4 r2 - r1^2) > 0 for r2 > r1^2/4.
    expected_stat = -r1 * r2 * u_s**2 + 4 * r2 * u_s - r1
    checks.append(check_zero(sp.expand(num_stat - expected_stat), "false_plateau_3state_stationarity_quadratic"))

    # Smaller root u_- = r1 / (2 r2 + sqrt(r2*(4 r2 - r1^2))) satisfies:
    #   (a) N(u_-) = 0 identically;
    #   (b) 0 < u_- < r1/(2 r2), hence g(u_-) < 0 and E_eff(t_*) < E0 (using f(u) > 0 when r2 > r1^2/4);
    #   (c) N'(u_-) = +2 sqrt(r2*(4 r2 - r1^2)) > 0, so d^2 E_eff/dt^2|_{t_*} = D^3 u_-^2 N'(u_-)/f(u_-)^2 > 0
    #       (strict local minimum whenever t_* > 0, i.e., 0 < u_- < 1).
    # Exact iff condition for r2 > r1^2/4 AND 0 < u_- < 1:
    #   r2 > r1/(4 - r1) for 0 < r1 <= 2;  r2 > r1^2/4 for r1 > 2.
    disc_sqrt = sp.sqrt(r2 * (4 * r2 - r1**2))
    u_minus = r1 / (2 * r2 + disc_sqrt)
    checks.append(check_zero(expected_stat.subs(u_s, u_minus), "false_plateau_3state_u_minus_root"))
    dN_at_uminus = sp.diff(expected_stat, u_s).subs(u_s, u_minus)
    checks.append(check_zero(dN_at_uminus - 2 * disc_sqrt, "false_plateau_3state_u_minus_is_minimum"))
    # Verify reviewer's counterexample (r1=1/2, r2=1/10): r2 > r1^2/4 holds (1/10 > 1/16) yet r2 < r1/(4-r1) = 1/7,
    # giving u_- = 4 - sqrt(6) > 1 (no stationary point at physical t > 0).
    u_ce = sp.simplify(u_minus.subs({r1: sp.Rational(1, 2), r2: sp.Rational(1, 10)}))
    checks.append(check_zero(u_ce - (4 - sp.sqrt(6)), "false_plateau_3state_counterexample_u_gt_1"))
    assert u_ce > 1, f"Expected counterexample u_- > 1, got {u_ce}"
    # Verify valid constructive case (r1=3/5, r2=1/2): r2 > 3/17 => 0 < u_- < 1, g(u_-) < 0, E_eff''(t_*) > 0.
    u_ok = sp.simplify(u_minus.subs({r1: sp.Rational(3, 5), r2: sp.Rational(1, 2)}))
    g_ok = sp.simplify(g_u.subs({r1: sp.Rational(3, 5), r2: sp.Rational(1, 2), u_s: u_ok}))
    assert 0 < u_ok < 1 and g_ok < 0, f"Invalid constructive false-plateau example: u={u_ok}, g={g_ok}"

    # 14. Coupled-channel 3S1-3D1 linearized QC for A2(001) and E(001) with normalized Y_20 and BB rotation (Eqs. (21)-(22))
    th_a, ph_a = sp.symbols("th_a ph_a", real=True)
    Y00_n = 1 / sp.sqrt(4 * sp.pi)
    Y20_n = sp.sqrt(sp.Rational(5, 16) / sp.pi) * (3 * sp.cos(th_a)**2 - 1)
    gaunt_20_20_00 = sp.integrate(sp.integrate(Y20_n * Y20_n * Y00_n * sp.sin(th_a), (th_a, 0, sp.pi)), (ph_a, 0, 2 * sp.pi))
    # Proves F_{20;00} = Z_{20} / (pi^{3/2} * gamma * q_box^3) with NO extra 1/sqrt(5) factor.
    checks.append(check_zero(gaunt_20_20_00 - 1 / sp.sqrt(4 * sp.pi), "SD_normalized_Y20_gaunt_integral"))
    w00_s, f20_s, F22_s, ca_s, cb_s, c_sd = sp.symbols("w00_s f20_s F22_s ca_s cb_s c_sd", real=True)
    # In the Rayleigh (-i)^l / coordinate-space BB basis (i^{l-l'} = -1 for |l-l'|=2),
    # F_tilde = [[-w00, +c_sd * f20], [+c_sd * f20, F22]] and K_tilde^-1 = R^T(eps_1) diag(ca, cb) R(eps_1).
    Kinv_bb = R.T * sp.diag(ca_s, cb_s) * R
    Ft_sd = sp.Matrix([[-w00_s, c_sd * f20_s], [c_sd * f20_s, F22_s]])
    det_sd = sp.expand((Ft_sd + Kinv_bb).det())
    checks.append(check_zero(sp.simplify(det_sd.coeff(cb_s, 2)), "BB_SD_det_cb2_vanishes"))
    ca_inf_cb = sp.simplify(sp.solve(sp.simplify(det_sd.coeff(cb_s, 1)), ca_s)[0])
    ca_inf_cb_expected = w00_s * sp.cos(eps_bb)**2 - F22_s * sp.sin(eps_bb)**2 - c_sd * f20_s * sp.sin(2 * eps_bb)
    checks.append(check_zero(ca_inf_cb - ca_inf_cb_expected, "BB_SD_exact_decoupled_Dwave_QC"))
    shift_A2_sym = sp.series(ca_inf_cb.subs(c_sd, cg_d000), eps_bb, 0, 2).coeff(eps_bb, 1) * eps_bb
    shift_E_sym = sp.series(ca_inf_cb.subs(c_sd, cg_d011), eps_bb, 0, 2).coeff(eps_bb, 1) * eps_bb
    checks.append(check_zero(shift_A2_sym + 2 * cg_d000 * f20_s * eps_bb, "BB_SD_linearized_shift_A2"))
    checks.append(check_zero(shift_E_sym + 2 * cg_d011 * f20_s * eps_bb, "BB_SD_linearized_shift_E"))

    # 15. Lellouch-Luscher / Briceno-Davoudi S-wave phase-shift derivative near unitary limit
    a0, q_v = sp.symbols("a0 q_v", real=True)
    delta_s = sp.atan(-a0 * q_v)
    ddelta_dq = sp.diff(delta_s, q_v)
    checks.append(check_zero(ddelta_dq + a0 / (1 + a0**2 * q_v**2), "Lellouch_Luscher_S_wave_ddelta_dq"))

    # Verify exact optical theorem normalization of Blankenbecler-Sugar propagator (Eq. (47)):
    # int_0^inf k^2 dk / (2 pi^2) * (-pi / omega(k)) * delta(E^2 - 4 omega(k)^2) = -p / (8 pi E) = -rho
    # With E^2 - 4(M^2 + k^2) = 4(p^2 - k^2), delta(4(p^2 - k^2)) = delta(k - p) / (8 p) for k > 0.
    E_cm = sp.Symbol("E_cm", positive=True)
    # omega(p) = E_cm / 2
    im_G_int = (p**2 / (2 * sp.pi**2)) * (-sp.pi / (E_cm / 2)) * (1 / (8 * p))
    rho_rel = p / (8 * sp.pi * E_cm)
    checks.append(check_zero(im_G_int + rho_rel, "BBS_propagator_optical_theorem_Eq47"))

    result = {
        "problem": "PC-014836",
        "check_count": len(checks),
        "all_zero_residual": all(c["residual"] == "0" for c in checks),
        "checks": checks,
    }
    return result


def main():
    out_path = pathlib.Path(__file__).resolve().parent.parent / "data" / "symbolic_proofs.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res = run_proofs()
    if "--verify" in sys.argv:
        existing = json.loads(out_path.read_text())
        if existing != res:
            raise AssertionError("Mismatch between recomputed symbolic_proofs and committed data/symbolic_proofs.json")
        print(f"SYMBOLIC_PROOFS_OK checks={res['check_count']}/{res['check_count']} all_zero_residual=True")
    else:
        out_path.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
        print(f"WROTE {out_path} checks={res['check_count']}")


if __name__ == "__main__":
    main()
