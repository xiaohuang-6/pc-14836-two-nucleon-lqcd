#!/usr/bin/env python3
"""50-digit outward-rounded python-flint Arb certification for PC-14836.

Certifies:
  1. Moving-frame Luscher Z_00(1; q^2; d, gamma) and Z_20(1; q^2; d, gamma) via
     Ewald/heat-kernel summation with rigorous tail bounds and acb.integral,
     cross-checked for t0-invariance and against ISO C++17 toy_kmatrix_repair.
  2. All-8-row quartic ERE pole audit of arXiv:2610.23332v2 Table V /
     arXiv:2611.07864v2 Table III (plus LHC distance, relativistic vs NR binding,
     and enhanced FV factor exp(-sqrt(Mpi^2/4 - kappa^2) * L)).
  3. KSW MSbar audit of arXiv:2611.07864v2 Eqs. (A1)-(A2), (C1), Table V
     (unitary M_pi*, derivatives, BBN d ln B_d / d ln M_pi, NLO/LO ratio).
  4. Implicit-function cross-check of arXiv:2611.07864v2 Table II and Weinberg
     cutoff spread across Lambda in [0.30, 0.50] GeV.
  5. Coupled-channel 3S1-3D1 moving-frame QC bias check in A2(001) and E(001).
  6. Arb cross-check of representative repaired toy K-matrix poles.

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
import json
import math
import pathlib
import subprocess
import sys
from flint import acb, arb, ctx

ctx.dps = 50

HC_MEV_FM = arb("197.3269804")


def arb_fmt(x, digits=28):
    """Export outward-rounded Arb ball and decimal endpoints (strictly enclosing x)."""
    ball_s = x.str(digits, radius=True)
    bs = ball_s.strip()
    if bs.startswith("[") and bs.endswith("]"):
        inner = bs[1:-1].strip()
        if inner.startswith("+/-"):
            mid_s = "0"
            rad_s = inner.split("+/-", 1)[1].strip()
        else:
            mid_s, rad_s = [p.strip() for p in inner.split("+/-", 1)]
    else:
        mid_s = bs
        rad_s = "0"
    mid_d = Decimal(mid_s)
    rad_d = Decimal(rad_s)
    with localcontext() as lctx:
        lctx.prec = digits + 20
        lctx.rounding = ROUND_FLOOR
        lo_d = mid_d - rad_d
        lctx.rounding = ROUND_CEILING
        hi_d = mid_d + rad_d
    # Keep outward-rounded endpoint strings exact (no extra half-even rounding!)
    lo_s = "0" if lo_d == 0 else str(lo_d)
    hi_s = "0" if hi_d == 0 else str(hi_d)
    rad_incl = math.nextafter(float(rad_d), math.inf) if float(rad_d) > 0 else 0.0
    rad_arb = math.nextafter(float(x.rad().upper()), math.inf) if float(x.rad().upper()) > 0 else 0.0
    mid_f64 = float(x.mid())
    rad_f64_raw = float((x - arb(mid_f64)).abs_upper().upper())
    rad_f64 = math.nextafter(rad_f64_raw, math.inf) if rad_f64_raw > 0 else 0.0
    # Runtime soundness assertions: exported ball, endpoints, and f64 ball strictly enclose x.
    assert arb(mid_s, rad_s).contains(x), f"ball_s failed containment for {x}: {ball_s}"
    assert arb(mid_s, repr(rad_incl)).contains(x), f"mid/rad failed containment for {x}: {mid_s} +/- {rad_incl}"
    assert arb(lo_s).upper() <= x.lower(), f"lower endpoint not outward for {x}: {lo_s}"
    assert x.upper() <= arb(hi_s).lower(), f"upper endpoint not outward for {x}: {hi_s}"
    assert arb(mid_f64, rad_f64).contains(x), f"f64 ball failed containment for {x}"
    # Guaranteed significant digits supported by [lo_s, hi_s] (None if 0 is enclosed or exact zero rad)
    if x.contains(arb(0)) or arb(lo_s).upper() <= 0 <= arb(hi_s).lower() or rad_incl == 0.0:
        sig_digits = None
    else:
        abs_min = abs(x.lower()).min(abs(x.upper()))
        rel = arb(repr(rad_incl)) / abs_min
        rel_u = float(rel.upper())
        sig_digits = max(0, int(math.floor(-math.log10(rel_u)))) if rel_u > 0 else None
    return {
        "ball": ball_s,
        "mid": mid_s,
        "rad": rad_incl,
        "rad_arb": rad_arb,
        "lower": lo_s,
        "upper": hi_s,
        "mid_f64": mid_f64,
        "rad_f64": rad_f64,
        "guaranteed_sig_digits": sig_digits,
    }


def arb_apply_gamma_map(v, d, factor):
    d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
    if d2 == 0:
        return v
    dot = v[0] * d[0] + v[1] * d[1] + v[2] * d[2]
    coeff = (factor - 1) * dot / d2
    return (v[0] + coeff * d[0], v[1] + coeff * d[1], v[2] + coeff * d[2])


def arb_tail_upper_r(nmax, d_int, gamma_arb, q2_arb, t0_arb, ell):
    """Rigorous upper bound for the omitted momentum-space lattice sum n not in [-nmax, nmax]^3.

    Proof:
      Each omitted n has max_i |n_i| >= nmax + 1, so x = n + d/2 has |x| >= X_cut = nmax + 1 - d_max/2.
      For gamma >= 1, r = gamma^{-1}(x) satisfies |r| >= X_cut / gamma =: R_cut.
      The disjoint unit cubes Q_n + d/2 map to disjoint parallelepipeds P_n of volume 1/gamma in r-space.
      Since ||gamma^{-1}||_2 = 1 and each unit cube has half-diameter delta = sqrt(3)/2, every s in P_n
      satisfies |s - r| <= delta, so |r| >= |s| - delta >= R_cut - 2*delta =: u0 and |s| >= R_cut - delta.
      With h(t) = t^ell exp(-t0*(t^2 - q2))/(t^2 - q2) strictly decreasing on [u0, inf) (ensured by
      u0 > 0, u0^2 > q2, and 2*t0*u0^2 > ell), and |w_l(r)| <= C_l |r|^l with C_0 = 1,
      C_2 = sqrt(5/(4*pi)):
        sum_{n omitted} |w_l(r)| exp(-t0*(r^2-q2))/(r^2-q2)
          <= C_l * gamma * int_{|s| >= R_cut - delta} h(|s| - delta) d^3s
          =  4*pi * C_l * gamma * int_{u0}^inf (u + delta)^2 u^ell exp(-t0*(u^2-q2))/(u^2-q2) du
          <= 4*pi * C_l * gamma * (1 + delta/u0)^2 / (u0^2 - q2) * exp(-t0*(u0^2-q2))
             * sum_{j=0}^{ell+2} binom(ell+2, j) u0^{ell+2-j} j! / (2*t0*u0)^{j+1}.
    """
    assert gamma_arb >= arb(1), "Momentum tail proof requires gamma >= 1"
    d_max = max(abs(c) for c in d_int)
    X_cut = arb(nmax + 1) - arb(d_max) / arb(2)
    R_cut = X_cut / gamma_arb
    delta = arb(3).sqrt() / arb(2)
    u0 = R_cut - arb(2) * delta
    assert u0 > arb(0), f"u0 must be positive, got {u0}"
    gap = u0 * u0 - q2_arb
    assert gap > arb(0), f"u0^2 must exceed q2, got {gap}"
    assert arb(2) * t0_arb * u0 * u0 > arb(ell), "Monotonicity condition 2*t0*u0^2 > ell violated"
    C_ell = arb(1) if ell == 0 else (arb(5) / (arb(4) * arb.pi())).sqrt()
    lam = arb(2) * t0_arb * u0
    p = ell + 2
    poly_int = arb(0)
    for j in range(p + 1):
        poly_int += arb(math.comb(p, j) * math.factorial(j)) * (u0 ** (p - j)) / (lam ** (j + 1))
    pref = arb(4) * arb.pi() * C_ell * gamma_arb * ((arb(1) + delta / u0) ** 2) / gap
    bound = pref * (-t0_arb * gap).exp() * poly_int
    return bound.upper(), float(u0.lower())


def arb_tail_upper_w(wmax, q2_arb, t0_arb, ell):
    """Rigorous upper bound for omitted dual-space sum w not in [-wmax, wmax]^3.

    Proof:
      For gamma >= 1, y = gamma(w) satisfies |y| >= |w| >= W + 1 (W = wmax), so alpha = pi^2 |y|^2
      satisfies alpha >= pi^2 |w|^2 >= alpha_0 = pi^2 (W+1)^2. Let s_* = alpha / t0 and A = pi^2 / t0.
      Substituting s = alpha/t in I_l(alpha) = int_0^{t0} dt t^{-(3/2+l)} exp(t q2 - alpha/t):
        I_l(alpha) <= exp(t0 max(0, q2)) * alpha^{-(1/2+l)} * int_{s_*}^inf s^{l-1/2} exp(-s) ds.
      - For l = 0: s^{-1/2} <= s_*^{-1/2}, so |w_0(y)| I_0(alpha) <= exp(t0 q_+) * (sqrt(t0)/alpha_0) * exp(-A |w|^2).
      - For l = 2: (1+x)^{3/2} <= 1 + (3/2)x + x^2 for all x >= 0 (verified by squaring), so
        int_{s_*}^inf s^{3/2} e^{-s} ds <= s_*^{3/2} e^{-s_*} (1 + 3/(2 s_*) + 2/s_*^2).
        With |w_2(y)| <= C_2 |y|^2 = C_2 alpha/pi^2, alpha^{3/2} cancels cleanly:
        |w_2(y)| I_2(alpha) <= (C_2 / (pi^2 t0^{3/2})) exp(t0 q_+) (1 + 3/(2 s_0) + 2/s_0^2) exp(-A |w|^2).
      Finally, the 3D tail sum factors into 1D sums:
        sum_{w not in [-W, W]^3} exp(-A |w|^2) = (S_in + tau)^3 - S_in^3 = 3 S_in^2 tau + 3 S_in tau^2 + tau^3,
      where S_in = 1 + 2 sum_{k=1}^W exp(-A k^2) and tau = 2 sum_{k=W+1}^inf exp(-A k^2)
      <= 2 exp(-A (W+1)^2) / (1 - exp(-2 A (W+1))).
    """
    pi2 = arb.pi() ** 2
    A = pi2 / t0_arb
    Wp1 = arb(wmax + 1)
    alpha0 = pi2 * Wp1 * Wp1
    s0 = alpha0 / t0_arb
    q_pos = (t0_arb * q2_arb).max(arb(0))
    if ell == 0:
        per_term = (q_pos).exp() * t0_arb.sqrt() / alpha0
    else:
        C2 = (arb(5) / (arb(4) * arb.pi())).sqrt()
        fac_s = arb(1) + arb(3) / (arb(2) * s0) + arb(2) / (s0 * s0)
        per_term = (C2 / (pi2 * (t0_arb ** arb("1.5")))) * (q_pos).exp() * fac_s
    S_in = arb(1)
    for k in range(1, wmax + 1):
        S_in += arb(2) * (-A * arb(k * k)).exp()
    tau = arb(2) * (-A * Wp1 * Wp1).exp() / (arb(1) - (-arb(2) * A * Wp1).exp())
    sum_tail = arb(3) * S_in * S_in * tau + arb(3) * S_in * tau * tau + tau ** 3
    bound = per_term * sum_tail
    return bound.upper(), float(s0.lower())


def arb_dual_integral(q2_arb, alpha_w, t0_arb, ell):
    """Rigorous integral int_0^{t0} dt * t^{-(3/2+ell)} * exp(t*q2 - alpha_w/t).

    Split at t = u^2: 2 * int_0^{sqrt(t0)} du * u^{-(2+2*ell)} * exp(u^2*q2 - alpha_w/u^2).
    """
    umax = t0_arb.sqrt()
    q2_c = acb(q2_arb)
    aw_c = acb(alpha_w)
    pw = 2 + 2 * ell

    def integrand(u, _param=None):
        u2 = u * u
        return acb(2) * (u2 * q2_c - aw_c / u2).exp() / (u ** pw)

    # Skip numerical quadrature soundly when rigorous upper bound on [0, t0] is < 1e-35:
    # d/du ln(u^{-pw} exp(-aw/u^2)) = (2*aw - pw*u^2)/u^3 > 0 on (0, umax] whenever aw/t0 > pw/2.
    if alpha_w / t0_arb > arb(pw) / arb(2):
        q_pos = (t0_arb * q2_arb).max(arb(0))
        ub = arb(2) * (q_pos - alpha_w / t0_arb).exp() / (umax ** (pw - 1))
        if ub.upper() < arb("1e-35"):
            return arb(0, ub.upper())

    # Cut tiny lower endpoint umin where exp(t0*max(0,q2) - aw/umin^2) / umin^pw is negligible.
    target = arb(160) + (t0_arb * q2_arb).max(arb(0))
    umin = (alpha_w / target).sqrt()
    if umin >= umax:
        # If aw/t0 > pw/2 then u^{-pw} exp(-aw/u^2) is strictly increasing on (0, umax].
        assert alpha_w / t0_arb > arb(pw) / arb(2)
        val_max = arb(2) * (t0_arb * q2_arb.max(arb(0)) - alpha_w / t0_arb).exp() / (umax ** pw)
        return arb(0).union(val_max * umax)

    # Lower tail [0, umin]: aw/umin^2 = target >= 160 > pw/2, so integrand envelope is strictly increasing.
    assert alpha_w / (umin * umin) > arb(pw) / arb(2)
    tail_val = arb(2) * (umin * umin * q2_arb.max(arb(0)) - alpha_w / (umin * umin)).exp() / (umin ** pw)
    low_tail = arb(0).union(tail_val * umin)

    main = acb.integral(integrand, acb(umin), acb(umax), rel_tol=arb("1e-35"), abs_tol=arb("1e-45")).real
    return main + low_tail


def arb_luscher_Z(ell, q2_arb, d_int, gamma_arb, t0_arb=arb(1), nmax=11, wmax=4, return_meta=False):
    """Rigorous Arb evaluation of Z_{l0}^d(1; q^2; gamma) for l in {0, 2}."""
    assert ell in (0, 2)
    d = (arb(d_int[0]), arb(d_int[1]), arb(d_int[2]))
    inv_g = arb(1) / gamma_arb
    c20 = (arb(5) / (arb(16) * arb.pi())).sqrt()

    def Y20_solid(v):
        return c20 * (arb(2) * v[2] * v[2] - v[0] * v[0] - v[1] * v[1])

    sum_r = arb(0)
    for nx in range(-nmax, nmax + 1):
        for ny in range(-nmax, nmax + 1):
            for nz in range(-nmax, nmax + 1):
                x = (arb(nx) + arb(d_int[0]) / 2, arb(ny) + arb(d_int[1]) / 2, arb(nz) + arb(d_int[2]) / 2)
                r = arb_apply_gamma_map(x, d, inv_g)
                r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2]
                diff = r2 - q2_arb
                if diff.contains(arb(0)):
                    raise ValueError(f"Hit free pole at r2={r2}, q2={q2_arb}")
                wt = arb(1) if ell == 0 else Y20_solid(r)
                sum_r += wt * (-t0_arb * diff).exp() / diff

    # Rigorous momentum-space lattice tail bound (exact cube-diameter + Jacobian gamma)
    r_tail, r_u0 = arb_tail_upper_r(nmax, d_int, gamma_arb, q2_arb, t0_arb, ell)
    sum_r = sum_r + arb(0, r_tail)

    if ell == 0:
        # w = 0 term: gamma * pi^{3/2} * (-2/sqrt(t0) * exp(t0*q2) + 4*q2 * int_0^{sqrt(t0)} exp(u^2*q2) du)
        q2_c = acb(q2_arb)
        umax = t0_arb.sqrt()
        i_w0 = acb.integral(lambda u, _: (u * u * q2_c).exp(), acb(0), acb(umax),
                            rel_tol=arb("1e-35"), abs_tol=arb("1e-45")).real
        w0_term = gamma_arb * (arb.pi() ** arb("1.5")) * (
            -arb(2) / t0_arb.sqrt() * (t0_arb * q2_arb).exp() + arb(4) * q2_arb * i_w0
        )
    else:
        w0_term = arb(0)

    sum_w = arb(0)
    pi2 = arb.pi() ** 2
    for wx in range(-wmax, wmax + 1):
        for wy in range(-wmax, wmax + 1):
            for wz in range(-wmax, wmax + 1):
                if wx == 0 and wy == 0 and wz == 0:
                    continue
                parity = (wx * d_int[0] + wy * d_int[1] + wz * d_int[2]) & 1
                sign = arb(-1) if parity else arb(1)
                w = (arb(wx), arb(wy), arb(wz))
                gw = arb_apply_gamma_map(w, d, gamma_arb)
                wt = arb(1) if ell == 0 else Y20_solid(gw)
                if ell == 2 and wt.contains(arb(0)) and float(abs(wt)) == 0.0:
                    continue
                gw2 = gw[0] * gw[0] + gw[1] * gw[1] + gw[2] * gw[2]
                aw = pi2 * gw2
                itg = arb_dual_integral(q2_arb, aw, t0_arb, ell)
                sum_w += sign * wt * itg

    # Rigorous dual-space lattice tail bound (exact 1D-factorized Gaussian sum, zero magic constants)
    w_tail, w_s0 = arb_tail_upper_w(wmax, q2_arb, t0_arb, ell)
    sum_w = sum_w + arb(0, w_tail)

    if ell == 0:
        w_term = gamma_arb * (arb.pi() ** arb("1.5")) * sum_w
        out = (sum_r + w0_term + w_term) / (arb(4) * arb.pi()).sqrt()
        r_tail_z = (r_tail / (arb(4) * arb.pi()).sqrt()).upper()
        w_tail_z = (gamma_arb * (arb.pi() ** arb("1.5")) * w_tail / (arb(4) * arb.pi()).sqrt()).upper()
    else:
        out = sum_r - gamma_arb * (arb.pi() ** arb("3.5")) * sum_w
        r_tail_z = r_tail.upper()
        w_tail_z = (gamma_arb * (arb.pi() ** arb("3.5")) * w_tail).upper()
    if return_meta:
        meta = {
            "nmax": nmax, "wmax": wmax, "t0": float(t0_arb),
            "r_u0": round(r_u0, 6), "w_s0": round(w_s0, 6),
            "r_tail_bound": math.nextafter(float(r_tail_z), math.inf),
            "w_tail_bound": math.nextafter(float(w_tail_z), math.inf),
        }
        return out, meta
    return out


def arb_bisect_root(f, lo, hi, tol=arb("1e-25"), max_iter=200):
    """Guaranteed sign-change bisection returning rigorous interval enclosure."""
    flo = f(lo)
    fhi = f(hi)
    # Require strict opposite signs (interval endpoints strictly separated from 0)
    assert (flo > 0 and fhi < 0) or (flo < 0 and fhi > 0), f"No strict sign change on [{lo}, {hi}]: {flo}, {fhi}"
    pos_right = fhi > 0
    for _ in range(max_iter):
        if hi - lo <= tol:
            break
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm.contains(arb(0)):
            # Expand/return narrow bracket containing root safely
            return lo.union(hi)
        if (fm > 0) == pos_right:
            hi = mid
        else:
            lo = mid
    return lo.union(hi)


def run_cpp_verify(cpp_bin):
    out = subprocess.check_output([str(cpp_bin), "verify_json"], text=True)
    return json.loads(out)


def main():
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    out_path = repo_root / "data" / "arb_certified_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cpp_bin = repo_root / "src" / "toy_kmatrix_repair"
    if not cpp_bin.exists():
        raise FileNotFoundError(f"Expected compiled C++17 binary at {cpp_bin}")

    cpp_data = run_cpp_verify(cpp_bin)

    # 1. Cross-check Luscher Z_00 and Z_20 (Arb vs C++17 + t0 invariance)
    zeta_checks = []
    max_z00_diff = 0.0
    max_z20_diff = 0.0
    for row in cpp_data["luscher_zeta_benchmarks"]:
        q2 = arb(str(row["q2"]))
        d_int = tuple(row["d"])
        gamma = arb(str(row["gamma"]))
        z00_1, m00_1 = arb_luscher_Z(0, q2, d_int, gamma, t0_arb=arb(1), nmax=11, wmax=4, return_meta=True)
        z20_1, m20_1 = arb_luscher_Z(2, q2, d_int, gamma, t0_arb=arb(1), nmax=11, wmax=4, return_meta=True)
        # Verify t0-invariance on every benchmark (t0 = 0.75 vs 1.0)
        z00_a = arb_luscher_Z(0, q2, d_int, gamma, t0_arb=arb("0.75"), nmax=12, wmax=4)
        z20_a = arb_luscher_Z(2, q2, d_int, gamma, t0_arb=arb("0.75"), nmax=12, wmax=4)
        if not z00_1.overlaps(z00_a):
            raise AssertionError(f"Z00 t0-invariance failed for {row}: {z00_1} vs {z00_a}")
        if not z20_1.overlaps(z20_a):
            raise AssertionError(f"Z20 t0-invariance failed for {row}: {z20_1} vs {z20_a}")
        diff00 = abs(float(z00_1.mid()) - row["Z00"])
        diff20 = abs(float(z20_1.mid()) - row["Z20"])
        max_z00_diff = max(max_z00_diff, diff00)
        max_z20_diff = max(max_z20_diff, diff20)
        assert diff00 < 1e-11, f"Z00 Arb/C++ mismatch: {diff00}"
        assert diff20 < 1e-11, f"Z20 Arb/C++ mismatch: {diff20}"
        zeta_checks.append({
            "q2": row["q2"], "d": list(d_int), "gamma": row["gamma"],
            "Z00_arb": arb_fmt(z00_1, 30), "Z00_cpp": row["Z00"], "Z00_diff": diff00,
            "Z20_arb": arb_fmt(z20_1, 30), "Z20_cpp": row["Z20"], "Z20_diff": diff20,
            "Z00_tail_meta": m00_1, "Z20_tail_meta": m20_1,
            "t0_overlap_ok": bool(z00_1.overlaps(z00_a) and z20_1.overlaps(z20_a)),
        })

    # 2. All-8-row certified quartic ERE pole audit (arXiv:2611.07864v2 Table III / 2610.23332v2 Table V)
    # (isospin, ensemble, Mpi_MeV, MN_MeV, L_fm, inv_a0_fm-1, r0_fm, P0_fm3, pub_kappa_MeV, pub_kappa_err_MeV)
    a_cls = arb("0.0642")
    a_c103 = arb("0.0865")
    ere_rows = [
        (0, "C103", "709.0", "1603", 48 * a_c103, "-0.685", "1.763", "0.035", "-95.1", "8.3"),
        (0, "D251", "283.2", "1039", 64 * a_cls,  "-0.216", "2.22",  "0.26",  "-35",   "13"),
        (0, "J250", "199.4", "969",  64 * a_cls,  "-0.126", "2.15",  "0.13",  "-22",   "16"),
        (0, "Phys_iso", "138.1", "938.9", None,   "0.185",  "1.754", "0.043", "45.8",  "4.6"),
        (1, "C103", "709.0", "1603", 48 * a_c103, "-1.46",  "2.59",  "0.169", "-150",  "17"),
        (1, "D251", "283.2", "1039", 64 * a_cls,  "-1.29",  "5.8",   "0.83",  "-103",  "13"),
        (1, "J250", "199.4", "969",  64 * a_cls,  "-0.61",  "3.97",  "-0.36", "-70",   "13"),
        (1, "Phys_iso", "138.1", "938.9", None,   "-0.0452", "2.68", "-0.48", "-8.44", "0.62"),
    ]
    pole_audit = []
    for iso, ens, mp_s, mn_s, L_fm, ia_s, r0_s, p0_s, pk_s, pke_s in ere_rows:
        mp = arb(mp_s)
        mn = arb(mn_s)
        ia = arb(ia_s)
        r0 = arb(r0_s)
        p0 = arb(p0_s)
        pk = arb(pk_s)
        pke = arb(pke_s)
        # Solve -ia - 0.5*r0*k^2 + p0*k^4 + k = 0 for k in fm^-1 near pk/HC
        def g(kf):
            return -ia - arb("0.5") * r0 * kf * kf + p0 * (kf ** 4) + kf
        k_guess = float(pk / HC_MEV_FM)
        lo = arb(str(k_guess - 0.15))
        hi = arb(str(k_guess + 0.15))
        # Narrow bracket robustly around the physical/virtual pole closest to k_guess
        grid = [k_guess + 0.01 * j for j in range(-20, 21)]
        found = None
        for a0_g, b0_g in zip(grid[:-1], grid[1:]):
            fa, fb = g(arb(str(a0_g))), g(arb(str(b0_g)))
            if (fa > 0 and fb < 0) or (fa < 0 and fb > 0):
                cand = arb_bisect_root(g, arb(str(a0_g)), arb(str(b0_g)))
                if found is None or abs(float(cand.mid()) - k_guess) < abs(float(found.mid()) - k_guess):
                    found = cand
        assert found is not None, f"Failed to bracket quartic ERE pole for {iso} {ens}"
        k_mev = found * HC_MEV_FM
        B_rel = arb(2) * mn - arb(2) * (mn * mn - k_mev * k_mev).sqrt()
        B_nr = k_mev * k_mev / mn
        kap_lhc = mp / 2
        frac_lhc = abs(k_mev) / kap_lhc
        diff_sig = abs(float(k_mev.mid()) - float(pk)) / float(pke)
        fv_lhc_ratio = None
        if L_fm is not None:
            lhc_gap = (mp * mp / 4 - k_mev * k_mev)
            if lhc_gap > 0:
                kap_eff_fm = lhc_gap.sqrt() / HC_MEV_FM
                fv_lhc_ratio = float(((-kap_eff_fm * L_fm).exp() / (-(mp / HC_MEV_FM) * L_fm).exp()).mid())
        pole_audit.append({
            "isospin": iso, "ensemble": ens,
            "kappa_arb_MeV": arb_fmt(k_mev, 28),
            "kappa_pub_MeV": float(pk), "kappa_pub_err_MeV": float(pke),
            "diff_in_pub_sigma": round(diff_sig, 4),
            "B_rel_MeV": arb_fmt(B_rel, 28),
            "B_rel_minus_NR_MeV": float((B_rel - B_nr).mid()),
            "abs_kappa_over_lhc": float(frac_lhc.mid()),
            "fv_lhc_over_Mpi_enhancement": round(fv_lhc_ratio, 3) if fv_lhc_ratio is not None else None,
        })

    # 3. KSW MSbar audit (arXiv:2611.07864v2 Eqs. (A1)-(A2), (C1), Table V)
    def MN_bchpt(mp_mev, M0=arb("0.8919"), c1=arb("-0.780"), g=arb("11.2")):
        mp_g = mp_mev / arb(1000)
        return (M0 - arb(4) * c1 * mp_g * mp_g - arb(3) * g * g * (mp_g ** 3) / (arb(32) * arb.pi() * M0 * M0)) * arb(1000)

    def ksw_msbar(mp_mev, C0, D2, C2, g=arb("11.2"), mu_mev=arb(300)):
        mp = mp_mev / HC_MEV_FM
        mu = mu_mev / HC_MEV_FM
        mn = MN_bchpt(mp_mev, g=g) / HC_MEV_FM
        log_term = ((mu / mp) ** 2).log()
        inv_a = (arb(4) * arb.pi() / (mn * C0)) * (
            arb(1) - mp * mp * D2 / C0
            + (g * g / (arb(8) * arb.pi())) * (
                -mp / mn + (C0 / (arb(8) * arb.pi())) * (mp * mp + arb("0.5") * mp * mp * log_term)
            )
        )
        r0 = (g * g / (arb(8) * arb.pi() * mn)) * (
            arb(1) - arb(32) * arb.pi() / (arb(3) * mp * mn * C0)
            + arb(32) * (arb.pi() ** 2) / (mp * mp * mn * mn * C0 * C0)
        ) + arb(8) * arb.pi() * C2 / (mn * C0 * C0)
        # Estimate |A_0 / A_-1| at threshold p=0 from NLO correction inside bracket of 1/a_0:
        # Since 1/a_0 = 1/a_0^LO * (1 - A_0/A_-1 + ...), delta_frac = bracket - 1
        a0_over_am1 = -(inv_a * mn * C0 / (arb(4) * arb.pi()) - arb(1))
        return inv_a, r0, a0_over_am1

    ksw_audit = {}
    for label, C0_s, D2_s, C2_s, lo_s, hi_s in [
        ("I0_deuteron", "14.6", "52", "52", "200", "260"),
        ("I1_dineutron", "13.3", "76", "76", "110", "145"),
    ]:
        C0, D2, C2 = arb(C0_s), arb(D2_s), arb(C2_s)
        pts = {}
        for mp_s in ["138.1", "199.4", "283.2"]:
            ia, r0, ratio = ksw_msbar(arb(mp_s), C0, D2, C2)
            pts[mp_s] = {
                "inv_a0_fm-1": float(ia.mid()),
                "r0_fm": float(r0.mid()),
                "A0_over_Am1_p0": float(ratio.mid()),
            }
        # Certified unitary pion mass M_pi* where 1/a0(M_pi*) = 0
        mstar = arb_bisect_root(lambda mp: ksw_msbar(mp, C0, D2, C2)[0], arb(lo_s), arb(hi_s))
        # Central-difference derivative in Arb at physical point Mpi = 138.1 MeV
        mp0 = arb("138.1")
        h = arb("1e-6")
        ia_p, r0_p, _ = ksw_msbar(mp0 + h, C0, D2, C2)
        ia_m, r0_m, _ = ksw_msbar(mp0 - h, C0, D2, C2)
        dia_dMpi = ((ia_p - ia_m) / (arb(2) * h)) * HC_MEV_FM  # dimensionless
        dr0_dMpi = ((r0_p - r0_m) / (arb(2) * h)) / HC_MEV_FM
        ksw_audit[label] = {
            "C0_fm2": float(C0), "D2_fm4": float(D2), "C2_fm4": float(C2),
            "points": pts,
            "Mpi_star_MeV": arb_fmt(mstar, 28),
            "d_inva0_dMpi_phys": float(dia_dMpi.mid()),
            "d_r0_dMpi_phys_MeV-2": float(dr0_dMpi.mid()),
        }

    # 4. Implicit-function check of arXiv:2611.07864v2 Table II (d kappa / d Mpi & BBN d ln B_d / d ln Mpi)
    # Physical I=0: inv_a0=0.185 fm^-1, r0=1.754 fm, P0=0.043 fm^3, kappa=45.8 MeV, Mpi=138.1 MeV, MN=938.9 MeV
    ift_checks = []
    for iso, scheme, da_pub, dk_pub, dke_pub, r0_s, p0_s, k_s, mn_s in [
        (0, "Weinberg", "-0.35", "-0.56", "0.10", "1.754", "0.043", "45.8", "938.9"),
        (0, "KSW",      "-0.16", "-0.24", "0.19", "1.754", "0.043", "45.8", "938.9"),
        (1, "Weinberg", "-0.39", "-0.35", "0.05", "2.68",  "-0.48", "-8.44", "938.9"),
        (1, "KSW",      "-0.85", "-0.77", "0.14", "2.68",  "-0.48", "-8.44", "938.9"),
    ]:
        da = arb(da_pub)
        r0 = arb(r0_s)
        p0 = arb(p0_s)
        kf = arb(k_s) / HC_MEV_FM
        denom = arb(1) - r0 * kf + arb(4) * p0 * (kf ** 3)
        dk_pred = da / denom  # ignoring subleading dr0/dMpi, dP0/dMpi
        z_diff = abs(float(dk_pred.mid()) - float(dk_pub)) / float(dke_pub)
        bbn_dlnB_dlnM = None
        if iso == 0:
            # B_d = 2*MN - 2*sqrt(MN^2 - kappa^2), dB/dkappa = 2*kappa / sqrt(MN^2 - kappa^2)
            mp0 = arb("138.1")
            mn0 = arb(mn_s)
            k_m = arb(k_s)
            B0 = arb(2) * mn0 - arb(2) * (mn0 * mn0 - k_m * k_m).sqrt()
            dB_dk = arb(2) * k_m / (mn0 * mn0 - k_m * k_m).sqrt()
            bbn_dlnB_dlnM = float((mp0 / B0 * dB_dk * arb(dk_pub)).mid())
        ift_checks.append({
            "isospin": iso, "scheme": scheme,
            "d_inva0_dMpi_pub": float(da),
            "denom_1_minus_r0k_plus_4P0k3": float(denom.mid()),
            "d_kappa_dMpi_IFT_approx": float(dk_pred.mid()),
            "d_kappa_dMpi_pub": float(dk_pub),
            "diff_in_pub_sigma": round(z_diff, 4),
            "BBN_dlnB_dlnMpi_approx": round(bbn_dlnB_dlnM, 3) if bbn_dlnB_dlnM is not None else None,
        })

    # 5. Coupled-channel 3S1-3D1 moving-frame S-D mixing shift demo at d=(0,0,1), q_box^2=0.35, gamma=1.06
    # Derive F_tilde_{00;00} and F_tilde_{20;00} directly using normalized Y_00 = 1/sqrt(4*pi) and
    # Y_20 = sqrt(5/(16*pi))*(3 cos^2(theta) - 1):
    #   4*pi * Y_20^* * Y_00 * r^2 = sqrt(4*pi) * Y_20_solid(r)
    #   => |F_tilde_{20;00}| = Z_20 / (pi^{3/2} * gamma * q_box^3) =: f_20  (NO extra 1/sqrt(5) factor!).
    # (By comparison, the Rummukainen-Gottlieb w_20 = f_20 / sqrt(5) carries 1/sqrt(2l+1) = 1/sqrt(5).)
    # In the Rayleigh (-i)^l / coordinate-space Blatt-Biedenharn basis (i^{l-l'} = -1 for |l-l'|=2,
    # matching the physical eps_1 > 0 sign of NN phenomenology and arXiv:2610.23332v2 D251 Pref001 A2/E):
    #   F_tilde^{(Lambda)} = [[-w_00, +c_Lambda * f_20], [+c_Lambda * f_20, F_22^{(Lambda)}]],
    #   K_tilde^{-1}       = R^T(eps_1) diag(cot d_a, cot d_b) R(eps_1),  R = [[cos, sin], [-sin, cos]].
    # Taking cot d_b -> inf in det[F_tilde + K_tilde^{-1}] = 0 yields EXACTLY:
    #   cot d_a = w_00 cos^2(eps_1) - F_22 sin^2(eps_1) - c_Lambda * f_20 * sin(2 eps_1),
    # with O(eps_1) shift Delta(cot d_a)|_Lambda = -2 * c_Lambda * f_20 * eps_1 (independent of F_22).
    # Note: flipping |2, m_l> -> -|2, m_l> flips BOTH F_tilde_{02} and K_tilde^{-1}_{02} simultaneously,
    # leaving Delta(cot d_a) strictly basis-invariant.
    q2_demo = arb("0.35")
    gamma_demo = arb("1.06")
    z00_d = arb_luscher_Z(0, q2_demo, (0, 0, 1), gamma_demo, nmax=11, wmax=4)
    z20_d = arb_luscher_Z(2, q2_demo, (0, 0, 1), gamma_demo, nmax=11, wmax=4)
    qbox_d = q2_demo.sqrt()
    w00_d = z00_d / ((arb.pi() ** arb("1.5")) * gamma_demo * qbox_d)
    f20_d = z20_d / ((arb.pi() ** arb("1.5")) * gamma_demo * (qbox_d ** 3))
    w20_rg_d = f20_d / arb(5).sqrt()
    cg_A2 = -(arb(2) / arb(5)).sqrt()
    cg_E = (arb(1) / arb(10)).sqrt()
    eps1_demo = arb("0.03")  # ~1.72 deg typical low-energy BB mixing angle

    # Linearized O(eps_1) shifts
    shift_A2 = -arb(2) * cg_A2 * f20_d * eps1_demo
    shift_E = -arb(2) * cg_E * f20_d * eps1_demo
    helicity_avg_shift = (shift_A2 + arb(2) * shift_E) / arb(3)
    assert helicity_avg_shift.contains(arb(0)) and abs(float(helicity_avg_shift.mid())) < 1e-40

    # Verify A2 and E SEPARATELY against (a) exact cot(d_b)->inf analytic QC and
    # (b) direct numerical root of full 2x2 det[F_tilde + K_tilde^{-1}] = 0 at cot(d_b) = 1e20!
    def solve_det2x2_cot_a(cg_val, F22_val, cb_val):
        ce = eps1_demo.cos()
        se = eps1_demo.sin()
        s2 = (arb(2) * eps1_demo).sin()
        def det_fn(ca):
            k00 = ce * ce * ca + se * se * cb_val
            k22 = se * se * ca + ce * ce * cb_val
            k02 = arb("0.5") * s2 * (ca - cb_val)
            return (k00 - w00_d) * (k22 + F22_val) - (k02 + cg_val * f20_d) ** 2
        # Bracket linear equation in ca tightly around exact inf-cb limit
        ca_ref = w00_d * ce * ce - F22_val * se * se - cg_val * f20_d * s2
        return arb_bisect_root(det_fn, ca_ref - arb("1e-3"), ca_ref + arb("1e-3"), tol=arb("1e-24"))

    cb_big = arb("1e20")
    ca_A2_exact_0 = w00_d * (eps1_demo.cos() ** 2) - cg_A2 * f20_d * (arb(2) * eps1_demo).sin()
    ca_E_exact_0 = w00_d * (eps1_demo.cos() ** 2) - cg_E * f20_d * (arb(2) * eps1_demo).sin()
    ca_A2_det = solve_det2x2_cot_a(cg_A2, arb(0), cb_big)
    ca_E_det = solve_det2x2_cot_a(cg_E, arb(0), cb_big)
    assert abs((ca_A2_det - ca_A2_exact_0).abs_upper()) < arb("1e-17")
    assert abs((ca_E_det - ca_E_exact_0).abs_upper()) < arb("1e-17")
    # Also check O(eps_1) shift is unaffected by F_22 (only shifts at O(eps_1^2)):
    ca_A2_exact_F10 = ca_A2_exact_0 - arb(10) * (eps1_demo.sin() ** 2)
    ca_E_exact_F10 = ca_E_exact_0 - arb(10) * (eps1_demo.sin() ** 2)
    ca_A2_det_F10 = solve_det2x2_cot_a(cg_A2, arb(10), cb_big)
    ca_E_det_F10 = solve_det2x2_cot_a(cg_E, arb(10), cb_big)
    assert abs((ca_A2_det_F10 - ca_A2_exact_F10).abs_upper()) < arb("1e-17")
    assert abs((ca_E_det_F10 - ca_E_exact_F10).abs_upper()) < arb("1e-17")
    # Verify exact O(eps_1^2) difference between linearized shift and exact decoupled-D-wave shift
    rem_A2 = (ca_A2_exact_0 - w00_d) - shift_A2
    rem_E = (ca_E_exact_0 - w00_d) - shift_E
    assert rem_A2.abs_upper() < arb("2e-3") and rem_E.abs_upper() < arb("2e-3")
    # Separate tiny-eps1 linearized QC derivative check at eps1 = 1e-8 (verifies both magnitude & sign independently)
    eps_lin = arb("1e-8")
    ce_l, se_l, s2_l = eps_lin.cos(), eps_lin.sin(), (arb(2) * eps_lin).sin()
    ca_A2_lin = w00_d * ce_l * ce_l - cg_A2 * f20_d * s2_l
    ca_E_lin = w00_d * ce_l * ce_l - cg_E * f20_d * s2_l
    lin_rel_err_A2 = float((((ca_A2_lin - w00_d) / eps_lin) - (-arb(2) * cg_A2 * f20_d)).abs_upper() / abs(shift_A2 / eps1_demo).lower())
    lin_rel_err_E = float((((ca_E_lin - w00_d) / eps_lin) - (-arb(2) * cg_E * f20_d)).abs_upper() / abs(shift_E / eps1_demo).lower())
    assert lin_rel_err_A2 < 1e-7 and lin_rel_err_E < 1e-7

    sd_demo = {
        "q2_box": float(q2_demo), "d": [0, 0, 1], "gamma": float(gamma_demo),
        "eps1_rad": float(eps1_demo),
        "convention": "Rayleigh (-i)^l / coordinate-space BB (F_00=-w00, F_02=+c*f20, f20=Z20/(pi^{3/2} gamma q_box^3), no 1/sqrt(5)); physical shift invariant under |2>->-|2>",
        "w00": arb_fmt(w00_d, 28),
        "f20_normalized_Y20": arb_fmt(f20_d, 28),
        "w20_RG_for_reference": arb_fmt(w20_rg_d, 28),
        "shift_cot_delta_A2": arb_fmt(shift_A2, 28),
        "shift_cot_delta_E": arb_fmt(shift_E, 28),
        "exact_inf_cb_shift_A2_F22_0": arb_fmt(ca_A2_exact_0 - w00_d, 28),
        "exact_inf_cb_shift_E_F22_0": arb_fmt(ca_E_exact_0 - w00_d, 28),
        "det2x2_cot_delta_alpha_A2_cb1e20": arb_fmt(ca_A2_det, 20),
        "det2x2_cot_delta_alpha_E_cb1e20": arb_fmt(ca_E_det, 20),
        "lin_qc_rel_err_A2_eps1e8": lin_rel_err_A2,
        "lin_qc_rel_err_E_eps1e8": lin_rel_err_E,
        "helicity_avg_residual_arb": arb_fmt(helicity_avg_shift, 20),
    }

    # 6. Arb cross-check of repaired C++17 toy K-matrix poles (representative sample: task=0, fam=0, step=0)
    s0 = cpp_data["repaired_legacy_samples"][0]
    m_a, g1_a, c1_a, c2_a, d_a = arb(str(s0["m"])), arb(str(s0["g1"])), arb(str(s0["c1"])), arb(str(s0["c2"])), arb(str(s0["d"]))
    # On physical sheet k1 = +i*kappa, E = -kappa^2, channel-1 factor: (m + kappa^2)(1 + kappa*c1) + kappa*g1^2 = 0
    def ch1_phys(kap):
        return (m_a + kap * kap) * (arb(1) + kap * c1_a) + kap * g1_a * g1_a
    # Note s0 has c1=-0.2, g1~0.434, m=2 -> deep bound state near kappa ~ 5!
    kap_arb = arb_bisect_root(ch1_phys, arb("3.0"), arb("8.0"))
    E_deep_arb = -kap_arb * kap_arb
    # Match against C++17 physical bound pole
    cpp_deep = [p for p in s0["poles"] if p["s1"] == 1 and abs(p["im"]) < 1e-10 and p["re"] < -4.0]
    assert len(cpp_deep) >= 1, "C++17 did not recover deep bound pole"
    deep_diff = abs(float(E_deep_arb.mid()) - cpp_deep[0]["re"])
    assert deep_diff < 1e-10
    # Verify spurious ch2 energy d - 1/c2^2 has zero S_11 residue in Arb
    z_sp_arb = d_a - arb(1) / (c2_a * c2_a)
    sp_diff = abs(float(z_sp_arb.mid()) - s0["spurious_ch2_energy"])
    assert sp_diff < 1e-12
    toy_arb_check = {
        "sample": {"task": 0, "fam": 0, "step": 0},
        "deep_bound_E_arb": arb_fmt(E_deep_arb, 28),
        "deep_bound_E_cpp": cpp_deep[0]["re"],
        "arb_cpp_diff": deep_diff,
        "spurious_ch2_E_arb": float(z_sp_arb.mid()),
        "missed_by_legacy_abs4": bool(abs(float(E_deep_arb.mid())) > 4.0),
        "coupled_unitarity_max_err_cpp": cpp_data["coupled_unitarity_max_err"],
    }

    res = {
        "problem": "PC-014836",
        "arb_dps": 50,
        "luscher_zeta_cross_check": {
            "count": len(zeta_checks),
            "max_Z00_arb_cpp_diff": max_z00_diff,
            "max_Z20_arb_cpp_diff": max_z20_diff,
            "all_t0_invariant": all(z["t0_overlap_ok"] for z in zeta_checks),
            "benchmarks": zeta_checks,
        },
        "ere_quartic_pole_audit": pole_audit,
        "ksw_msbar_audit": ksw_audit,
        "ift_tableII_check": ift_checks,
        "coupled_3S1_3D1_moving_frame_demo": sd_demo,
        "toy_kmatrix_arb_cross_check": toy_arb_check,
    }

    if "--verify" in sys.argv:
        existing = json.loads(out_path.read_text())
        if existing != res:
            raise AssertionError("Mismatch between recomputed arb_certified_results and committed JSON")
        print(
            f"ARB_CERT_OK dps=50 zeta={len(zeta_checks)}/{len(zeta_checks)} "
            f"max_Z00_diff={max_z00_diff:.3e} max_Z20_diff={max_z20_diff:.3e} "
            f"poles={len(pole_audit)}/8 deep_E={float(E_deep_arb.mid()):.6f} "
            f"KSW_I0_Mstar={ksw_audit['I0_deuteron']['Mpi_star_MeV']['mid_f64']:.3f}MeV"
        )
    else:
        out_path.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
        print(f"WROTE {out_path}")


if __name__ == "__main__":
    main()
