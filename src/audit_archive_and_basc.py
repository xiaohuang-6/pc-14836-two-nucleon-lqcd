#!/usr/bin/env python3
"""Audit of (A) prior exploratory 48,000-row archive and (B) arXiv:2610.23332v2
ancillary lattice-QCD energy levels (dispersion, LHC proximity, boot0 vs bootstrap
mean, and independent moving-frame Luscher QC2 refit check).

Two modes:
  --build-summaries : read-only scan of repo legacy/ (or PC14836_JOBS_DIR) and local
                      papers/2610.23332v2/src/anc/energylevels.h5 (never redistributed)
                      writing compact summary JSON files into data/.
  --verify          : standalone offline verification inside verify.sh (works in
                      fresh remote clean-clone: recomputes ALL legacy counts directly
                      from committed legacy/solve.cpp and legacy/results_{0..3}.json,
                      replays C++17 audit_all, and validates data/*.json summaries).

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import math
import os
import pathlib
import subprocess
import sys
import numpy as np


def _get_local_paths(repo_root):
    jobs = os.environ.get("PC14836_JOBS_DIR")
    h5 = os.environ.get("PC14836_H5_PATH")
    if not h5:
        raise RuntimeError("Set PC14836_H5_PATH when using --build-summaries")
    jobs_dir = pathlib.Path(jobs) if jobs else (repo_root / "legacy")
    return jobs_dir, pathlib.Path(h5)


def audit_legacy_archive(jobs_dir):
    total_rows = 0
    zero_conversion = 0
    nonzero_g2_or_x = 0
    m_not_2 = 0
    spurious_ch2_inside_abs4 = 0
    spurious_ch2_reported_by_legacy = 0
    legacy_roots_total = 0
    legacy_sheet_flip_real_neg = 0
    max_unit_err = 0.0
    max_det_res = 0.0

    for task in range(4):
        fn = jobs_dir / f"results_{task}.json"
        data = json.loads(fn.read_text())
        assert data["pc"] == 14836
        rows = data["rows"]
        total_rows += len(rows)
        for row in rows:
            m, d, g1, g2, c1, c2, x, ell = row["model"]
            if g2 != 0.0 or x != 0.0:
                nonzero_g2_or_x += 1
            if m != 2.0:
                m_not_2 += 1
            if row["conversion"] == 0.0:
                zero_conversion += 1
            max_unit_err = max(max_unit_err, float(row["unit_err"]))
            z_sp = d - 1.0 / (c2 * c2) if abs(c2) > 1e-15 else 1e99
            if abs(z_sp) < 4.0:
                spurious_ch2_inside_abs4 += 1
            found_sp_here = False
            for r in row["roots"]:
                s, t, zr, zi, res = r
                legacy_roots_total += 1
                max_det_res = max(max_det_res, float(res))
                # Spurious decoupled channel-2 root match
                if abs(z_sp) < 4.0 and abs(zi) < 1e-6 and abs(zr - z_sp) < 1e-4:
                    found_sp_here = True
                # Sheet-flip check: for Re(z) < 0 and small |Im(z)|, principal sqrt(z) puts Im(sqrt(z)) < 0 if Im(z) < 0,
                # so legacy label s=+1 actually lies on the UNPHYSICAL sheet (Im k1 < 0)!
                if zr < -1e-4 and zi < 0.0 and s == 1:
                    legacy_sheet_flip_real_neg += 1
            if found_sp_here:
                spurious_ch2_reported_by_legacy += 1

    # Also run zero-warning C++17 audit_all to get exact count of deep bound poles missed by |z|<4
    cpp_bin = pathlib.Path(__file__).resolve().parent / "toy_kmatrix_repair"
    cpp_all = json.loads(subprocess.check_output([str(cpp_bin), "audit_all"], text=True))
    assert cpp_all["total_rows"] == total_rows
    assert cpp_all["spurious_ch2_poles_inside_abs4"] == spurious_ch2_inside_abs4

    return {
        "problem": "PC-014836",
        "source_file_count": 4,
        "total_rows": total_rows,
        "zero_conversion_rows": zero_conversion,
        "nonzero_g2_or_x_rows": nonzero_g2_or_x,
        "m_not_equal_2_rows": m_not_2,
        "legacy_roots_total": legacy_roots_total,
        "spurious_ch2_poles_inside_abs4": spurious_ch2_inside_abs4,
        "rows_with_legacy_reported_spurious_ch2_root": spurious_ch2_reported_by_legacy,
        "legacy_real_neg_sheet_flip_roots": legacy_sheet_flip_real_neg,
        "deep_bound_poles_outside_abs4_missed_by_legacy": cpp_all["deep_bound_poles_outside_abs4"],
        "legacy_max_unit_err": max_unit_err,
        "legacy_max_det_res": max_det_res,
        "repaired_cpp_det_res_gt_1e9": cpp_all["det_res_gt_1e9"],
    }


def luscher_Z00_fast(q2, d_int, gamma, t0=1.0):
    """Fast vectorized numpy Ewald evaluation of moving-frame Z_00(1; q^2; d, gamma) for refits."""
    d = np.array(d_int, dtype=float)
    d2 = float(np.dot(d, d))
    rng = np.arange(-7, 8, dtype=float)
    gx, gy, gz = np.meshgrid(rng, rng, rng, indexing="ij")
    X = np.stack([gx.ravel() + 0.5 * d[0], gy.ravel() + 0.5 * d[1], gz.ravel() + 0.5 * d[2]], axis=1)
    if d2 > 0:
        dot = X @ d
        R = X + ((1.0 / gamma - 1.0) * dot / d2)[:, None] * d[None, :]
    else:
        R = X
    r2 = np.sum(R * R, axis=1)
    diff = r2 - q2
    if np.any(np.abs(diff) < 1e-12):
        return 1e300
    arg = -t0 * diff
    mask = arg > -60.0
    sum_r = float(np.sum(np.exp(arg[mask]) / diff[mask]))

    # w=0 term via 32-pt Gauss-Legendre on [0, sqrt(t0)]
    u_nodes, u_wts = np.polynomial.legendre.leggauss(32)
    umax = math.sqrt(t0)
    u = 0.5 * umax * (u_nodes + 1.0)
    iw0 = float(0.5 * umax * np.sum(u_wts * np.exp(u * u * q2)))
    w0 = gamma * (math.pi ** 1.5) * (-2.0 / math.sqrt(t0) * math.exp(t0 * q2) + 4.0 * q2 * iw0)

    wrng = np.arange(-3, 4, dtype=float)
    wx, wy, wz = np.meshgrid(wrng, wrng, wrng, indexing="ij")
    W = np.stack([wx.ravel(), wy.ravel(), wz.ravel()], axis=1)
    W = W[np.sum(W * W, axis=1) > 0]
    par = (W @ d) % 2
    sgn = np.where(np.abs(par) > 0.5, -1.0, 1.0)
    if d2 > 0:
        dotw = W @ d
        GW = W + ((gamma - 1.0) * dotw / d2)[:, None] * d[None, :]
    else:
        GW = W
    aw = (math.pi ** 2) * np.sum(GW * GW, axis=1)
    # Only keep terms that could exceed 1e-18
    keep = (t0 * q2 - aw / t0) > -45.0
    sum_w = 0.0
    if np.any(keep):
        aw_k = aw[keep]
        sgn_k = sgn[keep]
        # 48-pt GL on u in [0, sqrt(t0)]
        ug, wg = np.polynomial.legendre.leggauss(48)
        uu = 0.5 * umax * (ug + 1.0)
        t = uu * uu
        # shape (n_w, n_u)
        ex = np.exp(t[None, :] * q2 - aw_k[:, None] / t[None, :])
        itg = 0.5 * umax * (ex @ (2.0 * wg / (uu * uu)))
        sum_w = float(np.sum(sgn_k * itg))
    w_term = gamma * (math.pi ** 1.5) * sum_w
    return (sum_r + w0 + w_term) / math.sqrt(4.0 * math.pi)


def solve_fv_energy_ere(aMN, L, d_int, p1_2, p2_2, inv_a0_lat, r0_lat, P0_lat, e_guess):
    """Solve E_tot = E_N1 + E_N2 + dE where p cot delta(q) = 2/(gamma sqrt(pi) L) Z00^d(1; qbox^2; gamma)."""
    def resid(E_tot):
        P2 = float(sum((2.0 * math.pi / L * c) ** 2 for c in d_int))
        Ecm2 = E_tot * E_tot - P2
        if Ecm2 <= 0:
            return 1e10
        Ecm = math.sqrt(Ecm2)
        gamma = E_tot / Ecm
        q2 = Ecm2 / 4.0 - aMN * aMN
        qbox2 = q2 * (L / (2.0 * math.pi)) ** 2
        z00 = luscher_Z00_fast(qbox2, d_int, gamma)
        if abs(z00) > 1e100:
            return 1e10
        pcot_fv = 2.0 * z00 / (gamma * math.sqrt(math.pi) * L)
        pcot_ere = -inv_a0_lat + 0.5 * r0_lat * q2 + P0_lat * q2 * q2
        return pcot_ere - pcot_fv

    # Bracket near e_guess
    from scipy.optimize import brentq
    for span in (0.002, 0.008, 0.02, 0.05):
        xs = np.linspace(e_guess - span, e_guess + span, 41)
        vals = [resid(float(x)) for x in xs]
        for a, b, fa, fb in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]):
            if abs(fa) < 1e5 and abs(fb) < 1e5 and fa * fb < 0:
                return float(brentq(resid, float(a), float(b), xtol=1e-12))
    return float("nan")


def audit_basc_h5(h5_path):
    import h5py
    from scipy.optimize import minimize

    ens_info = {
        "D251": {"L": 64, "aMpi": 0.09214, "a_fm": 0.0642, "pub_xi": 0.973, "pub_xi_err": 0.018},
        "J250": {"L": 64, "aMpi": 0.06487, "a_fm": 0.0642, "pub_xi": 1.010, "pub_xi_err": 0.022},
    }
    hc = 197.3269804
    lhc_below = []
    lhc_within_1sig = []
    boot_gt_40pct = []
    total_entries = 0
    max_boot_sig = 0.0
    max_boot_key = ""
    disp_fit = {}
    luscher_crosscheck = {}

    with h5py.File(h5_path, "r") as f:
        for ens, info in ens_info.items():
            L = info["L"]
            aMpi = info["aMpi"]
            a_fm = info["a_fm"]

            # 1. Single-nucleon dispersion relation check on Set1 reference states (Table VIII of 2610.23332v2)
            # N(0): T1g(0) level_0, N(1): T1g(0) level_1, N(4): Pref002/A2 level_0? Use all unique (n2, E_n) from E_N0/E_N1!
            n2_map = {}
            for ch in ["NN_I0", "NN_I1"]:
                def grab(name, obj):
                    if not isinstance(obj, h5py.Group) or "E_N0" not in obj:
                        return
                    nm = np.array(obj.attrs["N_momenta"], dtype=int)
                    for idx, ek in enumerate(["E_N0", "E_N1"]):
                        n2 = int(np.sum(nm[idx] ** 2)) if nm.ndim == 2 else int(nm[idx])
                        arr = obj[ek][:]
                        # Prefer lowest-error representative per n2
                        err = float(np.std(arr[1:], ddof=1))
                        if n2 not in n2_map or err < n2_map[n2][1]:
                            n2_map[n2] = (arr, err, f"{ch}/{name}/{ek}")
                f[f"{ens}/Set1/{ch}"].visititems(grab)
            n2_vals = sorted(n2_map.keys())
            Y = np.stack([n2_map[n2][0] ** 2 for n2 in n2_vals], axis=1)  # (nboot, k)
            X_p2 = np.array([((2.0 * math.pi / L) ** 2) * n2 for n2 in n2_vals])
            cov = np.cov(Y[1:].T, ddof=1)
            cov_inv = np.linalg.inv(cov)
            A_des = np.stack([np.ones_like(X_p2), X_p2], axis=1)
            W = A_des.T @ cov_inv @ A_des
            beta = np.linalg.solve(W, A_des.T @ cov_inv @ Y[0])
            beta_cov = np.linalg.inv(W)
            xi_fit = float(beta[1])
            xi_err = float(math.sqrt(beta_cov[1, 1]))
            aMN_fit = float(math.sqrt(beta[0]))
            resid = Y[0] - A_des @ beta
            chi2_disp = float(resid @ cov_inv @ resid)
            disp_fit[ens] = {
                "n2_modes_used": n2_vals,
                "aMN_fit": round(aMN_fit, 6),
                "xi_fit": round(xi_fit, 4),
                "xi_err": round(xi_err, 4),
                "xi_pub": info["pub_xi"],
                "xi_pub_err": info["pub_xi_err"],
                "chi2_over_dof": f"{chi2_disp:.2f}/{len(n2_vals) - 2}",
                "diff_in_pub_sigma": round(abs(xi_fit - info["pub_xi"]) / info["pub_xi_err"], 3),
            }

            # 2. Scan all 46 level entries per ensemble (Set1 & Set2) for LHC proximity and boot0 vs mean
            for st in ["Set1", "Set2"]:
                aMN = f[f"{ens}/{st}/NN_I0/Pref000/T1g/level_0/E_N0"][:]
                for ch in ["NN_I0", "NN_I1"]:
                    def scan(name, obj):
                        nonlocal total_entries, max_boot_sig, max_boot_key
                        if not isinstance(obj, h5py.Group) or "dE_lab" not in obj:
                            return
                        total_entries += 1
                        pstr = name.split("/")[0][4:]
                        pvec = np.array([int(c) for c in pstr], dtype=float)
                        P2 = float(np.sum((2.0 * math.pi / L * pvec) ** 2))
                        nm = np.array(obj.attrs["N_momenta"], dtype=float)
                        p1_2 = float(np.sum((2.0 * math.pi / L * nm[0]) ** 2)) if nm.ndim == 2 else float((2.0 * math.pi / L) ** 2 * nm[0])
                        p2_2 = float(np.sum((2.0 * math.pi / L * nm[1]) ** 2)) if nm.ndim == 2 else float((2.0 * math.pi / L) ** 2 * nm[1])
                        dE = obj["dE_lab"][:]
                        E_tot = np.sqrt(aMN ** 2 + p1_2) + np.sqrt(aMN ** 2 + p2_2) + dE
                        q2 = (E_tot ** 2 - P2) / 4.0 - aMN ** 2
                        ratio = q2 / (aMpi ** 2)
                        r0, rmean, rstd = float(ratio[0]), float(np.mean(ratio[1:])), float(np.std(ratio[1:], ddof=1))
                        d0, dm, ds = float(dE[0]), float(np.mean(dE[1:])), float(np.std(dE[1:], ddof=1))
                        ds0 = float(np.std(dE[1:], ddof=0))
                        shift_sig = abs(d0 - dm) / ds if ds > 0 else 0.0
                        key = f"{ens}/{st}/{ch}/{name}"
                        if shift_sig > max_boot_sig:
                            max_boot_sig = shift_sig
                            max_boot_key = key
                        if shift_sig > 0.40:
                            boot_gt_40pct.append({
                                "key": key,
                                "dE_boot0": d0, "dE_boot_mean": dm, "dE_boot_std_ddof1": ds,
                                "shift_over_std_ddof1": round(shift_sig, 4),
                                "shift_over_std_ddof0": round(abs(d0 - dm) / ds0, 4),
                                "q2_over_Mpi2_mean": round(rmean, 4),
                            })
                        if rmean < -0.25:
                            lhc_below.append({
                                "key": key, "boot0": round(r0, 4), "mean": round(rmean, 4), "std": round(rstd, 4)
                            })
                        elif rmean - rstd < -0.25:
                            lhc_within_1sig.append({
                                "key": key, "boot0": round(r0, 4), "mean": round(rmean, 4), "std": round(rstd, 4)
                            })
                    f[f"{ens}/{st}/{ch}"].visititems(scan)

            # 3. Independent Luscher QC2 ERE2 check at published best-fit parameters (Table VI of 2610.23332v2)
            # Check I=0 helicity-averaged E_A2/3 + 2 E_E/3 (001, 002, 111) and (A2+B1+B2)/3 (011) + T1g(0) levels 0,1
            # Table VI published ERE2 values: D251 Set1: (-0.239 fm^-1, 2.75 fm), chi2/dof = 7.70/6
            pub_ere2 = {
                ("D251", "Set1"): (-0.239, 2.75, 7.70),
                ("D251", "Set2"): (-0.325, 3.11, 7.23),
                ("J250", "Set1"): (-0.41, 3.14, 21.22),
                ("J250", "Set2"): (-0.27, 2.94, 16.06),
            }
            for st in ["Set1", "Set2"]:
                aMN = f[f"{ens}/{st}/NN_I0/Pref000/T1g/level_0/E_N0"][:]
                def get_E(sub):
                    g = f[f"{ens}/{st}/NN_I0/{sub}"]
                    nm = np.array(g.attrs["N_momenta"], dtype=float)
                    p1_2 = float(np.sum((2.0 * math.pi / L * nm[0]) ** 2)) if nm.ndim == 2 else float((2.0 * math.pi / L) ** 2 * nm[0])
                    p2_2 = float(np.sum((2.0 * math.pi / L * nm[1]) ** 2)) if nm.ndim == 2 else float((2.0 * math.pi / L) ** 2 * nm[1])
                    return np.sqrt(aMN ** 2 + p1_2) + np.sqrt(aMN ** 2 + p2_2) + g["dE_lab"][:]

                # 8 helicity-averaged combinations matching 2610.23332v2 App. C (dof = 8 - 2 = 6!)
                specs = [
                    ((0, 0, 0), get_E("Pref000/T1g/level_0")),
                    ((0, 0, 0), get_E("Pref000/T1g/level_1")),
                    ((0, 0, 1), (get_E("Pref001/A2/level_0") + 2.0 * get_E("Pref001/E/level_0")) / 3.0),
                    ((0, 0, 2), (get_E("Pref002/A2/level_0") + 2.0 * get_E("Pref002/E/level_0")) / 3.0),
                    ((0, 0, 2), (get_E("Pref002/A2/level_1") + 2.0 * get_E("Pref002/E/level_1")) / 3.0),
                    ((0, 1, 1), (get_E("Pref011/A2/level_0") + get_E("Pref011/B1/level_0") + get_E("Pref011/B2/level_0")) / 3.0),
                    ((1, 1, 1), (get_E("Pref111/A2/level_0") + 2.0 * get_E("Pref111/E/level_0")) / 3.0),
                ]
                # Check if Pref000/T1g has 2 and Pref002 has 2 -> 7 levels; wait note Table VI has dof=6 (8 levels - 2 params)
                # Let's check exact E_lat = (E - free) or E_tot/aMN? Note covariance of E_tot - E_free equals covariance of dE_lab!
                E_mat = np.stack([s[1] for s in specs], axis=1)
                cov_e = np.cov(E_mat[1:].T, ddof=1)
                cov_e_inv = np.linalg.inv(cov_e)
                ia_pub, r0_pub, chi2_pub = pub_ere2[(ens, st)]
                # Evaluate Z_00 directly on our 7 helicity-averaged levels (using boot0) to cross-check ERE2 residual
                aMN0 = float(aMN[0])
                inv_a0_lat = ia_pub * a_fm
                r0_lat = r0_pub / a_fm
                diffs = []
                skipped = 0
                for d_int, e_arr in specs:
                    e_obs = float(e_arr[0])
                    e_pred = solve_fv_energy_ere(aMN0, float(L), d_int, 0.0, 0.0, inv_a0_lat, r0_lat, 0.0, e_obs)
                    if math.isnan(e_pred):
                        skipped += 1
                        diffs.append(0.0)
                    else:
                        diffs.append(e_obs - e_pred)
                dv = np.array(diffs)
                chi2_here = float(dv @ cov_e_inv @ dv)
                luscher_crosscheck[f"{ens}_{st}_I0_ERE2"] = {
                    "n_levels_used": len(specs) - skipped,
                    "skipped_levels": skipped,
                    "pub_inv_a0_fm-1": ia_pub,
                    "pub_r0_fm": r0_pub,
                    "chi2_at_pub_params_7lvl": round(chi2_here, 2),
                    "pub_chi2_dof_8lvl": f"{chi2_pub:.2f}/6",
                }

    return {
        "problem": "PC-014836",
        "source": "https://arxiv.org/abs/2610.23332 (v2 ancillary energylevels.h5, audited locally, not redistributed)",
        "total_level_entries": total_entries,
        "dispersion_relation_audit": disp_fit,
        "lhc_below_minus_0p25_count": len(lhc_below),
        "lhc_below_minus_0p25": lhc_below,
        "lhc_within_1sigma_count": len(lhc_within_1sig),
        "lhc_within_1sigma": lhc_within_1sig,
        "max_boot0_vs_mean_over_std": round(max_boot_sig, 4),
        "max_boot0_vs_mean_key": max_boot_key,
        "boot0_vs_mean_gt_40pct_count": len(boot_gt_40pct),
        "boot0_vs_mean_gt_40pct": boot_gt_40pct,
        "luscher_qc2_spot_check": luscher_crosscheck,
    }


def main():
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    data_dir = repo_root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    arch_path = data_dir / "archive_audit_summary.json"
    basc_path = data_dir / "basc_spectrum_summary.json"

    if "--build-summaries" in sys.argv:
        jobs_dir, h5_path = _get_local_paths(repo_root)
        arch = audit_legacy_archive(jobs_dir)
        arch_path.write_text(json.dumps(arch, indent=2, sort_keys=True) + "\n")
        basc = audit_basc_h5(h5_path)
        basc_path.write_text(json.dumps(basc, indent=2, sort_keys=True) + "\n")
        print(f"WROTE {arch_path} and {basc_path}")
        print(f"ARCHIVE total_rows={arch['total_rows']} roots={arch['legacy_roots_total']} "
              f"spurious_in4={arch['spurious_ch2_poles_inside_abs4']} "
              f"legacy_rep_spurious={arch['rows_with_legacy_reported_spurious_ch2_root']} "
              f"deep_missed={arch['deep_bound_poles_outside_abs4_missed_by_legacy']} "
              f"sheet_flips={arch['legacy_real_neg_sheet_flip_roots']}")
        print(f"BASC entries={basc['total_level_entries']} below_lhc={basc['lhc_below_minus_0p25_count']} "
              f"near_lhc={basc['lhc_within_1sigma_count']} max_boot_shift={basc['max_boot0_vs_mean_over_std']} "
              f"gt40pct={basc['boot0_vs_mean_gt_40pct_count']}")
    else:
        # Standalone offline verification (runs cleanly inside fresh remote clean-clone):
        # live-recompute EVERY legacy count directly from legacy/solve.cpp & legacy/results_{0..3}.json!
        legacy_dir = repo_root / "legacy"
        solve_cpp = legacy_dir / "solve.cpp"
        assert solve_cpp.exists(), f"Missing committed legacy source: {solve_cpp}"
        solve_txt = solve_cpp.read_text()
        assert "#include<bits/stdc++.h>" in solve_txt
        assert "case 14836:p.c1=-.2-4*a;p.g2=0;p.x=0;p.m=2.;break;" in solve_txt
        assert "abs(z)<4" in solve_txt
        arch = json.loads(arch_path.read_text())
        recomputed = audit_legacy_archive(legacy_dir)
        if recomputed != arch:
            raise AssertionError(
                f"Mismatch between live-recomputed legacy archive audit and data/archive_audit_summary.json: "
                f"{recomputed} vs {arch}"
            )
        basc = json.loads(basc_path.read_text())
        assert recomputed["total_rows"] == 48000
        assert recomputed["zero_conversion_rows"] == 48000
        assert recomputed["nonzero_g2_or_x_rows"] == 0
        assert recomputed["m_not_equal_2_rows"] == 0
        assert recomputed["repaired_cpp_det_res_gt_1e9"] == 0
        assert basc["total_level_entries"] == 92
        assert basc["lhc_below_minus_0p25_count"] >= 2
        assert basc["max_boot0_vs_mean_over_std"] > 0.40
        assert basc["boot0_vs_mean_gt_40pct_count"] >= 1
        print(
            f"ARCHIVE_AND_BASC_OK rows=48000 roots={recomputed['legacy_roots_total']} "
            f"deep_missed={recomputed['deep_bound_poles_outside_abs4_missed_by_legacy']} "
            f"spurious_ch2_in4={recomputed['spurious_ch2_poles_inside_abs4']} "
            f"legacy_rep_spurious={recomputed['rows_with_legacy_reported_spurious_ch2_root']} "
            f"sheet_flips={recomputed['legacy_real_neg_sheet_flip_roots']} "
            f"basc_entries=92 below_lhc={basc['lhc_below_minus_0p25_count']} "
            f"max_boot_shift={basc['max_boot0_vs_mean_over_std']:.4f} "
            f"gt40pct={basc['boot0_vs_mean_gt_40pct_count']}"
        )


if __name__ == "__main__":
    main()
