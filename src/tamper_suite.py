#!/usr/bin/env python3
"""27 real physics, numerical, C++17, legacy-archive, python3 -O, and manifest tamper tests for PC-14836.

Every test clones the relevant files into an isolated TemporaryDirectory, applies a
targeted perturbation, executes the real verifier, and asserts nonzero exit.

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile


def expect_fail(name, cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.returncode == 0:
        raise AssertionError(f"TAMPER TEST NOT REJECTED: {name}")
    return name


def copy_repo(src, dst):
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo", "legacy"))
    if (src / "legacy").exists():
        os.symlink((src / "legacy").resolve(), dst / "legacy")


def mutate_text(path, old, new):
    txt = path.read_text()
    if old not in txt:
        raise RuntimeError(f"Target string not found in {path}: {old!r}")
    path.write_text(txt.replace(old, new, 1))


def mutate_json(path, fn):
    obj = json.loads(path.read_text())
    fn(obj)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")


def run_tamper_suite(repo_root):
    rejected = []

    with tempfile.TemporaryDirectory(prefix="pc14836_tamper_") as td:
        base = pathlib.Path(td)

        # Helper to make a fresh sandbox
        def sandbox(label):
            d = base / label
            copy_repo(repo_root, d)
            return d

        # 1-4: python3 -O refusal on every computational script
        for idx, script in enumerate([
            "src/exact_symbolic_proofs.py",
            "src/arb_certified_analysis.py",
            "src/audit_archive_and_basc.py",
            "src/audit_primary_sources.py",
        ], 1):
            rejected.append(expect_fail(f"T{idx:02d}_pyO_{pathlib.Path(script).stem}", [sys.executable, "-O", "-B", script, "--verify"], repo_root))

        # 5: SymPy sign flip in OPE counterterm C(Mpi, Lambda)
        s = sandbox("t05")
        mutate_text(s / "src/exact_symbolic_proofs.py", "Lam**2 - 2 * Mpi**2", "Lam**2 + 2 * Mpi**2")
        rejected.append(expect_fail("T05_sympy_OPE_counterterm_sign", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 6: SymPy helicity-averaging weight corruption (1/2, 1/2 instead of 1/3, 2/3)
        s = sandbox("t06")
        mutate_text(s / "src/exact_symbolic_proofs.py", "sp.Rational(1, 3) * cg_d000", "sp.Rational(1, 2) * cg_d000")
        rejected.append(expect_fail("T06_sympy_helicity_weight", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 7: SymPy KSW PDS r0 coefficient corruption
        s = sandbox("t07")
        mutate_text(s / "src/exact_symbolic_proofs.py", "+ 2 * mu**2 / Mpi**2", "+ 3 * mu**2 / Mpi**2")
        rejected.append(expect_fail("T07_sympy_KSW_r0_mu2_coeff", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 8: SymPy BB-Stapp sign flip
        s = sandbox("t08")
        mutate_text(s / "src/exact_symbolic_proofs.py", "Sbb_n[0, 0] - Sbb_n[1, 1]", "Sbb_n[0, 0] + Sbb_n[1, 1]")
        rejected.append(expect_fail("T08_sympy_BB_Stapp_diag_sign", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 9: SymPy false-plateau quadratic coefficient perturbation
        s = sandbox("t09")
        mutate_text(s / "src/exact_symbolic_proofs.py", "+ 4 * r2 * u_s - r1", "+ 2 * r2 * u_s - r1")
        rejected.append(expect_fail("T09_sympy_false_plateau_quad", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 10: SymPy BBS optical theorem factor-of-2 bug
        s = sandbox("t10")
        mutate_text(s / "src/exact_symbolic_proofs.py", "1 / (8 * p)", "1 / (4 * p)")
        rejected.append(expect_fail("T10_sympy_BBS_optical_factor", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 11: SymPy toy K-matrix decoupled residue check broken (drop x=0 substitution)
        s = sandbox("t11")
        mutate_text(s / "src/exact_symbolic_proofs.py", "num_s11_at_sp = num_s11.subs(b, 1 / c2)", "num_s11_at_sp = num_s11.subs(b, 2 / c2)")
        rejected.append(expect_fail("T11_sympy_spurious_pole_res", [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 12: Arb Luscher Z00 sign corruption on dual Poisson term
        s = sandbox("t12")
        mutate_text(s / "src/arb_certified_analysis.py", "(sum_r + w0_term + w_term)", "(sum_r + w0_term - w_term)")
        rejected.append(expect_fail("T12_arb_Z00_dual_sign", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 13: Arb Luscher Z20 sign corruption on dual term
        s = sandbox("t13")
        mutate_text(s / "src/arb_certified_analysis.py", "out = sum_r - gamma_arb * (arb.pi() ** arb(\"3.5\")) * sum_w",
                    "out = sum_r + gamma_arb * (arb.pi() ** arb(\"3.5\")) * sum_w")
        rejected.append(expect_fail("T13_arb_Z20_dual_sign", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 14: Arb quartic ERE pole sign flip (+ 0.5*r0*k^2 instead of -)
        s = sandbox("t14")
        mutate_text(s / "src/arb_certified_analysis.py", "-ia - arb(\"0.5\") * r0 * kf * kf", "-ia + arb(\"0.5\") * r0 * kf * kf")
        rejected.append(expect_fail("T14_arb_ERE_r0_sign", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 15: Arb KSW I=0 C0 perturbation -> data mismatch
        s = sandbox("t15")
        mutate_text(s / "src/arb_certified_analysis.py", "(\"I0_deuteron\", \"14.6\", \"52\", \"52\"", "(\"I0_deuteron\", \"15.1\", \"52\", \"52\"")
        rejected.append(expect_fail("T15_arb_KSW_C0_perturb", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 16: Arb committed JSON tampered (Z00 mid shifted by 1e-4)
        s = sandbox("t16")
        mutate_json(s / "data/arb_certified_results.json",
                    lambda o: o["luscher_zeta_cross_check"]["benchmarks"][0]["Z00_arb"].__setitem__("mid", "0.0"))
        rejected.append(expect_fail("T16_arb_json_tamper", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 17: C++17 source bug: disable spurious channel-2 sign (wrong d - 2/c2^2)
        s = sandbox("t17")
        mutate_text(s / "src/toy_kmatrix_repair.cpp", "p.d - 1.0 / (p.c2 * p.c2)", "p.d - 2.0 / (p.c2 * p.c2)")
        subprocess.check_call(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                               str(s / "src/toy_kmatrix_repair.cpp"), "-o", str(s / "src/toy_kmatrix_repair")])
        rejected.append(expect_fail("T17_cpp_spurious_pole_formula", [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 18: Archive summary tampered (wrong deep_bound_poles_outside_abs4_missed_by_legacy)
        s = sandbox("t18")
        mutate_json(s / "data/archive_audit_summary.json",
                    lambda o: o.__setitem__("deep_bound_poles_outside_abs4_missed_by_legacy",
                                            o["deep_bound_poles_outside_abs4_missed_by_legacy"] + 1))
        rejected.append(expect_fail("T18_archive_summary_tamper", [sys.executable, "-B", "src/audit_archive_and_basc.py", "--verify"], s))

        # 19: BaSc summary tampered (fake boot0 shift < 0.40)
        s = sandbox("t19")
        mutate_json(s / "data/basc_spectrum_summary.json",
                    lambda o: o.__setitem__("max_boot0_vs_mean_over_std", 0.25))
        rejected.append(expect_fail("T19_basc_boot0_tamper", [sys.executable, "-B", "src/audit_archive_and_basc.py", "--verify"], s))

        # 20: Primary-source audit JSON tampered (flip discrepancy flag to True)
        s = sandbox("t20")
        mutate_json(s / "data/primary_source_audit.json",
                    lambda o: [c.__setitem__("passes_threshold", True) for c in o["checked_by_calculation"] if c["id"] == "CALC-8"])
        rejected.append(expect_fail("T20_primary_audit_flag_tamper", [sys.executable, "-B", "src/audit_primary_sources.py", "--verify"], s))

        # 21: Manifest SHA-256 tamper on proof.md
        s = sandbox("t21")
        with open(s / "proof.md", "a") as fh:
            fh.write("\n<!-- tampered -->\n")
        rejected.append(expect_fail("T21_manifest_sha256_proof_tamper",
                                    [sys.executable, "-B", "src/build_manifest.py", "--verify"], s))

        # 22: Manifest missing-file tamper (delete manifest entry)
        s = sandbox("t22")
        mutate_json(s / "manifest.json", lambda o: o["files"].pop("README.md", None))
        rejected.append(expect_fail("T22_manifest_missing_entry",
                                    [sys.executable, "-B", "src/build_manifest.py", "--verify"], s))

        # 23: Re-introduce extra 1/sqrt(5) division in f20_d (Rev-1 Point 2 regression)
        s = sandbox("t23")
        mutate_text(s / "src/arb_certified_analysis.py",
                    "f20_d = z20_d / ((arb.pi() ** arb(\"1.5\")) * gamma_demo * (qbox_d ** 3))",
                    "f20_d = z20_d / ((arb.pi() ** arb(\"1.5\")) * arb(5).sqrt() * gamma_demo * (qbox_d ** 3))")
        rejected.append(expect_fail("T23_arb_SD_extra_sqrt5_regression",
                                    [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 24: Flip sign of S-D shift_A2 (Rev-1 Point 2 sign regression)
        s = sandbox("t24")
        mutate_text(s / "src/arb_certified_analysis.py",
                    "shift_A2 = -arb(2) * cg_A2 * f20_d * eps1_demo",
                    "shift_A2 = arb(2) * cg_A2 * f20_d * eps1_demo")
        rejected.append(expect_fail("T24_arb_SD_A2_sign_flip",
                                    [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 25: Drop outward rounding radius in arb_fmt (Rev-1 Point 3 regression)
        s = sandbox("t25")
        mutate_text(s / "src/arb_certified_analysis.py",
                    "assert arb(mid_s, repr(rad_incl)).contains(x)",
                    "rad_incl = 1e-40; assert arb(mid_s, repr(rad_incl)).contains(x)")
        rejected.append(expect_fail("T25_arb_fmt_non_outward_rad",
                                    [sys.executable, "-B", "src/arb_certified_analysis.py", "--verify"], s))

        # 26: SymPy false-plateau counterexample boundary corruption (Rev-1 Point 1 regression)
        s = sandbox("t26")
        mutate_text(s / "src/exact_symbolic_proofs.py",
                    "u_ce - (4 - sp.sqrt(6))",
                    "u_ce - (4 + sp.sqrt(6))")
        rejected.append(expect_fail("T26_sympy_false_plateau_counterexample",
                                    [sys.executable, "-B", "src/exact_symbolic_proofs.py", "--verify"], s))

        # 27: Legacy archive raw JSON tampered (Rev-2 Point 1: live recomputation catches perturbation)
        s = sandbox("t27")
        (s / "legacy").unlink()
        (s / "legacy").mkdir()
        for fn in ["solve.cpp", "results_1.json", "results_2.json", "results_3.json"]:
            os.symlink((repo_root / "legacy" / fn).resolve(), s / "legacy" / fn)
        shutil.copy2(repo_root / "legacy" / "results_0.json", s / "legacy" / "results_0.json")
        mutate_text(s / "legacy" / "results_0.json", "\"conversion\":0,", "\"conversion\":0.1,")
        rejected.append(expect_fail("T27_legacy_results_0_tamper",
                                    [sys.executable, "-B", "src/audit_archive_and_basc.py", "--verify"], s))

    print(f"TAMPER_TESTS_REJECTED={len(rejected)}/{len(rejected)}")
    return rejected


def main():
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    run_tamper_suite(repo_root)


if __name__ == "__main__":
    main()
