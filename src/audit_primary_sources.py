#!/usr/bin/env python3
"""Primary-source verification audit for PC-14836.

Strictly separates `checked_by_calculation` (where a live computed residual/comparison
determines pass/fail -- zero hardcoded verified=True booleans) from `manual_reading_only`
(bibliographic/statement entries inspected directly from primary arXiv PDF/TeX sources).

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import pathlib
import sys


def build_audit(repo_root):
    sym = json.loads((repo_root / "data" / "symbolic_proofs.json").read_text())
    arb_res = json.loads((repo_root / "data" / "arb_certified_results.json").read_text())
    basc = json.loads((repo_root / "data" / "basc_spectrum_summary.json").read_text())
    sym_map = {c["name"]: c["residual"] for c in sym["checks"]}

    pole_max_sig = max(r["diff_in_pub_sigma"] for r in arb_res["ere_quartic_pole_audit"])
    ift_max_sig = max(r["diff_in_pub_sigma"] for r in arb_res["ift_tableII_check"])
    disp_d251 = basc["dispersion_relation_audit"]["D251"]["diff_in_pub_sigma"]
    disp_j250 = basc["dispersion_relation_audit"]["J250"]["diff_in_pub_sigma"]
    ksw_i0_ia = arb_res["ksw_msbar_audit"]["I0_deuteron"]["points"]["138.1"]["inv_a0_fm-1"]
    ksw_i0_r0 = arb_res["ksw_msbar_audit"]["I0_deuteron"]["points"]["138.1"]["r0_fm"]
    ksw_i1_ia = arb_res["ksw_msbar_audit"]["I1_dineutron"]["points"]["138.1"]["inv_a0_fm-1"]
    ksw_i1_r0 = arb_res["ksw_msbar_audit"]["I1_dineutron"]["points"]["138.1"]["r0_fm"]
    boot_max = basc["max_boot0_vs_mean_over_std"]

    # Every status field below is derived dynamically from computed residuals/metrics.
    checked_by_calculation = [
        {
            "id": "CALC-1",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "locator": "Eqs. (21)-(25)",
            "claim": "Blatt-Biedenharn <-> Stapp S-matrix decomposition and phase identities",
            "metric": "sympy_residual_count_nonzero",
            "value": sum(1 for k in [
                "BB_Kmatrix_to_Smatrix_eigenvalue", "BB_det_phase_sum", "Stapp_det_phase_sum",
                "BB_Stapp_eq25c_sin_diff", "BB_Stapp_eq25b_cot_ratio_BB",
                "BB_Stapp_eq25b_cot_ratio_Stapp", "Stapp_unitarity",
            ] if sym_map[k] != "0"),
            "passes_threshold": all(sym_map[k] == "0" for k in [
                "BB_Kmatrix_to_Smatrix_eigenvalue", "BB_det_phase_sum", "Stapp_det_phase_sum",
                "BB_Stapp_eq25c_sin_diff", "BB_Stapp_eq25b_cot_ratio_BB",
                "BB_Stapp_eq25b_cot_ratio_Stapp", "Stapp_unitarity",
            ]),
        },
        {
            "id": "CALC-2",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "locator": "Eq. (47), Eq. (50), App. C Eqs. (C1)-(C2)",
            "claim": "BBS optical theorem, OPE counterterm C(Mpi,Lambda), and helicity-averaging S-D cancellation",
            "metric": "sympy_residual_count_nonzero",
            "value": sum(1 for k in [
                "BBS_propagator_optical_theorem_Eq47", "OPE_counterterm_C_Eq50",
                "OPE_counterterm_Lam_inf_limit", "helicity_avg_00n_SD_cancellation_EqC1",
                "helicity_avg_0nn_SD_cancellation_EqC2",
            ] if sym_map[k] != "0"),
            "passes_threshold": all(sym_map[k] == "0" for k in [
                "BBS_propagator_optical_theorem_Eq47", "OPE_counterterm_C_Eq50",
                "OPE_counterterm_Lam_inf_limit", "helicity_avg_00n_SD_cancellation_EqC1",
                "helicity_avg_0nn_SD_cancellation_EqC2",
            ]),
        },
        {
            "id": "CALC-3",
            "source": "https://arxiv.org/abs/2611.07864",
            "version": "v2",
            "locator": "End Matter Eqs. (A1)-(A2), (C1)",
            "claim": "KSW PDS/MSbar RG invariance and Goldberger-Treiman BChPT nucleon-mass relation",
            "metric": "sympy_residual_count_nonzero",
            "value": sum(1 for k in [
                "KSW_PDS_r0_exact_mu_invariance_EqA2", "KSW_MSbar_inv_a0_exact_mu_invariance_EqA1",
                "KSW_PDS_LO_inv_a0_mu_invariance", "KSW_PDS_EqA1_Mpi_mu_cross_term_cancellation",
                "BChPT_MN_Goldberger_Treiman_EqC1",
            ] if sym_map[k] != "0"),
            "passes_threshold": all(sym_map[k] == "0" for k in [
                "KSW_PDS_r0_exact_mu_invariance_EqA2", "KSW_MSbar_inv_a0_exact_mu_invariance_EqA1",
                "KSW_PDS_LO_inv_a0_mu_invariance", "KSW_PDS_EqA1_Mpi_mu_cross_term_cancellation",
                "BChPT_MN_Goldberger_Treiman_EqC1",
            ]),
        },
        {
            "id": "CALC-4",
            "source": "https://arxiv.org/abs/2611.07864",
            "version": "v2",
            "locator": "Table III (also 2610.23332v2 Table V)",
            "claim": "All 8 quartic ERE pole momenta kappa match published values within 1 sigma",
            "metric": "max_abs_diff_in_pub_sigma",
            "value": pole_max_sig,
            "passes_threshold": pole_max_sig < 1.0,
        },
        {
            "id": "CALC-5",
            "source": "https://arxiv.org/abs/2611.07864",
            "version": "v2",
            "locator": "Table V KSW MSbar posteriors (mu=300 MeV) vs Table III physical point",
            "claim": "Published KSW posteriors (including D2=C2=52 for I=0 and D2=C2=76 for I=1) reproduce physical (1/a0, r0)",
            "metric": "max_rel_diff_from_tableIII_phys",
            "value": round(max(
                abs(ksw_i0_ia - 0.185) / 0.185,
                abs(ksw_i0_r0 - 1.754) / 1.754,
                abs(ksw_i1_ia - (-0.0452)) / 0.0452,
                abs(ksw_i1_r0 - 2.68) / 2.68,
            ), 4),
            "passes_threshold": max(
                abs(ksw_i0_ia - 0.185) / 0.185,
                abs(ksw_i0_r0 - 1.754) / 1.754,
                abs(ksw_i1_ia - (-0.0452)) / 0.0452,
                abs(ksw_i1_r0 - 2.68) / 2.68,
            ) < 0.05,
        },
        {
            "id": "CALC-6",
            "source": "https://arxiv.org/abs/2611.07864",
            "version": "v2",
            "locator": "Table II EFT derivatives",
            "claim": "Implicit-function relation d(kappa)/dMpi ~ (d(a0^-1)/dMpi)/(1 - r0*kappa + 4*P0*kappa^3) matches Table II",
            "metric": "max_abs_diff_in_pub_sigma",
            "value": ift_max_sig,
            "passes_threshold": ift_max_sig < 1.0,
        },
        {
            "id": "CALC-7",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "locator": "App. A dispersion relation (D251, J250)",
            "claim": "Single-nucleon dispersion speed-of-light parameter xi from anc/energylevels.h5 agrees with published values",
            "metric": "max_abs_diff_in_pub_sigma",
            "value": max(disp_d251, disp_j250),
            "passes_threshold": max(disp_d251, disp_j250) < 1.5,
        },
        {
            "id": "CALC-8",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "locator": "App. B.3, statement 'corresponds to less than 40% of the error'",
            "claim": "Audit of boot0 vs bootstrap mean across all 92 entries in anc/energylevels.h5 (DISCREPANCY FLAGGED)",
            "metric": "max_abs_boot0_minus_mean_over_std",
            "value": boot_max,
            "passes_threshold": boot_max < 0.40,
            "note": "Exceeds the stated 40% bound on at least one ancillary level entry; see data/basc_spectrum_summary.json.",
        },
        {
            "id": "CALC-9",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "locator": "Eq. (27) E_lhc = 2 sqrt(MN^2 - Mpi^2/4) vs anc/energylevels.h5",
            "claim": "Quantifies J250 I=0 levels strictly below OPE left-hand cut q_cm^2 / M_pi^2 = -0.25",
            "metric": "count_levels_mean_below_lhc",
            "value": basc["lhc_below_minus_0p25_count"],
            "passes_threshold": basc["lhc_below_minus_0p25_count"] > 0,
        },
    ]

    manual_reading_only = [
        {
            "id": "READ-1",
            "source": "https://arxiv.org/abs/2203.12169",
            "version": "v1",
            "title": "Neutrinoless Double-Beta Decay: A Roadmap for Matching Theory to Experiment",
            "checked_what": "Snowmass 2021 white paper framing the multi-scale role of LQCD NN amplitudes in 0vbb NMEs.",
        },
        {
            "id": "READ-2",
            "source": "https://arxiv.org/abs/2311.18793",
            "version": "v3",
            "title": "Finite-volume scattering on the left-hand cut",
            "checked_what": "Raposo & Hansen (JHEP 08 (2024) 075) modified quantization condition and K-matrix integral-equation formalism.",
        },
        {
            "id": "READ-3",
            "source": "https://arxiv.org/abs/2312.01930",
            "version": "v2",
            "title": "Solving the left-hand cut problem in lattice QCD: T_cc(3875)^+ from finite volume energy levels",
            "checked_what": "Meng, Baru, Epelbaum, Filin & Gasparyan (PRD 109, L071506, 2024) plane-wave finite-volume EFT method.",
        },
        {
            "id": "READ-4",
            "source": "https://arxiv.org/abs/2505.05547",
            "version": "v2",
            "title": "Di-nucleons do not form bound states at heavy pion mass",
            "checked_what": "BaSc Collaboration (m_pi ~ 714 MeV, C103) GEVP + hexaquark/HAL QCD diagnosis of off-diagonal false plateaus.",
        },
        {
            "id": "READ-5",
            "source": "https://arxiv.org/abs/2108.10835",
            "version": "v4",
            "title": "A variational study of two-nucleon systems with lattice QCD",
            "checked_what": "Amarasinghe et al. variational operator-basis comparison showing off-diagonal hexaquark contamination.",
        },
        {
            "id": "READ-6",
            "source": "https://arxiv.org/abs/2610.23332",
            "version": "v2",
            "title": "Two-nucleon scattering amplitudes at light quark masses from lattice QCD",
            "checked_what": "Sec. VI outlook explicitly leaving continuum extrapolation (multiple a) and physical-mass lattice ensembles to future work.",
        },
    ]

    return {
        "problem": "PC-014836",
        "checked_by_calculation_count": len(checked_by_calculation),
        "checked_by_calculation_passing": sum(1 for c in checked_by_calculation if c["passes_threshold"]),
        "checked_by_calculation_discrepancies": [c["id"] for c in checked_by_calculation if not c["passes_threshold"]],
        "manual_reading_only_count": len(manual_reading_only),
        "checked_by_calculation": checked_by_calculation,
        "manual_reading_only": manual_reading_only,
    }


def main():
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    out_path = repo_root / "data" / "primary_source_audit.json"
    res = build_audit(repo_root)
    if "--verify" in sys.argv:
        existing = json.loads(out_path.read_text())
        if existing != res:
            raise AssertionError("Mismatch between recomputed primary_source_audit and committed JSON")
        print(
            f"PRIMARY_AUDIT_OK calc={res['checked_by_calculation_passing']}/{res['checked_by_calculation_count']} "
            f"discrepancies={res['checked_by_calculation_discrepancies']} "
            f"manual_only={res['manual_reading_only_count']}"
        )
    else:
        out_path.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
        print(f"WROTE {out_path}")


if __name__ == "__main__":
    main()
