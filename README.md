# PC-14836: Near-Physical Two-Nucleon Scattering Amplitudes from Lattice QCD

**Claim classification:** `partial result` (Problem [PC-014836](https://openrsi.foundation/openrsi-physics/#commons/p/PC-014836)).

This repository provides a reproducible, independently verified partial result advancing PC-14836 across four coupled components:

1. **Forensic audit & zero-warning ISO C++17 repair** of the prior 48,000-row synthetic two-channel K-matrix exploratory archive (exact untouched copies committed at `legacy/solve.cpp` and `legacy/results_{0..3}.json` and live-recomputed by `verify.sh`), fixing principal-branch sheet flipping (`33` roots), uncanceled decoupled zero-residue channel-2 poles (`5,240` inside `|E|<4`, `445` legacy-reported rows), finite-difference derivatives, and the `|z| < 4` truncation that missed **9,600** deep physical-sheet bound states across `236,866` reported roots.
2. **36/36 zero-residual SymPy symbolic proofs** covering the toy K-matrix factorization/residues, Blatt–Biedenharn $\leftrightarrow$ Stapp $S$-matrix equivalence (`arXiv:2610.23332v2` Eqs. (21)–(25)), normalized-$Y_{20}$ linearized $^3S_1$–$^3D_1$ quantization conditions for $A_2(001)$ and $E(001)$, Clebsch–Gordan helicity-averaging $S$–$D$ cancellation (App. C Eqs. (C1)–(C2)), regulated OPE spin-spin counterterm $C(M_\pi,\Lambda)$ (Eq. (50)), Blankenbecler–Sugar optical theorem (Eq. (47)), KSW PDS/$\overline{\mathrm{MS}}$ RG invariance (`arXiv:2611.07864v2` Eqs. (A1)–(A2)), BChPT Goldberger–Treiman nucleon mass (Eq. (C1)), implicit-function $d\kappa/dM_\pi$, inelastic $NN\pi$ threshold, restricted 3-state asymmetric false-plateau theorem ($0 < u_- < 1$, strict minimum below $E_0$, and counterexample exclusion), and the $S$-wave Lellouch–Lüscher Jacobian connecting to `arXiv:2203.12169v1`.
3. **50-digit outward-rounded `python-flint` Arb certification** of moving-frame Lüscher $Z_{00}(1;q^2;\boldsymbol{d},\gamma)$ and $Z_{20}(1;q^2;\boldsymbol{d},\gamma)$ with fully proved momentum- and dual-space Ewald tail bounds, exported outward-rounded endpoints and rounding-inclusive radii (`29`–`30` guaranteed digits on $Z_{00}$ and nonzero $Z_{20}$; $t_0$-invariant and cross-checked to ISO C++17 at $\le 7.99\times 10^{-15}$), coupled-channel $^3S_1$–$^3D_1$ $A_2(001)$/$E(001)$ mixing shifts verified separately against the $2\times 2$ and linearized quantization conditions, all 8 quartic ERE pole positions and LHC-enhanced finite-volume factors, KSW $\overline{\mathrm{MS}}$ unitary pion masses $M_\pi^*$ and NLO/LO breakdown ratios, and BBN deuteron binding sensitivity.
4. **Primary-source audit** (`arXiv:2610.23332v2`, `arXiv:2611.07864v2`, `arXiv:2203.12169v1`, `arXiv:2311.18793v3`, `arXiv:2312.01930v2`, `arXiv:2505.05547v2`, `arXiv:2108.10835v4`), strictly separating `checked_by_calculation` (`8/9` passing; `CALC-8` flags **3/92** ancillary entries exceeding the stated `< 40%` `boot0` vs bootstrap-mean bound, max `60.07%`) from `manual_reading_only` (`6` entries), with zero hardcoded verification booleans.

## Quickstart (Standalone Offline Replay)

Requires `g++` (C++17) and Python 3 with `sympy`, `python-flint`, `numpy`, and `scipy`.

```bash
bash verify.sh
```

`verify.sh` performs:
- `python3 -O` and `PYTHONOPTIMIZE=1` refusal checks across all 6 Python scripts
- `PYC_COUNT=0` check before and after execution
- SHA-256 verification of `manifest.json`
- Zero-warning ISO C++17 build (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`)
- Live SymPy symbolic proof recomputation (`36/36` zero residual)
- Live 50-digit Arb certification + C++17 moving-frame $Z_{00}, Z_{20}$ cross-check (`6/6`)
- Deterministic live recomputation of all legacy archive counts from `legacy/solve.cpp` & `legacy/results_{0..3}.json` + C++17 replay across all 48,000 parameter families + summary verification
- Primary-source audit recomputation (`8/9` passing, `CALC-8` flagged, `6` manual-reading entries)
- `27/27` real math, code, legacy-archive, `python3 -O`, and manifest tamper tests rejected
- Privacy/secret scan (`LEAK_HITS=0`)

## Repository Layout

| Path | Description |
| --- | --- |
| `proof.md` | Full derivation, audit findings, tables, and honest `partial result` scope |
| `log.md` | Chronological engineering, debugging, Slurm, and audit log |
| `legacy/` | Exact untouched legacy exploratory archive (`solve.cpp`, `results_{0..3}.json`; 48,000 rows, 236,866 roots) |
| `src/toy_kmatrix_repair.cpp` | Zero-warning ISO C++17 repaired K-matrix solver + moving-frame Lüscher $Z_{00}, Z_{20}$ |
| `src/exact_symbolic_proofs.py` | 36 exact SymPy symbolic proofs (refuses `python3 -O` / `PYTHONOPTIMIZE=1`) |
| `src/arb_certified_analysis.py` | 50-digit outward-rounded `python-flint` Arb certifications (proved tail bounds & rounding-inclusive endpoints) |
| `src/audit_archive_and_basc.py` | Live legacy 48k-row archive (`legacy/`) & `2610.23332v2` ancillary HDF5 auditor |
| `src/audit_primary_sources.py` | Computed `checked_by_calculation` vs `manual_reading_only` primary-source audit |
| `src/tamper_suite.py` | 27 real perturbation/tamper tests (isolated temp sandboxes) |
| `src/build_manifest.py` | SHA-256 `manifest.json` builder and verifier |
| `data/*.json` | Compact certified output summaries (no raw third-party HDF5/PDF/TeX redistributed) |
| `trace/events.jsonl` | Redacted `pc-trace/1` execution trace |
| `verify.sh` | Standalone deterministic verification entrypoint |
| `check_output.txt` | Byte-identical output of `bash verify.sh` |
| `manifest.json` | SHA-256 integrity manifest over all tracked deliverables |
| `LICENSE` | Dual license (Apache-2.0 code, CC BY 4.0 prose/data) |

## Scope Limitations & License

This is strictly a **partial result**. It does not perform new lattice-QCD gauge-ensemble generation, continuum extrapolation across multiple lattice spacings (D251 and J250 share $a \approx 0.0642\,\mathrm{fm}$), physical-quark-mass lattice simulations, or finite-volume $0\nu\beta\beta$ matrix-element matching. No third-party copyrighted PDFs, LaTeX sources, or ancillary HDF5 files are redistributed here.

Code is licensed under **Apache-2.0**; prose, derivations, and summary data are licensed under **CC BY 4.0**.
