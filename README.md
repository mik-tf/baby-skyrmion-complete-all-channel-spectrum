# Complete Below-Threshold All-Channel Linear Spectrum and Certified Dipole Doublet of the Charge-1 Baby Skyrmion

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-30. (DOI: [10.5281/zenodo.25774932](https://doi.org/10.5281/zenodo.25774932))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25774932.svg)](https://doi.org/10.5281/zenodo.25774932)

This repository contains the manuscript, plain-language companion introduction, publication figures, standalone zero-`libm` strict-C99 MXCSR interval certifier, 50-digit `mpmath` cross-check, and standalone Lean 4.36.0 formalization of the `|k| >= 3` algebraic cutoff and conditional spectral assembly proving (together with the C99 certificate and analytic continuum proofs in `paper.md`) the complete all-channel (`k in Z`) linear spectral classification below continuum threshold `m^2 = 1/2` for the canonical charge-1 hedgehog baby Skyrmion (`alpha = 1`, `gamma = 1`).

## Main results

- **Certified hedgehog profile `(c_*, c_inf)`:** Matching an order-10 dual Taylor-model origin chart on `[0, 1/4]` and order-12 Lohner-QR steps against an asymptotic Bessel-exponential Banach contraction on `[25, infinity)` via a 2D interval Krawczyk operator at `R_match = 6` encloses `c_* in [1.4144982636104603, 1.4144982636132329]` and `c_inf in [3.6620365882533723, 3.6620365971038083]`, with `f(0) = pi`, `0 < f(r) < pi` for `r > 0`, and `f'(r) < 0` on `[0, infinity)`.
- **Uniform `|k| >= 3` Lean 4 cutoff:** Integrating cross-derivative terms by parts and completing the square via `(1 + q) - p*q/(1 + p) = (1 + p + q)/(1 + p) >= 1` leaves a symmetric `2 x 2` quadratic matrix `B(r; k)` with `min_eig(B(r; 3)) >= 1.7285979564467037 > 0` certified in C99 and lifted to all `|k| >= 3` inside `lean/BabySkyrmionSpectrum/CutoffAlgebra.lean`.
- **Complete spectral classification and `k = 1` dynamical dipole doublet:** For both the unweighted `L^2` Hessian and the dynamical pencil `H eta = omega^2 M_dyn eta`, the Morse index is `0` strictly across all `k in Z` and the kernel has exact dimension `3` (one `0^-` internal rotation mode `sin f` and two `k = 1` spatial translations `(f', -sin f / r)`). The unweighted `L^2` Hessian has zero bound states in `(0, 1/2)`. The dynamical pencil has zero bound states in `(0, 1/2)` in `0^+`, `0^-`, `k = 2`, and all `|k| >= 3`, and a unique shallow `k = 1` dipole doublet `omega_{1,1}^2` in `[0.49934624, 0.49934636]` with `k1_dyn_Elo_ev in [5.8400022216261889e-06, 7.8684693599200604e-06]`, `k1_dyn_Ehi_ev in [3.8377998772957502e-06, 5.8662973840967514e-06]`, and `binding_lb in [0.00065365000000000561, 0.00065365000000000562]`.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `baby-skyrmion-complete-all-channel-spectrum.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | plain-language companion introduction |
| `code/` | standalone zero-`libm` strict-C99 MXCSR interval certifier (`cert_baby_skyrmion.c`, `baby_skyrmion_common.h`, `baby_skyrmion_spectral.h`, `baby_skyrmion_coupled.h`), outward-decimal verifier, and 50-digit `mpmath` cross-check (`mpmath_crosscheck.py`) |
| `lean/` | standalone Lean 4.36.0 structural formalization (`OrderedField`, `CutoffAlgebra`, `SpectralAssembly` proving the conditional counting assembly + rational consistency witness from analytic/C99 hypotheses, `AxiomsCheck` covering 10 audited declarations) |
| `figures/` | three publication figures (PDF and PNG) and `make_figures.py` |
| `results/` | archived `%a` certificates (`cert_O2.txt`), binary/parity/sabotage audits, `mpmath` and Lean verification logs, and `SHA256SUMS` |
| `PROVENANCE.md` | authorship, verification receipts, and unformalized-prose lemma inventory |
| `verify.sh`, `Makefile` | end-to-end build, audit, parity, sabotage, `mpmath`, and Lean 4 replay scripts |

## Verification

```text
./verify.sh
```

Or via `Makefile`:

```text
make build audit    # build -O0/-O2/UBSan+ASan and verify 0 FMA/hwsqrt/x87/libm
make parity         # verify byte-identical -O0 == -O2 == UBSan+ASan (--cert & --sabotage)
make sabotage       # run paired 8/8 negative-control rejection suite
make verify-mpmath  # run 50-digit mpmath cross-check
make verify-lean    # run Lean 4.36.0 build, leanchecker, and 10/10 #print axioms
make check-sums     # verify SHA-256 checksums in results/SHA256SUMS
```

## Cite as

Michaël Perreault, *Complete Below-Threshold All-Channel Linear Spectrum and Certified Dipole Doublet of the Charge-1 Baby Skyrmion*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The manuscripts, archived certificates, and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The C99 code, Python scripts, and Lean 4 formalization are licensed under the MIT License (`LICENSE`).
