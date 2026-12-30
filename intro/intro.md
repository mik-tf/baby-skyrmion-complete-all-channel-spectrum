---
title: "The subtle vibration of a planar soliton: complete below-threshold all-channel spectrum of the charge-1 baby Skyrmion"
description: "A plain-language introduction to our below-threshold all-channel spectral proof for the canonical charge-1 baby Skyrmion at alpha = 1, gamma = 1: why the unweighted Hessian has no bound states below 1/2, why the Skyrme kinetic weight creates one shallow dipole mode, and how a Schur cutoff plus C99 intervals and Lean 4 classify every channel."
author: "Michaël Perreault"
date: "2026-12-30"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Baby Skyrmion below-threshold spectrum"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Planar baby Skyrmions are localized two-dimensional spin textures stabilized against collapse by a quartic Skyrme derivative term and a symmetry-breaking potential. Around the symmetric charge-$1$ "hedgehog" soliton of the canonical old baby Skyrme model ($\alpha = 1$, $\gamma = 1$, continuum threshold $m^2 = 1/2$), numerical shooting on truncated radial boxes misses a delicate phenomenon right below threshold: the static $L^2$ energy Hessian has zero positive bound states anywhere below $1/2$, yet the dynamical kinetic weight from the Skyrme term creates a shallow $k = 1$ dipole doublet anchored at $\omega_{1,1}^2 \approx 0.4993463$, whose tail decays over a length scale near $39.11$. This plain-language introduction explains how an exact radial profile certification, a Schur-complement matrix cutoff verified in Lean 4 for all $|k| \ge 3$, and finite-channel Dirichlet-to-Neumann shooting classify every angular momentum sector $k \in \mathbb{Z}$ rigorously. It accompanies the research paper *Complete Below-Threshold All-Channel Linear Spectrum and Certified Dipole Doublet of the Charge-1 Baby Skyrmion*.

**Keywords.** baby Skyrmion, Skyrme model, linear stability, all-channel spectrum, dipole mode, Dirichlet-to-Neumann map, interval arithmetic, Lean 4.

**MSC 2020.** 35Q51 (primary); 35B35, 35P05, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25774932](https://doi.org/10.5281/zenodo.25774932). This text is licensed under CC BY 4.0.*

# A planar spin texture and a hidden threshold state {#sec.knot}

In two spatial dimensions, a unit-charge baby Skyrmion is a localized planar field texture (a smooth map from the plane onto the sphere $S^2$, rather than a literal three-dimensional magnetic knot) pointing to the south pole ($\phi = -e_3$, angle $f = \pi$) at the center $r = 0$, strictly inside $0 < f(r) < \pi$ for $r > 0$, and relaxing to the north-pole vacuum ($f \to 0$) at spatial infinity [PSZ95a, PSZ95b]. Derrick's scaling law demands a delicate balance between the quartic Skyrme energy $E_4$ and the potential energy $E_0$: at the symmetric equilibrium profile $f(r)$, virial equipartition holds to $E_4 = E_0$ (Figure 1, panel a).

When this soliton vibrates slightly in time, $\phi(t, x)$, perturbations decompose by axial angular momentum $k \in \mathbb{Z}$ into scalar radial sectors ($0^+$ breathing and $0^-$ internal phase rotation) and coupled $2 \times 2$ radial systems for $k \ge 1$ [PSZ95b, WH00, PW04]. Above the continuum threshold $m^2 = 1/2$, waves radiate freely to infinity; at $\omega^2 = 0$, exact continuous symmetries (internal target rotation and planar translations) generate zero-frequency modes; and strictly inside $(0, 1/2)$, positive-energy bound states determine internal oscillations and linear stability.

![Certified charge-1 hedgehog profile and large-k cutoff. Panel (a) shows f(r), -f'(r), and the inset virial energy densities e_2, e_4, e_0 with E_4 = E_0. Panel (b) compares the pointwise matrix lower bound lambda_min(B(r; k)) for k = 3 (strictly positive everywhere with minimum >= 1.728597) against k = 2 (which dips to approx -0.6746 near r = 0, shown in the inset).](../figures/fig1_profile_and_cutoff.png){width=90%}

<!-- audio-description
Two-panel figure of the charge-1 baby Skyrmion hedgehog and large-k cutoff. Panel (a) plots the decreasing profile f(r) from pi to 0, its negative slope -f'(r), and an inset of the virial energy densities e_2, e_4, and e_0 satisfying E_4 = E_0. Panel (b) plots lambda_min(B(r; k)) for k = 3 staying strictly above 1.728597 everywhere while k = 2 dips below zero near r = 0 as magnified in the inset.
-->

Why is a complete spectrum theorem hard here? On the numerical side, the dynamical $k = 1$ dipole mode sits within $0.000654$ of the threshold $1/2$, giving it a decay length $\kappa^{-1} \approx 39.11$. Any finite computational box of radius $R = 30$ with homogeneous Dirichlet boundary conditions $u(30) = v(30) = 0$ truncates that long exponential tail prematurely, pushing the second Dirichlet root above threshold to $0.501382 > 1/2$. On the mathematical side, proving spectral stability across *all* integers $k \in \mathbb{Z}$ requires eliminating infinitely many channels $|k| \ge K_*$ at once rather than checking $k = 1, 2, 3, \dots$ one by one.

# Taming infinitely many channels at $k = 3$ {#sec.cutoff}

To settle all high angular momentum sectors uniformly, we integrate the off-diagonal first-derivative cross terms in the radial second-variation form by parts and complete the square in the radial derivative $u'$. That step hinges on a single rational Schur-complement identity verified in Lean 4:
$$(1 + q) - \frac{p q}{1 + p} = \frac{1 + p + q}{1 + p} \ge 1 \qquad (\forall p, q \ge 0).$$
Because $d_2(r) = (1 + p + q)/(1 + p) \ge 1$, the remaining quadratic form sits above a symmetric $2 \times 2$ matrix $B(r; k)$ whose diagonal grows like $k^2$. At $k = 2$, $B(r; 2)$ dips to approximately $-0.6746$ as $r \to 0^+$, so $k = 2$ cannot serve as a uniform pointwise cutoff. Stepping up to $k = 3$, interval arithmetic certifies $\lambda_{\min}(B(r; 3)) \ge 1.728597 > 0$ globally on $[0, \infty)$ (Figure 1, panel b), and induction in Lean 4 lifts positivity automatically to every $|k| \ge 3$.

# Finite channels below cutoff and the shallow dipole {#sec.dipole}

Only four radial channels sit below $|k| \ge 3$: $0^+$, $0^-$, and the coupled $2 \times 2$ systems $k = 1, 2$ (with $k = 3$ also independently cross-checked). Using an order-$10$ origin Taylor model on $[0, 1/4]$, $12$-th order Lohner-QR integration on $[1/4, 25]$, an asymptotic Bessel-exponential contraction on $[25, \infty)$, and exact exterior Dirichlet-to-Neumann and Hardy barriers (which replace truncated-box boundary conditions with exact analytical tail stiffness at $R_{\mathrm{ext}} = 25$), we obtain the full discrete spectrum:

1. **Exact Morse index $0$ and $3$-dimensional kernel:** Neither the static $L^2$ Hessian nor the dynamical pencil has any negative eigenvalue. Only the zero-frequency symmetry modes sit at zero: one internal rotation $\sin f(r)$ in $0^-$ and the two spatial translations $(f'(r), -\sin f(r)/r)$ in $k = 1$.
2. **Zero unweighted $L^2$ bound states in $(0, 1/2)$:** Every channel of the static $L^2$ Hessian has zero positive-energy bound states in $(0, 1/2)$.
3. **One positive-energy dynamical dipole doublet in $k = 1$:** While $0^+$, $0^-$, $k = 2$, and $|k| \ge 3$ have zero positive-energy bound states in $(0, 1/2)$ dynamically, the Skyrme kinetic weight $M_{\mathrm{dyn}} \ge I$ pulls a single genuine vibrational $k = 1$ dipole doublet just below $1/2$, with eigenvalue enclosed inside $\omega_{1,1}^2 \in [0.49934624, 0.49934636]$ (Figure 2).

Figure 2 illustrates this long-tailed dipole mode numerically and summarizes the full spectral classification across all channels.

![Numerical k = 1 dipole doublet profile and complete all-channel discrete spectrum. Panel (a) plots the numerical RK4/Bessel k = 1 dynamical bound mode (u_11, v_11) with decay length kappa^-1 approx 39.11, showing why a naive Dirichlet box at R = 30 truncates the tail prematurely while DtN matching at R_ext = 25 resolves its eigenvalue bracket. Panel (b) summarizes all eigenvalues across 0+, 0-, k = 1, 2, |k| >= 3 below threshold 1/2.](../figures/fig2_k1_dipole_and_spectrum.png){width=90%}

<!-- audio-description
Two-panel figure of the shallow k = 1 dynamical dipole mode and the all-channel spectrum summary. Panel (a) shows the long-tailed mode components u_{1,1}(r) and v_{1,1}(r) decaying with length scale 39.11, marking the truncated R = 30 box versus the R_ext = 25 Dirichlet-to-Neumann matching boundary. Panel (b) compares eigenvalues below threshold 1/2 across 0+, 0-, k = 1, 2, and |k| >= 3 for both L^2 and dynamical problems.
-->

Every finite-domain bound is audited by a zero-`libm` strict-C99 interval certifier (`-O0 == -O2 == UBSan+ASan` across GCC 13.3.0 and 15.2.0, 8/8 paired sabotage rejections [Moo66, Loh87, Tuc11]), $50$-digit `mpmath` cross-checks, outward-decimal containment verification, and the standalone zero-`sorry` Lean 4.36.0 kernel.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read-paper .unnumbered}

This introduction accompanies the research paper *Complete Below-Threshold All-Channel Linear Spectrum and Certified Dipole Doublet of the Charge-1 Baby Skyrmion* by Michaël Perreault (version 1.0, December 2026), which contains all formal proofs, exact hexadecimal tables, the zero-`libm` C99 certifier, the `mpmath` cross-check, the Lean 4.36.0 library, and the verification archive (target public repository: https://github.com/mik-tf/baby-skyrmion-complete-all-channel-spectrum).

# References {#sec.refs .unnumbered}

- **[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in *Computerarithmetic: Scientific Computation and Programming Languages* (E. Kaucher, U. Kulisch, C. Ullrich, eds.), Teubner, Stuttgart, 1987, pp. 255-286.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[PSZ95a]** B. M. A. G. Piette, B. J. Schroers, W. J. Zakrzewski, *Multisolitons in a two-dimensional Skyrme model*, Z. Phys. C **65** (1995), 165-174, arXiv:hep-th/9406160.
- **[PSZ95b]** B. M. A. G. Piette, B. J. Schroers, W. J. Zakrzewski, *Dynamics of baby Skyrmions*, Nucl. Phys. B **439** (1995), 205-235, arXiv:hep-ph/9410256.
- **[PW04]** B. M. A. G. Piette, R. S. Ward, *Planar Skyrmions: vibrational modes and dynamics*, Physica D **201** (2005), 45-55, doi:10.1016/j.physd.2004.12.001, arXiv:hep-th/0402210.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[WH00]** H. Walliser, G. Holzwarth, *Casimir energy of skyrmions in the (2+1)-dimensional O(3)-model*, Phys. Rev. B **61** (2000), 2819, arXiv:hep-ph/9907492.
