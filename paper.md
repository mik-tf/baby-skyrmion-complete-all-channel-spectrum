---
title: "Complete Below-Threshold All-Channel Linear Spectrum and Certified Dipole Doublet of the Charge-1 Baby Skyrmion"
description: "A computer-assisted proof of the complete all-channel (k in Z) linear spectral classification below threshold m^2 = 1/2 for the canonical charge-1 hedgehog baby Skyrmion (alpha = 1, gamma = 1), proving Morse index 0, exact 3-dimensional symmetry kernel, zero unweighted L^2 bound states in (0, 1/2), and a unique dynamical k = 1 dipole doublet in [0.49934624, 0.49934636]."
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
header_title: "Baby Skyrmion complete below-threshold spectrum"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We give a computer-assisted proof of the complete all-channel ($k \in \mathbb{Z}$) linear spectral classification below threshold $m^2 = 1/2$ for the canonical charge-$1$ hedgehog of the planar ("old") baby Skyrme model ($E[\phi] = \frac{1}{2}\int_{\mathbb{R}^2}(|\nabla\phi|^2 + |\partial_1\phi\times\partial_2\phi|^2 + (1 - \phi_3))\,d^2x$, $\alpha = \gamma = 1$). Combining an order-$10$ dual Taylor-model origin chart on $[0, 1/4]$, order-$12$ Lohner-QR integration, an asymptotic Banach contraction on $[25, \infty)$, and $2 \times 2$ Krawczyk matching at $R_{\mathrm{match}} = 6$, we certify a strictly decreasing profile ($f(0) = \pi$, $0 < f(r) < \pi$ for $r > 0$, $f'(r) < 0$ on $[0, \infty)$) with $c_* \in [1.4144982636104603,\, 1.4144982636132329]$ and $c_\infty \in [3.6620365882533723,\, 3.6620365971038083]$. Integrating cross-derivatives by parts and completing the square via $(1 + q) - pq/(1 + p) = (1 + p + q)/(1 + p) \ge 1$ reduces all $|k| \ge 3$ channels to a pointwise $2 \times 2$ matrix bound at $k = 3$ ($\min_r \lambda_{\min}(B(r; 3)) \ge 1.728597 > 0$) propagated to every $|k| \ge 3$ inside a zero-`sorry` Lean 4.36.0 kernel. For channels $0^+$, $0^-$, and $k = 1, 2$, Lohner-QR shooting with Riccati, Bessel Dirichlet-to-Neumann, and critical Hardy barriers proves Morse index $0$ across all $k \in \mathbb{Z}$, exact $3$-dimensional $L^2$ kernel ($0^-$ internal rotation $\sin f$ plus the $k = 1$ translation doublet), zero unweighted $L^2$ bound states in $(0, 1/2)$, and a unique dynamical $k = 1$ dipole doublet $\omega_{1,1}^2 \in [0.49934624, 0.49934636]$ (binding energy $> 0.00065364$) for $H\eta = \omega^2 M_{\mathrm{dyn}}\eta$. Verified by a zero-`libm` C99 certifier (`-O0 == -O2 == UBSan+ASan` on GCC 13.3.0 and 15.2.0, 8/8 paired sabotage rejections), $50$-digit `mpmath`, and `leanchecker`.

**Keywords.** baby Skyrmion, Skyrme model, linear stability, all-channel spectrum, dipole mode, Dirichlet-to-Neumann map, interval arithmetic, Krawczyk operator, Lean 4.

**MSC 2020.** 35Q51 (primary); 35B35, 35P05, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25774932](https://doi.org/10.5281/zenodo.25774932). Research paper. The text and figures are licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}{Proposition}
\theoremstyle{remark}
\newtheorem{remark}{Remark}
```

# Introduction {#sec.intro}

## The canonical baby Skyrme model and prior work {#sec.background}

The baby Skyrme model is the $(2+1)$-dimensional $O(3)$ nonlinear sigma model stabilized against Derrick scaling collapse by a quartic Skyrme term and a symmetry-breaking potential. Introduced by Piette, Schroers, and Zakrzewski [PSZ95a, PSZ95b] in the "old" pion-mass potential normalization, the static energy functional for a map $\phi : \mathbb{R}^2 \to S^2 \subset \mathbb{R}^3$ approaching the vacuum $e_3 = (0, 0, 1)$ at spatial infinity is
$$E[\phi] = \frac{1}{2} \int_{\mathbb{R}^2} \left( |\nabla \phi|^2 + \gamma |\partial_1 \phi \times \partial_2 \phi|^2 + \alpha (1 - \phi_3) \right) d^2x, \tag{1}$$
with coupling constants $\gamma > 0$ and $\alpha > 0$. Throughout this work we freeze the canonical equal-coefficient normalization $\alpha = 1$, $\gamma = 1$ inside the common $1/2$ prefactor, which fixes the continuum threshold of the linearized fluctuation spectrum at
$$m^2 := \frac{\alpha}{2} = \frac{1}{2}, \qquad m = \frac{1}{\sqrt{2}}. \tag{2}$$
In the dynamical $(2+1)$-dimensional Lagrangian $\mathcal{L} = \frac{1}{2} \partial_\mu \phi \cdot \partial^\mu \phi - \frac{\gamma}{4} (\partial_\mu \phi \times \partial_\nu \phi)^2 - m^2 (1 - \phi_3)$, small harmonic fluctuations $\phi(t, x) = \exp_{\phi_0}(\mathrm{Re}(e^{i\omega t}\eta(x)))$ around a static equilibrium $\phi_0$ satisfy the generalized eigenvalue problem
$$H \eta = \omega^2 M_{\mathrm{dyn}} \eta, \tag{3}$$
where $H$ is the static Hessian operator (whose unweighted spectral problem $H \eta = \lambda \eta$ governs $L^2$ energetic stability) and $M_{\mathrm{dyn}} \ge I$ is the positive-definite dynamical kinetic-weight matrix inherited from the time derivatives in the quartic Skyrme term [PSZ95b, PW04].

For topological charge $B = 1$ (with orientation $B = -\deg(\phi_0) = -\frac{1}{4\pi}\int_{\mathbb{R}^2}\phi_0 \cdot (\partial_1 \phi_0 \times \partial_2 \phi_0)\,d^2x = 1$ [PSZ95a, MS04]), the hedgehog ansatz in polar coordinates $(r, \theta)$ is
$$\phi_0(r, \theta) = \bigl(\sin f(r) \cos\theta,\, \sin f(r) \sin\theta,\, \cos f(r)\bigr), \tag{4}$$
with boundary conditions $f(0) = \pi$ and $\lim_{r\to\infty} f(r) = 0$. Substituting (4) into (1) gives the reduced radial energy $E = E_2 + E_4 + E_0$ with
$$\begin{aligned}
E_2 &= \pi \int_0^\infty \left(f'^2 + \frac{\sin^2 f}{r^2}\right) r\,dr, \qquad
E_4 = \pi \int_0^\infty \frac{f'^2 \sin^2 f}{r^2} r\,dr, \\
E_0 &= \pi \int_0^\infty (1 - \cos f)\,r\,dr,
\end{aligned} \tag{5}$$
and Euler-Lagrange equation
$$r (r^2 + \sin^2 f) f'' + (r^2 - \sin^2 f) f' + r f'^2 \sin f \cos f - r \sin f \cos f - \frac{1}{2} r^3 \sin f = 0. \tag{6}$$
Piette, Muller-Kirsten, Tchrakian, and Zakrzewski [PMKTZ94] (as credited in [PSZ95a, Sec. 2] and [PSZ95b, Ref. 6]) introduced the static planar soliton equation, and Piette, Schroers, and Zakrzewski [PSZ95a, PSZ95b] developed the dynamical baby Skyrme model at $\mu^2 = 0.1$ with unit quartic normalization (corresponding in (1) to $\gamma = 1$, $\alpha = 0.2$, or equal coefficients $\sqrt{0.2}$ after radial rescaling), establishing the massive asymptotic profile and far-field dipole scattering. Walliser and Holzwarth [WH00] (eqs. (6), (11)-(16), Secs. 3.1-3.2, and Table 2) carried out the one-loop fluctuation and magnon-soliton phase-shift analysis for dimensionless energy coefficients $(a, 2a)$ inside the common $1/2$ prefactor; rescaling $x = 2^{-1/4} r$ maps $a = 1/\sqrt{2} \approx 0.70710678$ directly to our canonical normalization $\alpha = \gamma = 1$ (with threshold $\omega_{\mathrm{th}}^2 = a$ in [WH00] vs $1/2$ here, and transverse Fourier convention $v = -g_M$ for the cosine partner). At the three-decimal table heading $a = 0.707$, Table 2 of [WH00] reported a single $M = 1$ dipole bound state with relative frequency $\omega/\omega_{\mathrm{th}} = 0.99994$, whereas at $a = 1/\sqrt{2}$ ($\alpha = \gamma = 1$) our certified enclosure gives $\omega_{1,1}/m \in [0.99934603, 0.99934616]$ ($\approx 0.999346095$); [WH00] constitutes the prior numerical identification of this $k = 1$ dipole bound state. Subsequently, Piette and Ward [PW04] (eqs. (1)-(5), Sec. 3, and Fig. 1, fixing $\gamma = \alpha$ inside the common $1/2$ prefactor so their old-potential endpoint $\alpha = 1$ coincides with (1)) surveyed the positive/negative parity channels and dipole branch numerically across $\alpha$, reporting no internal modes for the old potential at $\alpha < 1$ (leaving the exact endpoint $\alpha = 1$ open) and the first branch in the dipole sector, while comparing with the "new" potential $1 - \phi_3^2$ (see also Manton and Sutcliffe [MS04]). On the rigorous PDE side, Greco [Gre20] proved variational existence criteria for unit-charge baby Skyrmions across broad potential families, without quantitative shooting bounds on $(c_*, c_\infty)$ or linearized spectral classification.

Finite-box numerical discretizations are notoriously delicate near threshold: for $\alpha = 1, \gamma = 1$, the dynamical $k = 1$ dipole mode has decay rate $\kappa = \sqrt{1/2 - \omega_{1,1}^2} \approx 0.025567$ (decay length $\kappa^{-1} \approx 39.11$), so on a truncated box $R = 30$ with homogeneous Dirichlet conditions $u(30) = v(30) = 0$ its excited root shifts to $E_{\mathrm{dir},2}(30) \approx 0.501382 > 1/2$ and mimics an unbound continuum state (verified in `code/mpmath_crosscheck.py`), whereas the unweighted $L^2$ Hessian has no positive discrete bound states below $1/2$ at all.

**What is new.** To our knowledge (after a dated December 2026 search across arXiv, OpenAlex, Crossref, Zenodo, GitHub, and Hexagon), no prior computer-assisted proof certifies the complete below-threshold all-channel ($k \in \mathbb{Z}$) linear spectrum of the charge-$1$ baby Skyrmion hedgehog at $\alpha = 1, \gamma = 1$. We establish (i) rigorous existence and monotonicity of the profile inside tight Krawczyk bounds on $(c_*, c_\infty)$, (ii) a purely analytic plus Lean 4 formal cutoff reducing all $|k| \ge 3$ channels to a finite pointwise certificate at $k = 3$, and (iii) exact Morse index $0$, exact $3$-dimensional $L^2$ kernel, absence of unweighted $L^2$ bound states in $(0, 1/2)$, and a unique certified dynamical $k = 1$ dipole doublet in $[0.49934624, 0.49934636]$.

## Main theorem {#sec.main}

All intervals reported below are outward-rounded decimal enclosures of exact IEEE-754 binary64 hexadecimal intervals certified in `results/cert_O2.txt`.

```{=latex}
\begin{theorem}[Complete all-channel linear spectrum at $\alpha = 1$, $\gamma = 1$, $m^2 = 1/2$]\label{thm:main}
```

Consider the canonical charge-$1$ baby Skyrme model (1)-(2) with $\alpha = 1$, $\gamma = 1$, $m^2 = 1/2$. Then:

1. **Certified hedgehog profile.** There exists a smooth radial solution $f : [0, \infty) \to (0, \pi]$ of (6) with $f(0) = \pi$, $\lim_{r\to\infty} f(r) = 0$, $0 < f(r) < \pi$ on $(0, \infty)$, and $f'(r) < 0$ everywhere on $[0, \infty)$, whose regular origin slope $c_* := -f'(0)$ and asymptotic tail amplitude $c_\infty := \lim_{r\to\infty} \sqrt{r}\,e^{m r} f(r)$ satisfy
   $$\begin{aligned}
   c_* &\in [1.4144982636104603,\, 1.4144982636132329], \\
   c_\infty &\in [3.6620365882533723,\, 3.6620365971038083].
   \end{aligned}$$
2. **All-channel spectral classification for $k \in \mathbb{Z}$.** Under the $SO(2)_{\mathrm{diag}}$ Fourier decomposition in Section \ref{sec.hessian}, the closed self-adjoint Friedrichs realization of the second variation $H$ on $L^2(\mathbb{R}^2; T_{\phi_0} S^2)$ (with form domain $H^1(\mathbb{R}^2; T_{\phi_0} S^2)$) and the dynamical pencil (3) both have essential spectrum $[1/2, \infty)$, identical Morse index, and identical kernel, and satisfy across every integer $k \in \mathbb{Z}$:
   - **Morse index $0$:** neither $H$ nor the dynamical pencil has any negative eigenvalue in any channel $k \in \mathbb{Z}$;
   - **Exact $3$-dimensional kernel:** $\dim \ker H = 3$, consisting of the simple $0^-$ internal $SO(2)$ rotation mode $(0, \sin f(r))$ (multiplicity $1$) and the $k = 1$ spatial translation doublet generated by $(f'(r), -\sin f(r)/r)$ (multiplicity $2$);
   - **Unweighted $L^2$ spectrum in $(0, 1/2)$:** $H$ has **zero** discrete eigenvalues in $(0, 1/2)$ across every channel $k \in \mathbb{Z}$;
   - **Dynamical Skyrme spectrum in $(0, 1/2)$:** the dynamical problem $H \eta = \omega^2 M_{\mathrm{dyn}} \eta$ has **zero** eigenvalues in $(0, 1/2)$ in channels $0^+$, $0^-$, $k = 2$, and all $|k| \ge 3$ (with $k = 3$ verified both by the $|k| \ge 3$ cutoff and independently by Lohner-QR shooting), and has **exactly one** dipole doublet (multiplicity $2$) in channel $k = 1$ satisfying
     $$\omega_{1,1}^2 \in \left[E_-,\, E_+\right] \subset \left[0.49934624,\, 0.49934636\right], \qquad \frac{1}{2} - \omega_{1,1}^2 \ge 0.00065364,$$
     with squared-frequency binding gap $\frac{1}{2} - \omega_{1,1}^2 \ge 0.00065364$ (corresponding to frequency difference $m - \omega_{1,1} \approx 0.0004623$).

```{=latex}
\end{theorem}
```

<!-- statement
id: thm:main
label: PROVED
certificate: results/cert_O2.txt
-->

The proof of Theorem 1 (Theorem \ref{thm:main}) is organized into four parts: Section \ref{sec.background-proof} certifies the hedgehog profile, Section \ref{sec.hessian} derives the decoupled radial Hessian channels and symmetry fields, Section \ref{sec.cutoff} proves the uniform $|k| \ge 3$ cutoff (paired with `CutoffAlgebra.lean`), and Section \ref{sec.finite} certifies the finite channels $0^+, 0^-, k=1,2$ (plus an independent $k = 3$ shooting cross-check) using Lohner-QR integration, exterior Riccati/Bessel Dirichlet-to-Neumann bounds, and `SpectralAssembly.lean`.

# Certified hedgehog profile {#sec.background-proof}

To resolve the removable coordinate singularity at $r = 0$ and the exponential decay at infinity, we combine three rigorous charts matched at $r_0 = 1/4$, $R_{\mathrm{match}} = 6$, and $R_{\mathrm{ext}} = 25$.

```{=latex}
\begin{proposition}[Background profile existence, positivity, and monotonicity]\label{prop:bg}
```

Let $I_{c_*} = [1.4144982636104603,\, 1.4144982636132329]$ and $I_{c_\infty} = [3.6620365882533723,\, 3.6620365971038083]$. Then there exists a shooting pair $(c_*, c_\infty) \in I_{c_*} \times I_{c_\infty}$ (unique inside the Krawczyk test box $X$ below) for which the unique smooth solution $f \in C^\infty([0, \infty))$ of (6) satisfies $f(r) = \pi - r u(r^2)$ on $[0, 1/4]$ with $u(0) = c_*$, matches smoothly across $[1/4, 25]$ inside a $12$-th order Lohner-QR enclosure, and satisfies on $[25, \infty)$ the asymptotic expansion
$$f(r) = c_\infty \frac{e^{-mr}}{\sqrt{r}} \bigl(w_0(r) + \delta(r)\bigr), \qquad w_0(r) = 1 + \sum_{j=1}^{10} a_j r^{-j}, \qquad m = \frac{1}{\sqrt{2}}, \tag{7}$$
with $a_{j+1} = -\frac{(j + 3/2)(j - 1/2)}{2m(j + 1)} a_j$ ($a_0 = 1$) and Banach contraction remainder $\delta \in C_0^1([25, \infty))$ ($\lim_{r\to\infty}\delta(r) = 0$) satisfying $|\delta(r)| \le \delta_0$, $|\delta'(r)| \le \delta_1$, $w_0(r) - \delta_0 > 0.1$, and $w_0'(r) + \delta'(r) - (m + \frac{1}{2r})(w_0(r) + \delta(r)) < 0$ on $[25, \infty)$. Everywhere on $[0, \infty)$, $f(0) = \pi$, $0 < f(r) < \pi$ for all $r > 0$, and $f'(r) < 0$ everywhere on $[0, \infty)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop:bg
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof of Proposition 1.* Writing $q(r) := \pi - f(r) = r u(s)$ in the squared radius $s = r^2$ and $z(s) := du/ds$ removes all negative powers of $r$ from (6). Using $\sin q = r u S_1(s u(s)^2)$ and $\cos q = C_0(s u(s)^2)$ with alternating Taylor series $S_1(x) = \sum_{n=0}^\infty (-1)^n x^n / (2n+1)!$ and $C_0(x) = \sum_{n=0}^\infty (-1)^n x^n / (2n)!$, (6) becomes
$$4(2 z + s z_s) = -\frac{R_{\mathrm{orig}}(s, u, z)}{1 + u(s)^2 S_1(s u(s)^2)^2},$$
where $R_{\mathrm{orig}} = 4 u^2 S_1(C_0 - S_1) z + 4 s z^2 u S_1 C_0 + u^3(D_1(q^2) + u^2 S_1 D_2(q^2)) + \frac{1}{2} u S_1$, with $q^2 = s u(s)^2$ and entire functions $D_1(x) = (1 - S_1(x)C_0(x))/x$ and $D_2(x) = (C_0(x) - S_1(x))/x$. Integrating once in $s$ with $u(s) = c + \int_0^s z(t)\,dt$ defines the Volterra map $T_c : C^0([0, 1/16]) \to C^0([0, 1/16])$ via
$$(T_c z)(s) = -\frac{1}{4 s^2} \int_0^s t \frac{R_{\mathrm{orig}}(t, u(t), z(t))}{1 + u(t)^2 S_1(t u(t)^2)^2}\,dt \quad (s > 0), \qquad (T_c z)(0) = -\frac{R_{\mathrm{orig}}(0, c, z(0))}{8(1 + c^2)}.$$
In the sup norm $\|\cdot\|_\infty$ on $C^0([0, 1/16])$, dual degree-$10$ Taylor-model iteration (`DTM`) encloses $T_c(z) \subset z$ and computes the exact chain-rule Lipschitz bound $L_{\mathrm{orig}} < 1/2 < 1$ in `certify_bg_origin`. By the uniform contraction theorem, $z_c \in C^0([0, 1/16])$ exists uniquely in the Taylor-model ball, depends $C^1$-smoothly on $c$ with $(\partial_c u, \partial_c z)$ enclosed by the `dv` channel of `DTM`, and satisfies $u \in C^\infty([0, 1/16])$ by bootstrapping the Volterra integral, so $f(r) = \pi - r u(r^2)$ extends smoothly across $r = 0$.

On $[25, \infty)$, factoring $\varepsilon(r) = c_\infty e^{-mr}/\sqrt{r}$ out of (6) and eliminating $f''$ in the cubic nonlinear remainder $N_{\mathrm{tail}}(r, \delta, \delta')$ via (6) isolates the linear residual $(N + \frac{3}{2})(N - \frac{1}{2}) a_N r^{-(N+2)}$ at $N = 10$ and the linear potential $-3/(4r^2)$. Integrating twice from $\infty$ gives a self-mapping $\Psi_{c_\infty}$ on $C_0^1([25, \infty)) = \{(\delta, \delta') : \lim_{r\to\infty}\delta(r) = 0\}$ equipped with the weighted norm $\|(\delta, \delta')\|_* := \max(\|\delta\|_\infty, 25\|\delta'\|_\infty)$. In `certify_bg_tail`, exact interval partial-derivative bounds verify strict self-mapping and contraction $L_{\mathrm{tail}} < 1/4$ (including the $j = 1$ term $2 a_1 / r^3$ in the $w_0''$ bound), proving $\lim_{r\to\infty} \delta(r) = 0$, bounding parameter sensitivities $(\partial_{c_\infty} f(25), \partial_{c_\infty} f'(25))$ from the common max-norm bound $\max(\|\partial_{c_\infty}\Psi_0\|_\infty, 25\|\partial_{c_\infty}\Psi_1\|_\infty)/(1 - L_{\mathrm{tail}})$ via the exact signed decomposition $f''/\varepsilon - L = (1 - q)H - qL$ (where $L = -u/r + w/r^2 + w/2$, $H = pu/r - f'^2 S/(r^2\varepsilon) + (S - f)/(r^2\varepsilon) + (\sin f - f)/(2\varepsilon)$, $S = \sin f \cos f$, $p = \sin^2 f / r^2$, $q = p/(1+p)$) whose $c_\infty$-derivative at fixed $(w, u)$ is $\partial_{c_\infty}(f''/\varepsilon - L) = (1 - q)H_{c_\infty} - q_{c_\infty}(L + H)$, bounded using $|1 - q| \le 1$, $|q_{c_\infty}| \le |p_{c_\infty}| \le 2 f_b^2/(c_{\mathrm{lo}} R^2)$, $|S| \le |f|$, $|S'| \le 1$, $|f\cos(2f) - S| \le \frac{4}{3}|f|^3$, and $|f\cos f - \sin f| \le \frac{1}{3}|f|^3$, bounding $|\delta''(r)| \le 2m|\delta'| + |G|$ inside `fpp_env`, and certifying the strict monotonicity margin $m(w_{0,\min} - \delta_0) - (w'_{0,\max} + \delta_1) > 0$ so $w_0' + \delta' - (m + \frac{1}{2r})(w_0 + \delta) < 0$ on $[25, \infty)$.

Between $r_0 = 1/4$ and $R_{\mathrm{ext}} = 25$, order-$12$ automatic-differentiation Taylor steps with $2 \times 2$ Lohner QR wrapping control propagate both $(f, f')$ and the variational fundamental matrix $\Phi$ (enclosed at every step in both directions with its own order-$12$ Picard-Lindelof Lagrange remainder `bg_var_jet`) to $R_{\mathrm{match}} = 6$. In C99 (`certify_background_profile`), on the input test box
$$X = [1.4144982633719054 \pm 10^{-7}] \times [3.6620366184040285 \pm 10^{-5}],$$
the $2 \times 2$ Krawczyk operator $K(X) = x_0 - Y F(x_0) + (I - Y J(X))(X - x_0)$ satisfies $\|I - Y J(X)\|_\infty \le 0.013827768 < 1$ (certifying invertibility of the preconditioner $Y$ and of every Jacobian $A \in J(X)$ by Neumann series) and strict interior inclusion $K(X) \subset \mathrm{int}(X)$, proving existence and local uniqueness inside $X$ of a shooting solution in $K(X) = I_{c_*} \times I_{c_\infty}$ by Brouwer's fixed-point theorem [Moo66, Kra69, Loh87, Tuc11]. Subdividing $[0, 1/16]$ into $32$ subintervals in $s$, evaluating every Lohner step polynomial on $[1/4, 25]$, and verifying $w_0(r) - \delta_0 > 0.1$ on $[25, \infty)$ proves $0 < f(r) < \pi$ on $(0, \infty)$ and $f'(r) < 0$ on $[0, \infty)$ (`certify_bg_mono_pos`). At the $50$-digit solution $c_* \approx 1.4144982636118$, `mpmath_crosscheck.py` corroborates virial equipartition $E_4 = E_0$ to $5.27 \times 10^{-20}$ and topological charge $B = 1$ to $2.4 \times 10^{-21}$. $\square$

Figure 1 displays the certified hedgehog profile, its virial densities, and the $k=3$ pointwise cutoff versus the $k=2$ near-origin failure established in Section \ref{sec.cutoff}.

![Certified charge-1 hedgehog profile and large-k cutoff. Panel (a) shows f(r), -f'(r), and the inset virial energy densities e_2, e_4, e_0 with E_4 = E_0. Panel (b) compares the pointwise matrix lower bound lambda_min(B(r; k)) for k = 3 (strictly positive everywhere with minimum >= 1.728597) against k = 2 (which dips to approx -0.6746 near r = 0, shown in the inset).](figures/fig1_profile_and_cutoff.pdf){width=96%}

<!-- audio-description
Two-panel figure. Panel (a) plots the certified charge-1 hedgehog profile f(r) decreasing smoothly from pi at r = 0 to 0 as r grows, alongside -f'(r) peaking near r = 0 at c_* approx 1.4145 and decaying exponentially, with an inset plotting the Dirichlet e_2, Skyrme e_4, and potential e_0 radial energy densities satisfying E_4 = E_0. Panel (b) plots lambda_min(B(r; k)) against r: the k = 3 curve stays strictly positive everywhere with global minimum at least 1.728597, while the k = 2 curve dips negative near r = 0 down to approximately -0.6746 (shown magnified in the inset).
-->

Having established the smooth hedgehog profile and its global monotonicity, we now expand the second variation around this equilibrium.

# Second variation, harmonic decoupling, and symmetry kernel {#sec.hessian}

At the hedgehog $\phi_0(r, \theta) = (\sin f \cos\theta, \sin f \sin\theta, \cos f)$, define the smooth orthonormal tangent frame on $\mathbb{R}^2 \setminus \{0\}$:
$$e_1(r, \theta) := (\cos f \cos\theta,\, \cos f \sin\theta,\, -\sin f), \qquad e_2(\theta) := (-\sin\theta,\, \cos\theta,\, 0).$$
Writing geodesic perturbations $\phi_\varepsilon = \exp_{\phi_0}(\varepsilon \eta)$ with $\eta = a e_1 + b e_2$ and angular covariant derivatives $D_\theta a := a_\theta - b\cos f$, $D_\theta b := b_\theta + a\cos f$, we expand $E[\phi_\varepsilon]$ to second order on compactly supported smooth tangent fields $\eta \in C_c^\infty(\mathbb{R}^2; T_{\phi_0} S^2)$.

```{=latex}
\begin{proposition}[Second variation, channel orthogonality, and exact Jacobi fields]\label{prop:hessian}
```

For $\eta = a e_1 + b e_2 \in C_c^\infty(\mathbb{R}^2; T_{\phi_0} S^2)$ at $\alpha = \gamma = 1$, $m^2 = 1/2$, the second variation $Q[\eta] := \left.\frac{d^2}{d\varepsilon^2}\right|_{\varepsilon=0} E[\exp_{\phi_0}(\varepsilon \eta)]$ equals
$$\begin{aligned}
Q[\eta] &= \int_{\mathbb{R}^2} \left[ a_r^2 + b_r^2 + \frac{(D_\theta a)^2 + (D_\theta b)^2}{r^2} - \frac{\sin^2 f}{r^2} a^2 - f'^2 b^2 + \frac{\cos f}{2}(a^2 + b^2) \right] d^2x \\
&\quad + \int_{\mathbb{R}^2} \left[ \frac{\sin^2 f}{r^2} a_r^2 + \frac{f'^2}{r^2}(D_\theta b)^2 + \frac{4 f' \sin f}{r^2} a_r D_\theta b \right. \\
&\qquad\qquad\quad \left. - \frac{2 f' \sin f}{r^2} b_r D_\theta a - \frac{f'^2 \sin^2 f}{r^2}(a^2 + b^2) \right] d^2x,
\end{aligned} \tag{8}$$
and extends continuously to a closed semibounded quadratic form on $H^1(\mathbb{R}^2; T_{\phi_0} S^2)$ with essential spectrum $[1/2, \infty)$ for both $H$ and $M_{\mathrm{dyn}}^{-1} H$ (where $M_{\mathrm{dyn}} = \mathrm{diag}(1 + \sin^2 f / r^2,\, 1 + f'^2)$). Under the $SO(2)_{\mathrm{diag}}$ Fourier decomposition into $0^+$ ($a = u(r), b = 0$), $0^-$ ($a = 0, b = v(r)$), and the identical orthogonal pairs for $k \ge 1$ ($(a, b) = (u(r)\cos k\theta,\, v(r)\sin k\theta)$ and $(u(r)\sin k\theta,\, -v(r)\cos k\theta)$), $Q$ splits orthogonally across all channels, with:

1. exact zero-mode Jacobi field $v_0(r) = \sin f(r)$ in $0^-$ (internal $SO(2)$ rotation);
2. exact zero-mode Jacobi doublet $(u, v) = (f'(r), -\sin f(r)/r)$ in $k = 1$ (spatial translations).

```{=latex}
\end{proposition}
```

<!-- statement
id: prop:hessian
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof of Proposition 2.* Along $\phi_\varepsilon = \cos(\varepsilon|\eta|)\phi_0 + \sin(\varepsilon|\eta|)\frac{\eta}{|\eta|}$, using $\partial_r e_1 = -f' \phi_0$, $\partial_r e_2 = 0$, $\partial_\theta e_1 = \cos f\, e_2$, and $\partial_\theta e_2 = -\cos f\, e_1 - \sin f\, \phi_0$, direct differentiation and integration by parts of the first-variation term against (6) yield (8). Writing $\nabla^{\phi_0}$ for the induced connection on $\phi_0^* T S^2$ (so $|\nabla^{\phi_0}\eta|^2 = a_r^2 + b_r^2 + ((D_\theta a)^2 + (D_\theta b)^2)/r^2$ is globally smooth on $\mathbb{R}^2$), the quartic principal part in (8) splits as a nonnegative rank-$1$ square plus the covariant Jacobian determinant $\Omega_\eta := \frac{a_r D_\theta b - b_r D_\theta a}{r}$:
$$\frac{\sin^2 f}{r^2} a_r^2 + \frac{f'^2}{r^2}(D_\theta b)^2 + \frac{4 f' \sin f}{r^2} a_r D_\theta b - \frac{2 f' \sin f}{r^2} b_r D_\theta a = \left(\frac{\sin f}{r} a_r + f' \frac{D_\theta b}{r}\right)^2 + 2 g(r)\,\Omega_\eta.$$
Even at $r = 0$, where $g(0) = -c_*^2 \approx -2.00$ has magnitude exceeding $1$ so the cross term cannot be bounded pointwise by Cauchy-Schwarz, $\Omega_\eta$ vanishes on every rank-$1$ symbol and integrates by parts in regular local frames. Explicitly, cover $\mathbb{R}^2$ by a smooth partition of unity $\chi_0^2 + \chi_1^2 = 1$ subordinate to $B_1(0)$ and $\mathbb{R}^2 \setminus \overline{B_{1/2}(0)}$. On $B_1(0)$, $E_1(x) := \cos\theta\,e_1 + \sin\theta\,e_2 = (-1 + (1+\cos f)\cos^2\theta,\, (1+\cos f)\sin\theta\cos\theta,\, -\sin f\cos\theta)$ and $E_2(x) := -\sin\theta\,e_1 + \cos\theta\,e_2$ form a $C^\infty(B_1(0))$ orthonormal tangent frame (since $f(r) = \pi - r u(r^2)$ makes $1+\cos f = r^2 h_1(r^2)$ and $\sin f \cos\theta = x_1 u(r^2) S_1(r^2 u^2)$ smooth at $0$), with smooth bounded connection $1$-form $\omega_j^{(0)} = E_2 \cdot \partial_j E_1 = O(r)$; on $\mathbb{R}^2 \setminus \overline{B_{1/2}(0)}$, $\{e_1, e_2\}$ has smooth bounded connection $(\omega_r^{(1)}, \frac{1}{r}\omega_\theta^{(1)}) = (0, \frac{\cos f}{r})$. In each chart $\eta = \tilde{a} E_1 + \tilde{b} E_2$ satisfies $\Omega_\eta = (\partial_1 \tilde{a}\,\partial_2 \tilde{b} - \partial_2 \tilde{a}\,\partial_1 \tilde{b}) + R_{\mathrm{conn}}[\eta]$, where $R_{\mathrm{conn}}[\eta]$ contains only $\omega \cdot (\tilde{\eta} \otimes \nabla^{\phi_0}\tilde{\eta})$ and $\omega^2 |\tilde{\eta}|^2$ terms. Integrating the pure Jacobian $\partial_1 \tilde{a}\,\partial_2 \tilde{b} - \partial_2 \tilde{a}\,\partial_1 \tilde{b} = \partial_1(\tilde{a}\partial_2\tilde{b}) - \partial_2(\tilde{a}\partial_1\tilde{b})$ by parts against $2 g \chi_\alpha^2$ leaves only lower-order terms bounded by $C_0(|\nabla g| + |g|(|\omega| + |\nabla\chi_\alpha|))|\eta||\nabla^{\phi_0}\eta| + C_0|g||\omega|^2|\eta|^2$, with exponential decay $|g| + |\nabla g| = O(e^{-2mr})$ as $r \to \infty$ (and bounded smooth $\omega$ on each chart). Combining this with the remaining $O(e^{-2mr})$ zero-order terms in (8) and using Cauchy-Schwarz yields $\frac{1}{2}\|\nabla^{\phi_0}\eta\|_{L^2}^2 - C_1\|\eta\|_{L^2}^2 \le Q[\eta] \le C_2\|\eta\|_{H^1}^2$ on $C_c^\infty(\mathbb{R}^2 \setminus \{0\}; T_{\phi_0}S^2)$, which is dense in $H^1(\mathbb{R}^2; T_{\phi_0}S^2)$ in two dimensions (by standard logarithmic capacity cutoff near $0$). Hence $Q$ is closed and semibounded and defines a unique self-adjoint Friedrichs operator $H$ with form domain $H^1(\mathbb{R}^2; T_{\phi_0}S^2)$ [Kat95].

To determine $\sigma_{\mathrm{ess}}(H)$ without a singular rotating frame at infinity, define on $\{r \ge 1\}$ (where $0 < f(r) < \pi$) the parallel-transport frame $F_j(x) := (\hat{e}_j \cdot \hat{r}) e_1 + (\hat{e}_j \cdot \hat{\theta}) e_2 = \hat{e}_j + (\hat{e}_j \cdot \hat{r})((\cos f - 1)\hat{r} - \sin f\, e_3)$ ($j = 1, 2$), where $\hat{e}_1 = (1, 0, 0)$, $\hat{e}_2 = (0, 1, 0)$. Then $\{F_1, F_2\}$ is orthonormal on $T_{\phi_0(x)} S^2$ with $|\partial_x^\alpha(F_j(x) - \hat{e}_j)| = O(e^{-mr}/\sqrt{r})$ for $|\alpha| \le 2$ and exponentially decaying connection $\omega^{\mathrm{ext}} = O(e^{-mr}/\sqrt{r})$. Let $J_\infty : L^2(\{r \ge 1\}; T_{\phi_0}S^2) \to L^2(\{r \ge 1\}; \mathbb{R}^2)$ be the unitary coordinate map in $\{F_1, F_2\}$, fix a smooth cutoff $\chi \in C^\infty(\mathbb{R}^2)$ with $\chi = 0$ on $B_1(0)$ and $\chi = 1$ on $\mathbb{R}^2 \setminus B_2(0)$, let $H_0 := -\Delta + \frac{1}{2}$ on $L^2(\mathbb{R}^2; \mathbb{R}^2)$, and take $c > 0$ so $H + c \ge I$. On $B_2(0)$, uniform ellipticity gives $(H + c)^{-1} : L^2 \to H^2(B_2)$, so $(1 - \chi)(H + c)^{-1}$ (like $(1 - \chi)(H_0 + c)^{-1}$) is compact by Rellich-Kondrachov. On $\{r \ge 1\}$, writing $T := J_\infty \chi (H + c)^{-1} - (H_0 + c)^{-1} J_\infty \chi = (H_0 + c)^{-1}[(H_0 + c)J_\infty \chi - J_\infty \chi (H + c)](H + c)^{-1}$, the commutator terms supported in $\overline{B_2} \setminus B_1$ are compact by local $H^2 \hookrightarrow H^1$ compactness, while on $\{r \ge R\}$ ($R \ge 2$) all metric, connection, and potential coefficients of $J_\infty H J_\infty^* - H_0$ decay as $O(e^{-mr})$ (including $\sin f/r$ and $f'$ in the rank-$1$ term and $\omega^{\mathrm{ext}}$), giving operator norm $O(e^{-mR})$ from $H^1 \to H^{-1}$. Letting $R \to \infty$ shows $T$ is a norm limit of compact operators, hence compact. Pulling back Weyl sequences for $H_0$ supported in $\{r \ge R_n\}$ ($R_n \to \infty$) via $J_\infty^*$ and pushing forward Weyl sequences for $H$ via $J_\infty \chi$ gives $\sigma_{\mathrm{ess}}(H) = \sigma_{\mathrm{ess}}(H_0) = [1/2, \infty)$ by Weyl's criterion [RS78]. On the weighted Hilbert space $L^2(\mathbb{R}^2; T_{\phi_0} S^2, M_{\mathrm{dyn}}\,d^2x)$, $M_{\mathrm{dyn}}^{-1} H$ is self-adjoint and unitarily equivalent to $\widetilde{H} := M_{\mathrm{dyn}}^{-1/2} H M_{\mathrm{dyn}}^{-1/2}$ on unweighted $L^2$. Because $I \le M_{\mathrm{dyn}} \le C I$ and $|\partial_x^\alpha(M_{\mathrm{dyn}} - I)| = O(e^{-2mr}/r)$ for $|\alpha| \le 2$ (using smoothness of $f$ and exponential decay of $f, f', f''$), $J_\infty \chi (\widetilde{H} + c)^{-1} - (H_0 + c)^{-1} J_\infty \chi$ is likewise compact, yielding $\sigma_{\mathrm{ess}}(M_{\mathrm{dyn}}^{-1} H) = [1/2, \infty)$, while form congruence preserves Morse index and kernel dimension identically.

Substituting $a = u(r)\cos k\theta$, $b = v(r)\sin k\theta$ (or its $\pi/(2k)$-rotated partner) gives $D_\theta a = -(ku + v\cos f)\sin k\theta$ and $D_\theta b = (kv + u\cos f)\cos k\theta$, decoupling distinct $k \ge 1$ and separating $k = 0$ into $0^+$ and $0^-$. Differentiating the target $SO(2)$ rotation $\phi_0 \mapsto (\cos\delta\,\phi_{0,1} - \sin\delta\,\phi_{0,2},\, \sin\delta\,\phi_{0,1} + \cos\delta\,\phi_{0,2},\, \phi_{0,3})$ at $\delta = 0$ gives $(0, \sin f(r))$ in $0^-$, while differentiating spatial shifts $\phi_0(x - \delta e_1)$ gives $-(f'(r), -\sin f(r)/r)$ in $k = 1$ (spanning the same two-dimensional translation subspace as $(f'(r), -\sin f(r)/r)$); because $\phi_0 \in C^\infty(\mathbb{R}^2; S^2)$ decays exponentially, both symmetry fields lie in $H^1(\mathbb{R}^2; T_{\phi_0} S^2)$ and satisfy the radial Euler-Lagrange equations of (8) identically (corroborated to residual $< 5 \times 10^{-50}$ in `results/mpmath_crosscheck.txt`). $\square$

For each channel $k \ge 1$, collecting coefficients of $u'^2, v'^2, u'u, v'v, u'v, v'u, u^2, uv, v^2$ (dropping the common factor $\pi$ for $k \ge 1$, or $2\pi$ for $k = 0$) gives the radial Hamiltonian form
$$Q_k[u, v] = \int_0^\infty \left[ \langle y', r A(r) y' \rangle + 2 \langle y', r B_k(r) y \rangle + \langle y, r C_k(r) y \rangle \right] dr, \qquad y = \begin{pmatrix} u \\ v \end{pmatrix}, \tag{9}$$
where $A = \mathrm{diag}(1 + p(r),\, 1)$ with $p(r) := \sin^2 f / r^2$, $q(r) := f'^2$, $g(r) := f' \sin f / r$ ($g^2 = pq$),
$$r B_k = \begin{pmatrix} 2 g \cos f & 2 k g \\ k g & g \cos f \end{pmatrix}, \tag{10}$$
and $r^2 C_k$ has entries
$$\begin{aligned}
r^2 C_{k,uu} &= k^2 + (\cos^2 f - \sin^2 f)(1 + q) + \frac{1}{2} r^2 \cos f, \\
r^2 C_{k,vv} &= k^2(1 + q) + \cos^2 f - r^2 q - r^2 p q + \frac{1}{2} r^2 \cos f, \\
r^2 C_{k,uv} &= k (2 + q) \cos f.
\end{aligned} \tag{11}$$
For $k = 0$, $0^+$ retains the $(1, 1)$ scalar restriction ($A_{0+} = 1 + p$, $B_{0+} = 2 g \cos f / r$, $C_{0+} = C_{0,uu}$) and $0^-$ retains the $(2, 2)$ scalar restriction ($A_{0-} = 1$, $B_{0-} = g \cos f / r$, $C_{0-} = C_{0,vv}$).

# Analytic and Lean 4 cutoff for all $|k| \ge 3$ {#sec.cutoff}

To eliminate infinitely many angular momentum sectors uniformly, we integrate the off-diagonal first-derivative cross terms in (9) by parts and complete the square in $u'$.

```{=latex}
\begin{proposition}[Uniform large-$|k| \ge 3$ positivity]\label{prop:cutoff}
```

For every integer $k \ge 3$ and every regular $(u, v)$ in the channel-$k$ form domain (so $u(0) = v(0) = 0$),
$$Q_k[u, v] - \frac{1}{2}\int_0^\infty \left[(1 + p)u^2 + (1 + q)v^2\right] r\,dr \ge \int_0^\infty \frac{1}{r} \begin{pmatrix} u \\ v \end{pmatrix}^{\!T} B(r; k) \begin{pmatrix} u \\ v \end{pmatrix} dr \ge 0, \tag{12}$$
where $B(r; k) = k^2\,\mathrm{diag}(1,\, d_2(r)) + k \begin{pmatrix} 0 & b_1(r) \\ b_1(r) & 0 \end{pmatrix} + B_0(r)$ with $d_2(r) := \frac{1 + p + q}{1 + p} \ge 1$, $b_1(r) := (2 + q)\cos f - r g'$, and symmetric remainder $B_0(r)$ defined in (14). At $k = 3$, C99 interval arithmetic certifies $\lambda_{\min}(B(r; 3)) \ge 1.728597 > 0$ and $4 k^2 d_2(r) - b_1(r)^2 > 0$ for all $r \in [0, \infty)$; consequently, by `CutoffAlgebra.mat2_cutoff_all_nat` in Lean 4.36.0, $H_k \ge \frac{1}{2} M_{\mathrm{dyn}} \ge \frac{1}{2} I > 0$ holds for every integer $|k| \ge 3$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop:cutoff
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof of Proposition 3.* Because $u(0) = v(0) = 0$ for $k \ge 2$ and $g, f$ decay exponentially at infinity, writing $2 u' v + v' u = u' v + (u v)'$ and integrating the diagonal $2 g \cos f \, (u^2)'$, $g \cos f \, (v^2)'$, and off-diagonal $2 k g (u v)'$ terms in (9) by parts eliminates boundary terms and transforms the first-derivative part into
$$\int_0^\infty \left[ r(1 + p) u'^2 + 2 k g u' v + r v'^2 - 2 (g \cos f)' u^2 - (g \cos f)' v^2 - 2 k g' u v \right] dr.$$
Dropping $r v'^2 \ge 0$ and applying `CutoffAlgebra.completing_square_nonneg` with $g^2 = p q$ yields
$$r(1 + p) u'^2 + 2 k g u' v \ge -\frac{k^2 p q}{r (1 + p)} v^2.$$
Combining $-\frac{k^2 p q}{r(1 + p)} v^2$ with $\frac{k^2(1 + q)}{r} v^2$ from $\langle y, r C_k y \rangle$ uses the exact Schur-complement identity verified in `CutoffAlgebra.skyrme_schur_identity` and `skyrme_schur_ge_one`:
$$(1 + q) - \frac{p q}{1 + p} = \frac{1 + p + q}{1 + p} =: d_2(r) \ge 1 \qquad (\forall p, q \ge 0). \tag{13}$$
Subtracting $\frac{1}{2} r \langle y, M_{\mathrm{dyn}} y \rangle = \frac{1}{2r} \langle y, r^2 M_{\mathrm{dyn}} y \rangle$ leaves $\int_0^\infty \frac{1}{r} y^T B(r; k) y\, dr$ with off-diagonal entry $k b_1(r)$, where $b_1(r) = (2 + q)\cos f - r g'$, and diagonal remainder $B_0(r) = \mathrm{diag}(b_{0,11}(r),\, b_{0,22}(r))$ given by
$$\begin{aligned}
b_{0,11}(r) &= (\cos^2 f - r^2 p)(1 + q) + \frac{1}{2} r^2 (\cos f - 1 - p) - 2 r(g \cos f)', \\
b_{0,22}(r) &= \cos^2 f - r^2 q - r^2 p q + \frac{1}{2} r^2 (\cos f - 1 - q) - r(g \cos f)'.
\end{aligned} \tag{14}$$
Here differentiating $g = f' \frac{\sin f}{r}$ gives $r g' = (r f'')\frac{\sin f}{r} + q\cos f - f'\frac{\sin f}{r}$ and $r(g\cos f)' = (r g')\cos f - r^2 p q$, matching `check_B_pointwise` in `code/baby_skyrmion_spectral.h` term by term.

On $[0, 1/4]$ ($64$ subintervals in $s$), $[1/4, 25]$ ($4$ subintervals per Lohner step), and uniformly on $[25, \infty)$ using the exponential tail envelope (including the ODE bound on $|\delta''|$ inside `fpp_env`), C99 certifies $B(r; 3) > 0$ ($\lambda_{\min} \ge 1.728597$) and $4 \cdot 3^2 d_2(r) > b_1(r)^2$ everywhere (`certify_large_k_cutoff`). Note that $k = 2$ cannot serve as the uniform pointwise cutoff because $\lambda_{\min}(B(r; 2))$ dips below zero (to $\approx -0.6746$) as $r \to 0^+$. Applying `CutoffAlgebra.mat2_cutoff_all_nat` in Lean 4.36.0 propagates `Mat2Pos` from $K_* = 3$ to $3 + n$ for every $n \in \mathbb{N}$ (and by parity $v \mapsto -v$ to $k \le -3$), establishing $H_k \ge \frac{1}{2} M_{\mathrm{dyn}} \ge \frac{1}{2} I > 0$ for all $|k| \ge 3$ (and we also confirm $k = 3$ independently via Lohner-QR shooting below). $\square$

# Spectral certification of the five finite channels {#sec.finite}

By Proposition \ref{prop:cutoff}, only the channels $0^+$, $0^-$, $k = 1$, and $k = 2$ remain below the uniform cutoff (with $k = 3$ additionally cross-checked directly by Lohner-QR shooting).

```{=latex}
\begin{proposition}[Sturm, Riccati, and Schur-complement spectral counts for $0^\pm$ and $k = 1, 2, 3$]\label{prop:finite}
```

For both the unweighted $L^2$ Hessian ($W = I$) and the dynamical pencil ($W = M_{\mathrm{dyn}}$), let $N_E$ denote the number of eigenvalues strictly below $E$:

1. **Scalar channels $0^+$ and $0^-$:** $N_{1/2}(0^+, L^2) = N_{1/2}(0^+, \mathrm{dyn}) = 0$; $N_{-0.01}(0^-, L^2) = 0$, $N_{1/2}(0^-, L^2) = N_{1/2}(0^-, \mathrm{dyn}) = 1$, so $0^-$ has Morse index $0$, kernel dimension $1$ (spanned by $\sin f$), and $0$ eigenvalues in $(0, 1/2)$.
2. **Coupled channels $k = 2, 3$:** at $E = 1/2$, the dynamical Dirichlet-to-Neumann matrix $W(25) + D_{\mathrm{ext}}^-(25)$ is strictly positive definite with $\lambda_{\min} \ge 1.998704$ ($k = 2$) and $\lambda_{\min} \ge 3.967139$ ($k = 3$), proving $N_{1/2}(k, \mathrm{dyn}) = N_{1/2}(k, L^2) = 0$ for $k = 2, 3$.
3. **Coupled channel $k = 1$:** using a two-segment Schur-complement matrix $S_1(E)$ at $R_{\mathrm{split}} = 1.5$ and $R_{\mathrm{ext}} = 25$:
   - for $W = I$ ($L^2$), $n_{\mathrm{neg}}(-10^{-4}) = 0$, $n_{\mathrm{neg}}(+10^{-4}) = 1$, and $n_{\mathrm{neg}}(1/2) = 1$, proving Morse index $0$, radial nullity $1$ (2D translation doublet), and $0$ bound states in $(0, 1/2)$;
   - for $W = M_{\mathrm{dyn}}$, $n_{\mathrm{neg}}(-10^{-4}) = 0$, $n_{\mathrm{neg}}(+10^{-4}) = 1$, $n_{\mathrm{neg}}(E_-) = 1$ at $E_- \approx 0.49934625$ (`0x1.ff549f94855dap-2`, lower DtN bound $D_{\mathrm{ext}}^-$), $n_{\mathrm{neg}}(E_+) = 2$ at $E_+ \approx 0.49934635$ (`0x1.ff54a64a82045p-2`, upper DtN bound $D_{\mathrm{ext}}^+$), and $n_{\mathrm{neg}}(1/2) = 2$ (lower DtN bound $D_{\mathrm{ext}}^-$), proving a unique simple radial eigenvalue (2D dipole doublet) $\omega_{1,1}^2 \in [E_-, E_+] \subset [0.49934624, 0.49934636]$ and no other eigenvalues below $1/2$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop:finite
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof of Proposition 4.* At the spectral origin chart $r \in [0, 1/16]$ ($s = r^2 \in [0, 1/256]$, distinct from the background origin chart $r_0 = 1/4$), the scalar channels ($0^+, 0^-$) have regular Hamiltonian variables $q(r) = u(r) = r \phi(s)$ ($\phi(0) = 1$) and $p(r) = r(A u' + B u)$, so $r u'(r)/u(r) = (p(r)/u(r) - r B(r))/A(r)$ and $\phi(s)$ solves the singularity-free TM10 contraction `scalar_origin_tm` on $s \in [0, 1/256]$. Order-$10$ scalar Lohner-QR integration on $[1/16, 25]$ counts sign changes of $u(r)$ adaptively (requiring $u(25) \ne 0$). By singular Sturm-Liouville exhaustion [Wei87] (keeping the regular left solution $u_E$, imposing Dirichlet conditions at $R_n \to \infty$, and noting that $C_c^\infty((0, \infty))$ is dense in the scalar form core), $N_E$ equals the number of zeros of $u_E$ on $(0, \infty)$ whenever the tail barrier excludes zeros on $[25, \infty)$. At $R_{\mathrm{ext}} = 25$, $z(r) := p(r)/u(r)$ solves $r z'(r) = r^2(C(r) - E W(r)) - (z(r) - r B(r))^2/A(r)$. At $E = 1/2$, $r^2(C(r) - \frac{1}{2}W(r)) \ge \beta_{\mathrm{lo}} > 0$ globally on $[25, \infty)$ (`beta_lo > (0.99 + B_max)^2`); hence whenever $z \in [-0.99, 0]$ we have $z'(r) > 0$, keeping $z(r) > -0.99$ (`z(25) > -0.99`) and excluding zeros on $[25, \infty)$. For $E = -0.01 < 1/2$ in $0^-$, `bessel_k1_over_k0` encloses the order-$1$ Bessel barrier $z_*(r) := -\bigl(1 + \kappa_c r K_0(\kappa_c r)/K_1(\kappa_c r)\bigr)$ (solving $r z_*' = 1 + \kappa_c^2 r^2 - z_*^2$ since $(r u)'$ for $u = K_1(\kappa_c r)$ satisfies $(r u')' = (1/r + \kappa_c^2 r)u$ [DL25, 10.29/10.31/10.40(ii)], with ascending and Hankel series split safely on $z_c \in [8.0, 8.5]$). Since $r^2 C_{0-}(r) = \cos^2 f - \dots = 1 - \sin^2 f - \dots$, the angular $1$ cancels between $r^2 C_{0-}$ and $1 + \kappa_c^2 r^2$; moreover, because $0 < K_0 < K_1$ gives $|z_*(r)| \le 1 + \kappa_c r$ and the logarithmic derivative of $(1 + \kappa_c r)e^{-2m(r-25)}$ is $\frac{\kappa_c}{1 + \kappa_c r} - 2m < \frac{1}{r} - 2m < 0$ on $[25, \infty)$ for any $\kappa_c > 0$ (since $2m \cdot 25 > 1$), $(1 + \kappa_c r)e^{-2m(r-25)}$ decreases strictly on $[25, \infty)$, so the C99 slack test with $1 + \kappa_c R_{\mathrm{ext}}$ ensures $r(z' - z_*') > 0$ at any crossing $z = z_*$ across all of $[25, \infty)$ and keeps $z(r) > z_*(r) > -\infty$ on $[25, \infty)$ whenever $z(25) > z_*(25)$. Together with `SpectralAssembly.zero_mode_isolation` and the exact $0^-$ zero mode $\sin f$ from Proposition \ref{prop:hessian}, this yields all counts for $0^\pm$ and defines the certified Riccati ratios $R_{0\pm}^{\cdot} := R u'(25)/u(25)$ in Table 1.

For the coupled channels $k = 1, 2, 3$, the $4 \times 4$ first-order Hamiltonian system $r dy/dr = M(s) y$ in $y = (u, v, p_u, p_v)^T$ with $p = r(A \eta' + B_{\mathrm{mix}} \eta)$ has indicial matrix $M_0 = M(0)$ with eigenvalues $\{k+1, k-1, -(k-1), -(k+1)\}$. The negative exponents $-(k \pm 1)$ fail $H^1$ integrability ($\int_0 r^{-2k}\,r\,dr = \infty$), and at $k = 1$ the repeated exponent $0$ gives a pure $\ln r$ solution with divergent gradient energy $\int_0 |\ln' r|^2 r\,dr = \infty$, while for $k = 2, 3$ the $2$-step Frobenius resonance ($k + 1 - (k - 1) = 2$) vanishes identically so no $r^{k-1}\ln r$ branch occurs, leaving a unique $2$-dimensional regular Friedrichs Lagrangian subspace spanned by smooth analytic columns. Explicitly, writing $t = c_*^2$, $b = c_* u_s(0)$, $e = (1, 1)^T$, and $l = (1, -1)$, expanding (10)-(11) to $O(s)$ ($p = t + (2b - t^2/3)s$, $q = t + 6bs$, $g = -t + (t^2/6 - 4b)s$, $\cos f = -1 + ts/2$) and setting $D = rB_k$, $V = r^2(C_k - EW)$, $U = A^{-1}((t-1)(1-k)e - De)$, and $Z = Ve + D^T U$ for the blocks of $M(s)v_0$ yields $6(t+1)\,l U_s(0) = 12b(k-1)(1-2t) + (k-4)t^3 + (k+2)t^2$ and $l Z_s(0) = (t-1)(k+1)\,l U_s(0)$ (independent of $E$ since $W(0) = w I$ is scalar, with $w = 1$ for unweighted $L^2$ and $w = 1 + t$ for $M_{\mathrm{dyn}}$). Because row $0$ of $P(c_*)^{-1}$ in `coupled_origin_tm` is proportional to $(-(t-1)(k+1)l,\, l)$, the resonant compatibility identity $(P^{-1} M_1(0) v_0)_0 = 0$ holds identically for all $k$ and both weights. Solving $2s W' + 2\mu W = F$ via the averaging Volterra operator $W(s) = \frac{1}{2} s^{-\mu}\int_0^s t^{\mu-1} F(t)\,dt$ gives sup-norm bound at most $1/(2\mu)$ for $\mu > 0$, while the integrated resonant row after cancellation has integral norm at most $s_{\max}/2$; updating row $2$ before solving row $1$ at $k = 1$ matches the lower-triangular polynomial recurrence and scalar remainder inclusion in `coupled_origin_tm` (under this triangular substitution, differences between iterates are bounded by a constant multiple of $\int_0^s$ of the previous difference since the remaining unknown terms carry a factor of $s$, giving factorial convergence from within the invariant remainder box) and encloses the exact two regular columns $(Q_0, P_0)$ on $r \in [0, 1/16]$ ($s \in [0, 1/256]$) with $\det Q_0(r)/r^{2k} > 0$. On $[1/16, 25]$, $4 \times 4$ Lohner-QR propagation verifies $\det Q(r) \ne 0$ on every step: on $(0, 25]$ for $k = 2, 3$, and separately on $(0, R_{\mathrm{split}}]$ and $(R_{\mathrm{split}}, 25]$ at $R_{\mathrm{split}} = 1.5$ for $k = 1$ (avoiding the unsplit conjugate point near $r \approx 2.1$ in $(W = I, E = 1/2)$ and $(W = M_{\mathrm{dyn}}, E \approx 1/2)$). Whenever $\det Q(r) \ne 0$ on $(a, b]$, substituting $z(r) = Q(r)\xi(r)$ on compact cores $[a+\epsilon, b]$ and using $Q^T P = P^T Q$ yields the Jacobi identity with boundary term $[z^T P Q^{-1} z]_{a+\epsilon}^b$; this boundary term vanishes on Dirichlet cores, vanishes as $a+\epsilon \to R_{\mathrm{split}}^+$ because $Q_A$ vanishes linearly while $|z(R_{\mathrm{split}}+h)|^2/h \to 0$ for zero Dirichlet trace by Cauchy-Schwarz, and vanishes at $r \to 0^+$ by logarithmic cutoff density and form closure (with regular $k = 1$ $H^1$ elements permitting a nonzero constant component with vanishing leading momentum, requiring no general $2$D point trace). Passing $\epsilon \to 0^+$ gives $Q_{(a,b)}[z] = \int_a^b r \langle \xi', (Q^T A Q)\xi'\rangle\,dr > 0$ (zero energy forces constant $\xi$, hence $z = 0$ by the right Dirichlet trace), so each segment has zero Dirichlet Morse index and minimizes uniquely at the boundary-interpolated solution.

On $[R_{\mathrm{split}}, R_{\mathrm{ext}}]$, any solution with traces $y_1 = y(R_{\mathrm{split}})$ and $y_2 = y(R_{\mathrm{ext}})$ writes $y = Q_B y_1 + Q_A c$ with $c = Q_A^{-1}(y_2 - Q_B y_1)$, where $(Q_A, P_A)$ and $(Q_B, P_B)$ satisfy $Q_A(R_{\mathrm{split}}) = 0$, $P_A(R_{\mathrm{split}}) = I$, $Q_B(R_{\mathrm{split}}) = I$, $P_B(R_{\mathrm{split}}) = 0$. The conserved symplectic Wronskian gives $Q_A^T P_B - P_A^T Q_B = -I$ and $P_A^T Q_A = Q_A^T P_A$, so integrating by parts yields $Q_{[R_{\mathrm{split}}, R_{\mathrm{ext}}]}[y] = y_1^T (Q_A^{-1} Q_B) y_1 - 2 y_1^T Q_A^{-1} y_2 + y_2^T (P_A Q_A^{-1}) y_2$. Adding $y_1^T W_0 y_1$ from $[0, R_{\mathrm{split}}]$ and exterior DtN bounds $y_2^T D_{\mathrm{ext}}^\pm(25) y_2$ from $[25, \infty)$ forms the $4 \times 4$ symmetric Schur matrix $S_1^\pm(E)$ with $(1,1)$ block $W_0 + Q_A^{-1} Q_B$, $(1,2)$ block $-Q_A^{-1}$, and $(2,2)$ block $P_A Q_A^{-1} + D_{\mathrm{ext}}^\pm(25)$; because the interior Dirichlet blocks are strictly positive, the Morse index theorem equates $N_E(k = 1)$ with the number of negative eigenvalues of the exact exterior Schur matrix, giving $n_{\mathrm{neg}}(S_1^+(E)) \le N_E(k = 1) \le n_{\mathrm{neg}}(S_1^-(E))$.

To enclose $D_{\mathrm{ext}}(25)$ in orthonormal sum/difference coordinates $w_\pm = (u \pm v)/\sqrt{2}$ (which preserve $|u|^2+|v|^2 = |w_+|^2+|w_-|^2$ and split the free exterior matrix into decoupled radial Bessel orders $\nu_+ = k + 1$ and $\nu_- = k - 1$ with DtN eigenvalues $d_- = z K_1/K_0$ ($\nu=0$) and $d_+ = 2 + z^2(K_1/K_0)/(z + 2 K_1/K_0)$ ($\nu=2$) at $z = 25\sqrt{1/2 - E}$), note that in (9)-(10) with measure $dr$ the cross term is $2\langle y', (r B_k) y\rangle$ with $\|r B_k(r)\|_{\mathrm{op}} \le \|r B_k(r)\|_F \le \sqrt{5 + 5 k^2} F'_0 S_0 e^{-2m(r-25)} =: B_{\mathrm{op}} e^{-2m(r-25)}$ (`coupled_ext_dtn`). For the lower bound $D_{\mathrm{ext}}^-$, Cauchy-Schwarz absorbs $|2\langle y', (r B_k) y\rangle| \le \varepsilon_A r |y'|^2 + \frac{B_{\mathrm{op}}^2}{\varepsilon_A r} e^{-4m(r-25)}|y|^2$ and uses $A \ge I$ together with the $\Delta V_{r^2}$ perturbation envelope (including $r^2 p q = \sin^2 f \cdot q \le F_0^2 F_0'^2$). For the upper bound $D_{\mathrm{ext}}^+$ ($E < 1/2$), testing with the exact free Bessel minimizers $w_\pm(r) = w_\pm(25) K_{\nu_\pm}(\kappa r)/K_{\nu_\pm}(\kappa R)$ (where $K_\nu(\kappa r)/K_\nu(\kappa R) \le 1$) and using $2|y'||y| \le \frac{r}{R}|y'|^2 + \frac{R}{r}|y|^2 \le \frac{r}{R}(|y'|^2 + |y|^2)$ for $r \ge R$ so $|2\langle y', (r B_k) y\rangle| \le \frac{B_{\mathrm{op}}}{R} e^{-2m(r-25)} r(|y'|^2 + |y|^2)$, together with $\int_{25}^\infty r e^{-2m(r-25)}\,dr = \frac{25}{2m} + \frac{1}{4m^2} < 19$, bounds $D_{\mathrm{ext}} \le D_{\mathrm{ext}}^+$. At the threshold $E = 1/2$, defining $D_{\mathrm{ext}}(1/2) := \lim_{E \to (1/2)^-} D_{\mathrm{ext}}(E)$ (equivalently the infimum of the exterior quadratic form at $E = 1/2$ over $H^1$ traces), the $\nu_- = 0$ mode for $k = 1$ obeys the critical 2D Hardy identity in $t = \ln(r/25)$, $h(t) = L + t$ ($L = 1000$):
$$\int_0^\infty |\dot{w}_-|^2\,dt - \int_0^\infty \frac{|w_-|^2}{4 h(t)^2}\,dt = \int_0^\infty \left|\dot{w}_- - \frac{w_-}{2 h(t)}\right|^2 dt - \frac{|w_-(0)|^2}{2L} \ge -\frac{|w_-(0)|^2}{2L}.$$
Since $m R_{\mathrm{ext}} > 2$ and $L \ge 1$, both $h(t)^2 e^{-2m(r-25)}$ and $r^2 h(t)^2 e^{-2m(r-25)}$ decrease strictly on $[25, \infty)$, so $4 L^2 \Delta V_{r^2} < 1 - \varepsilon_A$ proves nonnegativity of the Hardy bulk form while retaining the negative trace allowance $d_- = -(1 - \varepsilon_A)/(2L) \approx -0.0005$ in $D_{\mathrm{ext}}^-(25)$ (and $d_\pm = \sqrt{(1 - \varepsilon_A)\beta_\pm}$ for the $\nu \ge 1$ modes). Certifying the inertia of $M_k^{\mathrm{dyn}} := W(25) + D_{\mathrm{ext}}^-(25)$ ($k = 2, 3$) and of $S_1^\pm(E)$ via Jacobi-congruence Gershgorin disks (`certify_sym4_inertia`, reporting $\mu_{\min}(S_1)$ as the selected magnitude-enclosing disk of $V^T S_1 V$ closest to zero to certify nonsingularity) yields the exact spectral comparison chains:
$$1 \le N_0 + 1 \le N_{+10^{-4}} \le N_{E_-} \le n_{\mathrm{neg}}(S_1^-(E_-)) = 1,$$
$$2 = n_{\mathrm{neg}}(S_1^+(E_+)) \le N_{E_+} \le N_{1/2} \le n_{\mathrm{neg}}(S_1^-(1/2)) = 2,$$
together with $n_{\mathrm{neg}}(S_1^-(-10^{-4})) = 0$ (Morse index $0$). Because $M_{\mathrm{dyn}} \ge I$ implies $Q_k[y] - E\|y\|_{L^2}^2 \ge Q_k[y] - E\|y\|_{M_{\mathrm{dyn}}}^2$ for $E > 0$, $N_{1/2}(k, \mathrm{dyn}) = 0$ forces $N_{1/2}(k, L^2) = 0$ for $k = 2, 3$. Finally, applying `SpectralAssembly.baby_skyrmion_complete_spectrum` in Lean 4.36.0 completes the proof of Theorem \ref{thm:main}. $\square$

Figure 2 illustrates the shallow $k = 1$ dynamical dipole mode and the complete all-channel discrete spectrum across $k \in \mathbb{Z}$.

![Numerical k = 1 dipole doublet profile and complete all-channel discrete spectrum. Panel (a) plots a 25-digit RK4/Bessel numerical illustration of the k = 1 dynamical bound mode (u_11, v_11) with decay length kappa^-1 approx 39.11, contrasting naive Dirichlet truncation at R = 30 with the DtN matching radius R_ext = 25 used to certify the eigenvalue bracket. Panel (b) summarizes all eigenvalues across 0+, 0-, k = 1, 2, |k| >= 3 below threshold 1/2.](figures/fig2_k1_dipole_and_spectrum.pdf){width=96%}

<!-- audio-description
Two-panel figure. Panel (a) plots a numerical RK4/Bessel illustration of the radial components u_11(r) and v_11(r) of the k = 1 dynamical dipole bound state on [0, 62], showing its slow exponential tail with decay length 1/kappa approx 39.11 extending past both the DtN matching radius R_ext = 25 and the dashed cutoff R = 30 where naive Dirichlet truncation fails. Panel (b) displays the complete discrete spectrum across angular channels 0+, 0-, k = 1, k = 2, and |k| >= 3 below the continuum threshold 1/2: unweighted L^2 has only the zero-mode kernel (0- rotation and k = 1 translation), while the dynamical Skyrme pencil adds a single shallow k = 1 dipole doublet with eigenvalue enclosed in [0.49934624, 0.49934636].
-->

Table 1 lists the outward-rounded decimal enclosures of all $22$ certified quantities (where $\lambda_{\min,\mathrm{lb}}(B(\cdot; 3))$ denotes the certified lower bound `min_k3_lb`, $R_{0\pm}^{\cdot}$ is the scalar Riccati ratio $R u'(25)/u(25)$, $M_k^{\mathrm{dyn}} := W(25) + D_{\mathrm{ext}}^-(25)$, and $\mu_{\min}(S_1)$ is the magnitude-enclosing Gershgorin disk of the Jacobi-congruent matrix $V^T S_1 V$ closest to zero rather than a signed least eigenvalue of $S_1$), and Table 2 records their exact IEEE-754 binary64 hexadecimal (`%a`) bounds from `results/cert_O2.txt` (which also archives the certified $2 \times 2$ matching Jacobian $J(X)$ and preconditioner $Y$).

```{=latex}
\begingroup\small
```

| Quantity | Certified outward decimal interval |
|:------------------------|:----------------------------------------------------------------------|
| $c_*$ | $[1.4144982636104603,\, 1.4144982636132329]$ |
| $c_\infty$ | $[3.6620365882533723,\, 3.6620365971038083]$ |
| $\|I - Y J(X)\|_\infty$ | $[0.013827767857447992,\, 0.013827767857447993]$ |
| $\lambda_{\min,\mathrm{lb}}(B(\cdot; 3))$ | $[1.7285979564467037,\, 1.7285979564467038]$ |
| $R_{0+}^{L^2}$ | $[0.97553101221881477,\, 0.98474185173202434]$ |
| $R_{0+}^{\mathrm{dyn}}$ | $[0.96368520315971673,\, 0.97342438410619104]$ |
| $R_{0-}^{(-0.01)}$ | $[15.913416111928086,\, 18.972675819451411]$ |
| $R_{0-}^{L^2}$ | $[1.00009898622808,\, 1.0396924927867049]$ |
| $R_{0-}^{\mathrm{dyn}}$ | $[0.98934682537317752,\, 1.0300540680669422]$ |
| $\lambda_{\min}(M_{2}^{\mathrm{dyn}})$ | $[1.9987040863609144,\, 2.0036485461062723]$ |
| $\lambda_{\min}(M_{3}^{\mathrm{dyn}})$ | $[3.9671396226676223,\, 4.0333373859350639]$ |
| $\mu_{\min}(S_1^{L^2}(-10^{-4}))$ | $[0.0003077264046973657,\, 0.00030814175143182519]$ |
| $\mu_{\min}(S_1^{L^2}(+10^{-4}))$ | $[0.00030774896220410973,\, 0.00030816434450513676]$ |
| $\mu_{\min}(S_1^{L^2}(1/2))$ | $[0.15414096590766951,\, 0.15414260310815723]$ |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(-10^{-4}))$ | $[0.00059074907045562874,\, 0.00059116439435621797]$ |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(+10^{-4}))$ | $[0.00059083980682265405,\, 0.00059125521421261906]$ |
| $E_-$ | $[0.49934624999999999,\, 0.49934625]$ |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(E_-))$ | $[5.8400022216261889\mathrm{e}{-06},\, 7.8684693599200604\mathrm{e}{-06}]$ |
| $E_+$ | $[0.49934634999999999,\, 0.49934635]$ |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(E_+))$ | $[3.8377998772957502\mathrm{e}{-06},\, 5.8662973840967514\mathrm{e}{-06}]$ |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(1/2))$ | $[0.27625756797868322,\, 0.27626008364121924]$ |
| $1/2 - E_+$ | $[0.00065365000000000561,\, 0.00065365000000000562]$ |

: Outward-rounded decimal intervals certified in `results/cert_O2.txt` (here $\lambda_{\min}(B(\cdot;3))$ denotes the certified lower bound `min_k3_lb`, and $\mu_{\min}(S_1)$ denotes the selected magnitude-enclosing Gershgorin disk of $V^T S_1 V$ closest to zero).

```{=latex}
\endgroup
```

To ensure lossless machine-level reproducibility, Table 2 archives the exact IEEE-754 binary64 hexadecimal endpoints corresponding to each row of Table 1.

```{=latex}
\begingroup\small
```

| Quantity | Lower hex bound (`%a`) | Upper hex bound (`%a`) |
|:--|:--|:--|
| $c_*$ | `0x1.6a1c8ee674a9bp+0` | `0x1.6a1c8ee677b61p+0` |
| $c_\infty$ | `0x1.d4bd9d6ba6de1p+1` | `0x1.d4bd9d7ea8723p+1` |
| $\|I - Y J(X)\|_\infty$ | `0x1.c51bb95cb9c4p-7` | `0x1.c51bb95cb9c4p-7` |
| $\lambda_{\min,\mathrm{lb}}(B(\cdot; 3))$ | `0x1.ba85654adefb8p+0` | `0x1.ba85654adefb8p+0` |
| $R_{0+}^{L^2}$ | `0x1.f378cd036d5b2p-1` | `0x1.f8301580620fap-1` |
| $R_{0+}^{\mathrm{dyn}}$ | `0x1.ed68259e6b922p-1` | `0x1.f264ae4dbae59p-1` |
| $R_{0-}^{(-0.01)}$ | `0x1.fd3ab46d0bdcp+3` | `0x1.2f9014852276p+4` |
| $R_{0-}^{L^2}$ | `0x1.00067cb69cc38p+0` | `0x1.0a2949866a65ap+0` |
| $R_{0-}^{\mathrm{dyn}}$ | `0x1.fa8baac6c2293p-1` | `0x1.07b19f977593p+0` |
| $\lambda_{\min}(M_{2}^{\mathrm{dyn}})$ | `0x1.ffab122d4d3b6p+0` | `0x1.00778e391a296p+1` |
| $\lambda_{\min}(M_{3}^{\mathrm{dyn}})$ | `0x1.fbcb3b2d02f8dp+1` | `0x1.0222332194d09p+2` |
| $\mu_{\min}(S_1^{L^2}(-10^{-4}))$ | `0x1.42acad82371e6p-12` | `0x1.431c2beb3da8fp-12` |
| $\mu_{\min}(S_1^{L^2}(+10^{-4}))$ | `0x1.42b2bba61215ep-12` | `0x1.43223c80ca35p-12` |
| $\mu_{\min}(S_1^{L^2}(1/2))$ | `0x1.3bae423c60da6p-3` | `0x1.3baf1dfa28a39p-3` |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(-10^{-4}))$ | `0x1.35b8ff8082b7ep-11` | `0x1.35f0bdec2caf2p-11` |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(+10^{-4}))$ | `0x1.35c52d2e09149p-11` | `0x1.35fcee7814683p-11` |
| $E_-$ | `0x1.ff549f94855dap-2` | `0x1.ff549f94855dap-2` |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(E_-))$ | `0x1.87ea79654a261p-18` | `0x1.0805a31ba9fd2p-17` |
| $E_+$ | `0x1.ff54a64a82045p-2` | `0x1.ff54a64a82045p-2` |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(E_+))$ | `0x1.018ce65c53f28p-18` | `0x1.89ae38be44026p-18` |
| $\mu_{\min}(S_1^{\mathrm{dyn}}(1/2))$ | `0x1.1ae3438ef6b95p-2` | `0x1.1ae3ec61b7904p-2` |
| $1/2 - E_+$ | `0x1.56b36afbf76p-11` | `0x1.56b36afbf76p-11` |

: Lossless IEEE-754 binary64 hexadecimal (`%a`) certificates from `results/cert_O2.txt`.

```{=latex}
\endgroup
```

Every numerical interval in Tables 1 and 2 is produced and cross-checked by the layered verification pipeline detailed below.

# Verification architecture and Lean 4 formalization {#sec.verification}

## Zero-`libm` C99 certifier, parity, and sabotage controls {#sec.c99}

The standalone C99 certifier (`code/cert_baby_skyrmion.c`, `code/baby_skyrmion_common.h`, `code/baby_skyrmion_spectral.h`, `code/baby_skyrmion_coupled.h`) compiles strictly under `gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror` with `-fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno -fno-trapping-math`, zero `<math.h>` or `libm` calls, IEEE-754 binary64 SSE/MXCSR upward rounding (`stmxcsr`/`ldmxcsr` with explicit runtime check `FTZ = 0, DAZ = 0` in `set_round_up()` so IEEE subnormals remain intact), software interval elementary functions, and integer-bignum outward decimal formatting (`bs_format_outward_dec`) paired with lossless `%a` hex printing [Moo66, Kra69, Loh87, Tuc11].

Four independent checks verify the numerical pipeline:

1. **Binary audit and 3-way multi-compiler parity (`results/binary_audit.txt`, `results/parity_summary.txt`):** `objdump -d`, `readelf -d`, `ldd`, and `nm -u` confirm `FMA=0`, `hwsqrt=0`, `x87=0`, `libm_elf=0`, `libm_ldd=0`, and `bad_math_sym=0` on `-O0` and `-O2` (with `FMA=0/hwsqrt=0/x87=0/libm_elf=0` and runtime `libm_ldd=1` from the ASan runtime on UBSan+ASan). Across both GCC 13.3.0 and GCC 15.2.0, `-O0 == -O2 == UBSan+ASan` match byte-for-byte on both `--cert` (SHA-256 `97ec0c...4fe8c`) and `--sabotage` (SHA-256 `79e39a...085a0`).
2. **Paired single-target sabotage suite (`results/sabotage_O2.txt`, `code/check_sabotage.py`):** Verified against a passing control, all $8$ single-target perturbations fail with matched side parameters (`mask=0xff`): `[S1]` $c_*$ perturbation, `[S2]` $c_\infty$ perturbation, `[S3]` $k=2$ cutoff, `[S4]` wrong $0^+$ zero count, `[S5]` wrong $0^-$ zero count, `[S6]` $E_-$ claiming $n_{\mathrm{neg}} = 2$, `[S7]` $E_+$ claiming $n_{\mathrm{neg}} = 1$, and `[S8]` $k=1$ $L^2$ claiming $n_{\mathrm{neg}} = 2$.
3. **Outward-decimal containment (`code/check_outward_decimals.py --self-test`):** Exact `Fraction`/`Decimal` arithmetic verifies $0$ inward endpoints across all $66$ certificate rows and all manuscript/README intervals.
4. **Independent `mpmath` cross-check (`code/mpmath_crosscheck.py`):** Using $50$-digit working precision for profile shooting and sampled symmetry-mode residuals and $30$-digit working precision for quadrature and RK4-Richardson spectral diagnostics (working-precision settings, not guaranteed correct digits), confirms the profile parameters, virial equipartition ($|E_4 - E_0|/E_0 = 5.27 \times 10^{-20}$), topological charge $B = 1 - 2.4 \times 10^{-21}$, zero-mode residuals $< 5 \times 10^{-50}$, naive $R = 30$ Dirichlet cutoff failure ($E_{\mathrm{dir},2}(30) = 0.50138243 > 1/2$), and dipole mode inside $(E_-, E_+)$:
   $$\begin{aligned}
   c_* &= 1.4144982636118467826757464029203342, \\
   c_\infty &= 3.6620365926374380076534686828456733, \\
   E_2/(4\pi) &= 1.120368940341883467, \\
   E_4/(4\pi) &\approx E_0/(4\pi) \approx 0.514909508592453149, \\
   \omega_{1,1}^2 &= 0.499346308540118154 \in (E_-, E_+).
   \end{aligned}$$

Together, these four checks establish the numerical foundation on which the formal algebraic lift in Lean 4 rests.

## Lean 4.36.0 kernel and trust boundary {#sec.lean}

The standalone zero-Mathlib Lean 4.36.0 project (`lean/`) builds cleanly via `lake build`, passes `lake env leanchecker BabySkyrmionSpectrum` with exit $0$, and passes `AxiomsCheck.lean` across all $10$ audited declarations (`0 sorry`, `0 native_decide`, $0$ custom axioms, depending only on `{propext, Classical.choice, Quot.sound}`):

```text
BabySkyrmionSpectrum.skyrme_schur_identity
BabySkyrmionSpectrum.skyrme_schur_ge_one
BabySkyrmionSpectrum.completing_square_nonneg
BabySkyrmionSpectrum.mat2_add_pos_psd
BabySkyrmionSpectrum.mat2_cutoff_step
BabySkyrmionSpectrum.mat2_cutoff_all_nat
BabySkyrmionSpectrum.zero_mode_isolation
BabySkyrmionSpectrum.simple_bound_state_isolation
BabySkyrmionSpectrum.baby_skyrmion_complete_spectrum
BabySkyrmionSpectrum.concrete_rat_consistency_witness
```

Figure 3 summarizes the concordance between the C99 intervals and the `mpmath` diagnostics, alongside the three verification layers.

![Multi-verifier concordance and Lean 4.36.0 verification summary. Panel (a) shows the mpmath values (orange diamonds; 50-digit working precision for c_* and c_inf, 30-digit working precision for omega_11^2) inside the normalized [-1, +1] C99 enclosures for c_*, c_inf, and omega_11^2 in [E_-, E_+]. Panel (b) summarizes the zero-libm C99 binary audit, 8/8 paired sabotage rejections, 50/30-digit working-precision mpmath cross-check, and zero-sorry Lean 4.36.0 kernel.](figures/fig3_verification_architecture.pdf){width=96%}

<!-- audio-description
Two-panel verification summary figure. Panel (a) displays the normalized [-1, +1] C99 interval brackets for c_*, c_inf, and the dipole eigenvalue omega_11^2 in [E_-, E_+], with orange diamonds marking the independent mpmath values (50-digit working precision for profile shooting, 30-digit working precision for the dipole eigenvalue diagnostic) strictly inside each interval. Panel (b) summarizes the three-layer architecture linking zero-libm C99 interval arithmetic (with 8/8 sabotage controls), 50/30-digit working-precision mpmath corroboration (working-precision settings, not guaranteed correct digits; sampled residuals run at 50-digit working precision while quadrature and spectral checks run at 30-digit working precision), and the zero-sorry Lean 4.36.0 algebraic kernel verified by leanchecker.
-->

Within this layered verification architecture, Lean 4 formalizes the ordered-field and exact rational foundation (`OrderedField.lean`), the Schur-complement and completing-the-square cutoff reduction for all $|k| \ge 3$ (`CutoffAlgebra.lean`), and the conditional counting assembly (`SpectralAssembly.lean`, whose `concreteRatWitness` instantiates the outward rational endpoints $E_{\mathrm{lo}} = 1560457/3125000 = 0.49934624$ and $E_{\mathrm{hi}} = 12483659/25000000 = 0.49934636$); the zero-`libm` C99 certifier verifies all finite-domain Taylor models, Krawczyk matching, Lohner-QR integrations, Riccati/Bessel DtN and Hardy barriers, and matrix inertia; `mpmath_crosscheck.py` provides $50$-digit numerical corroboration; and the analytic continuum bridges (Section \ref{sec.background-proof} through Section \ref{sec.finite}) are proved in prose and inventoried in `PROVENANCE.md`.

# Scope and consequences {#sec.scope}

Theorem \ref{thm:main} settles the complete all-channel ($k \in \mathbb{Z}$) linear spectrum below threshold $m^2 = 1/2$ for the canonical charge-$1$ hedgehog baby Skyrmion at $\alpha = 1$, $\gamma = 1$, certifying Morse index $0$, exact $3$-dimensional kernel, absence of unweighted $L^2$ bound states in $(0, 1/2)$, and the unique shallow $k = 1$ dynamical dipole doublet in $[0.49934624, 0.49934636]$.

Two boundaries delimit the theorem. First, the quantitative enclosures are certified strictly at $\alpha = 1, \gamma = 1$, $B = 1$; higher-charge baby Skyrmions ($B \ge 2$), other couplings $(\alpha, \gamma)$ (which shift the continuum threshold and internal bound-state counts [PSZ95b, WH00, PW04]), and alternative potentials (such as the "new" baby Skyrme potential $1 - \phi_3^2$ [PW04]) lie outside this certificate. Second, the result establishes linear spectral stability and exact bound-state classification below threshold; embedded threshold resonances and nonlinear orbital or asymptotic stability (including radiative damping of the dipole mode) lie outside the scope of this linear theorem.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/baby-skyrmion-complete-all-channel-spectrum (DOI: 10.5281/zenodo.25774932). Running `./verify.sh` builds `-O0`, `-O2`, and UBSan+ASan certifiers, verifies zero FMA/hwsqrt/x87/`libm`, confirms 3-way parity on `--cert` and `--sabotage` (8/8 paired rejections), checks outward decimals (`--self-test`) and $50$-digit `mpmath`, runs Lean 4.36.0 (`lake build`, `leanchecker`, and `AxiomsCheck.lean`), and verifies `results/SHA256SUMS`.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[DL25]** NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov/, Release 1.2, Chapters 10.29, 10.31, and 10.40(ii) (modified Bessel functions, ascending series, and Hankel asymptotic expansions for real positive arguments).
- **[Gre20]** C. Greco, *Existence criteria for baby skyrmions for a wide range of potentials*, J. Math. Anal. Appl. **487** (2020), no. 2, 124039, doi:10.1016/j.jmaa.2020.124039.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, Classics in Mathematics, Springer, Berlin, 1995.
- **[Kra69]** R. Krawczyk, *Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken*, Computing **4** (1969), 187-201.
- **[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in *Computerarithmetic: Scientific Computation and Programming Languages* (E. Kaucher, U. Kulisch, C. Ullrich, eds.), Teubner, Stuttgart, 1987, pp. 255-286.
- **[MS04]** N. Manton, P. Sutcliffe, *Topological Solitons*, Cambridge University Press, Cambridge, 2004.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[PMKTZ94]** B. M. A. G. Piette, H. J. W. Muller-Kirsten, D. H. Tchrakian, W. J. Zakrzewski, *A modified Mottola-Wipf model with sphaleron and instanton fields*, Phys. Lett. B **320** (1994), 294-298, doi:10.1016/0370-2693(94)90659-9.
- **[PSZ95a]** B. M. A. G. Piette, B. J. Schroers, W. J. Zakrzewski, *Multisolitons in a two-dimensional Skyrme model*, Z. Phys. C **65** (1995), 165-174, arXiv:hep-th/9406160.
- **[PSZ95b]** B. M. A. G. Piette, B. J. Schroers, W. J. Zakrzewski, *Dynamics of baby Skyrmions*, Nucl. Phys. B **439** (1995), 205-235, arXiv:hep-ph/9410256.
- **[PW04]** B. M. A. G. Piette, R. S. Ward, *Planar Skyrmions: vibrational modes and dynamics*, Physica D **201** (2005), 45-55, doi:10.1016/j.physd.2004.12.001, arXiv:hep-th/0402210.
- **[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV: Analysis of Operators*, Academic Press, New York, 1978.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[Wei87]** J. Weidmann, *Spectral Theory of Ordinary Differential Operators*, Lecture Notes in Mathematics **1258**, Springer, Berlin, 1987.
- **[WH00]** H. Walliser, G. Holzwarth, *Casimir energy of skyrmions in the (2+1)-dimensional O(3)-model*, Phys. Rev. B **61** (2000), 2819, arXiv:hep-ph/9907492.
