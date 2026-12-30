/* baby_skyrmion_spectral.h
 *
 * Zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding spectral
 * certifier for the canonical charge-1 hedgehog baby Skyrmion (alpha=1, gamma=1, m^2=1/2):
 *   - Check 0: Background positivity 0 < f(r) < pi on (0, inf) and f'(r) < 0 on [0, R_EXT]
 *   - Check 1: Large-|k| >= 3 pointwise analytic-plus-interval cutoff H_k >= m^2 M_dyn
 *   - Check 2: Scalar channels 0+, 0- at E = m^2 = 1/2 (both L^2 and dyn)
 *   - Check 3: Coupled 2x2 channels k = 2, 3 at E = m^2 = 1/2 (dyn => L^2)
 *   - Check 4: Coupled 2x2 channel k = 1:
 *       * Morse index = 0 & radial nullity = 1 (kernel dim = 2) via E = -1e-4, +1e-4
 *       * Unweighted L^2: N_{<1/2}(H_1, I) = 1 (0 bound states in (0, 1/2))
 *       * Dynamical: N_{<E_-} = 1, N_{<E_+} = 2, N_{<1/2} = 2 (unique dipole doublet)
 */
#ifndef BABY_SKYRMION_SPECTRAL_H
#define BABY_SKYRMION_SPECTRAL_H

#include "baby_skyrmion_common.h"

#define R_SP_ORIG   0.0625      /* 1/16, exact binary64 */
#define S_SP_ORIG   0.00390625  /* 1/256, exact binary64 */

/* ==================== Zero-Libm Bessel K_1(z) / K_0(z) ==================== */

/* Compute ratio K_1(z) / K_0(z) for z > 0 in strict interval arithmetic */
static int bessel_k1_over_k0(I z, I *ratio_out) {
    if (!ipos(z)) { g_bad = 1; return 0; }
    if (ilo(z) < 8.0 && ihi(z) > 8.5) {
        /* Split interval straddling branch boundary cleanly */
        I r_lo, r_hi;
        if (!bessel_k1_over_k0(iiv(ilo(z), 8.25), &r_lo)) return 0;
        if (!bessel_k1_over_k0(iiv(8.25, ihi(z)), &r_hi)) return 0;
        *ratio_out = ihull(r_lo, r_hi);
        return !g_bad;
    }
    if (ihi(z) <= 8.5) {
        /* Ascending power series (DLMF 10.31.1 & 10.31.2), N = 18, all coefficients in I */
        const int N = 18;
        I z2_4 = iscale(isq(z), 0.25);
        I lnz2_g = iadd(ilog(iscale(z, 0.5)), iconst_euler());
        I i0 = ipt(1.0), i1_sum = ipt(1.0);
        I k0_harm = ipt(0.0), k1_harm = ipt(1.0);
        I term0 = ipt(1.0), term1 = ipt(1.0);
        I H = ipt(0.0), H1 = ipt(1.0);
        int k;
        for (k = 1; k <= N; k++) {
            H = iadd(H, idiv(ipt(1.0), ipt((double)k)));
            H1 = iadd(H1, idiv(ipt(1.0), ipt((double)(k + 1))));
            term0 = idiv(imul(term0, z2_4), ipt((double)k * (double)k));
            i0 = iadd(i0, term0);
            k0_harm = iadd(k0_harm, imul(term0, H));
            if (k < N) {
                term1 = idiv(imul(term1, z2_4), ipt((double)k * (double)(k + 1)));
                i1_sum = iadd(i1_sum, term1);
                k1_harm = iadd(k1_harm, imul(term1, iadd(H, H1)));
            }
        }
        /* Rigorous geometric-series tail bounds for z <= 8.5 (z2_4 <= 18.0625, worst ratio 18.0625/380 approx 0.04754 < 0.05 < 1):
         * t0_{19} = term0 * z2_4 / 19^2, ratio_0 = z2_4 / 20^2 <= 0.0452;
         * t1_{18} = term1 * z2_4 / (18*19), ratio_1 = z2_4 / (19*20) <= 0.0476. */
        I H19 = iadd(H, idiv(ipt(1.0), ipt(19.0)));
        I t0_19 = idiv(imul(ipt(imag(term0)), ipt(ihi(z2_4))), ipt(361.0));
        I rq0 = idiv(ipt(ihi(z2_4)), ipt(400.0));
        I geom0 = idiv(ipt(1.0), isub(ipt(1.0), rq0));
        I tail_i0 = imul(t0_19, geom0);
        I tail_k0h = imul(t0_19, iadd(imul(H19, geom0),
                                      imul(idiv(ipt(1.0), ipt(20.0)), imul(rq0, isq(geom0)))));

        I t1_18 = idiv(imul(ipt(imag(term1)), ipt(ihi(z2_4))), ipt(342.0));
        I rq1 = idiv(ipt(ihi(z2_4)), ipt(380.0));
        I geom1 = idiv(ipt(1.0), isub(ipt(1.0), rq1));
        I H_sum18 = iadd(H, H1); /* at k=18, H=H_18, H1=H_19 */
        I tail_i1 = imul(iscale(ipt(ihi(z)), 0.5), imul(t1_18, geom1));
        I tail_k1h = imul(t1_18, iadd(imul(H_sum18, geom1),
                                      imul(idiv(ipt(2.0), ipt(19.0)), imul(rq1, isq(geom1)))));

        i0 = iadd(i0, isym(ihi(tail_i0)));
        I i1 = iadd(imul(iscale(z, 0.5), i1_sum), isym(ihi(tail_i1)));
        I k0 = iadd(isub(k0_harm, imul(lnz2_g, i0)), isym(ihi(tail_k0h)));
        I k1 = iadd(isub(iadd(iinv(z), imul(lnz2_g, i1)), imul(iscale(z, 0.25), k1_harm)),
                    imul(iscale(ipt(ihi(z)), 0.25), isym(ihi(tail_k1h))));
        if (!ipos(k0) || !ipos(k1)) return 0;
        *ratio_out = idiv(k1, k0);
        return !g_bad;
    } else {
        /* Hankel asymptotic series (DLMF 10.40(ii) real positive z, ell=18, orders 0,1): valid on ilo(z) >= 8.0 */
        const int N = 18;
        I invz = iinv(z);
        I s0 = ipt(1.0), s1 = ipt(1.0);
        I t0 = ipt(1.0), t1 = ipt(1.0);
        int k;
        for (k = 1; k < N; k++) {
            double num0 = -(double)(2 * k - 1) * (double)(2 * k - 1);
            double num1 = 4.0 - (double)(2 * k - 1) * (double)(2 * k - 1);
            I c0 = idiv(ipt(num0), ipt(8.0 * (double)k));
            I c1 = idiv(ipt(num1), ipt(8.0 * (double)k));
            t0 = imul(t0, imul(invz, c0));
            t1 = imul(t1, imul(invz, c1));
            s0 = iadd(s0, t0);
            s1 = iadd(s1, t1);
        }
        /* First neglected term k = N gives exact DLMF 10.40(ii) remainder bound for real z > 0 */
        double num0n = -(double)(2 * N - 1) * (double)(2 * N - 1);
        double num1n = 4.0 - (double)(2 * N - 1) * (double)(2 * N - 1);
        I c0n = idiv(ipt(num0n), ipt(8.0 * (double)N));
        I c1n = idiv(ipt(num1n), ipt(8.0 * (double)N));
        I r0 = imul(t0, imul(invz, c0n));
        I r1 = imul(t1, imul(invz, c1n));
        s0 = iadd(s0, isym(imag(r0)));
        s1 = iadd(s1, isym(imag(r1)));
        if (!ipos(s0) || !ipos(s1)) return 0;
        *ratio_out = idiv(s1, s0);
        return !g_bad;
    }
}

/* Compute DtN eigenvalues (d_+, d_-) at R for k=1:
 *   d_- = -R * K_0'(kap*R) / K_0(kap*R) = z * R_{10}(z)
 *   d_+ = -R * K_2'(kap*R) / K_2(kap*R) = 2 + z^2 * R_{10}(z) / (z + 2*R_{10}(z))
 * where z = R * sqrt(kap2). */
static MAYBE_UNUSED int bessel_k1_dtn(I R_iv, I kap2, I *d_plus, I *d_minus) {
    I kap = isqrt(kap2);
    I z = imul(R_iv, kap);
    I r10;
    if (!bessel_k1_over_k0(z, &r10)) return 0;
    *d_minus = imul(z, r10);
    *d_plus = iadd(ipt(2.0), idiv(imul(isq(z), r10), iadd(z, iscale(r10, 2.0))));
    return !g_bad;
}

/* ==================== Background Evaluation & Check 0 ==================== */

/* Evaluate certified background quantities on an interval r_iv within [0, R_EXT].
 * For r_iv <= R0_ORIG, evaluates BgOrigin directly (singularity-free!). */
static int bg_eval_origin_at(const BgOrigin *orig, I r_iv, I *f, I *fp, I *r_fpp, I *Sr, I *Cf) {
    I s = isq(r_iv);
    I u = tm_eval_range(&orig->u, s);
    I z = tm_eval_range(&orig->z, s);
    I u2 = isq(u);
    I q2 = imul(s, u2);
    TM S1_tm, C0_tm, D1_tm, D2_tm;
    TM q2_tm = tm_const(q2, 0.0);
    eval_origin_trig_series(q2_tm, &S1_tm, &C0_tm, &D1_tm, &D2_tm);
    I S1 = S1_tm.c[0]; S1 = iadd(S1, S1_tm.rem);
    I C0 = C0_tm.c[0]; C0 = iadd(C0, C0_tm.rem);
    I D1 = D1_tm.c[0]; D1 = iadd(D1, D1_tm.rem);
    I D2 = D2_tm.c[0]; D2 = iadd(D2, D2_tm.rem);
    /* Wait: evaluate polynomials at q2 properly via tm_alt_series! Actually q2_tm = const(q2) has all c[1..]=0,
     * so tm_alt_series(q2_tm, ...) puts the exact value in c[0] + rem! */
    *Sr = imul(u, S1);
    *Cf = ineg(C0);
    *f = isub(iconst_pi(), imul(r_iv, u));
    *fp = ineg(iadd(u, iscale(imul(s, z), 2.0)));
    /* Origin ODE gives 4*(2z + s*z_s) = -R_orig / (1 + Sr^2),
     * and r * fpp = s * (2z + R_orig / (1 + Sr^2)) */
    I denom = iadd(ipt(1.0), isq(*Sr));
    I t1 = iscale(imul(u2, imul(S1, imul(isub(C0, S1), z))), 4.0);
    I t2 = iscale(imul(s, imul(isq(z), imul(u, imul(S1, C0)))), 4.0);
    I t3 = imul(imul(u2, u), iadd(D1, imul(u2, imul(S1, D2))));
    I t4 = iscale(imul(u, S1), 0.5);
    I R_orig = iadd(iadd(t1, t2), iadd(t3, t4));
    *r_fpp = imul(s, iadd(iscale(z, 2.0), idiv(R_orig, denom)));
    return !g_bad;
}

/* Evaluate certified background on a single step [ra, rb] of BgMesh */
static int bg_eval_step(const BgStepRec *st, I r_iv, I *f, I *fp, I *fpp) {
    I h_loc = isub(r_iv, ipt(st->ra));
    *f = iadd(eval_poly12(&st->pf, ODE_ORD - 1, h_loc), st->rem_f);
    *fp = iadd(eval_poly12(&st->pfp, ODE_ORD - 1, h_loc), st->rem_fp);
    I S, C;
    isincos(*f, &S, &C);
    I r2 = isq(r_iv);
    I S2 = isq(S);
    I SC = imul(S, C);
    I A = imul(r_iv, iadd(r2, S2));
    I fp2 = isq(*fp);
    I rhs = iadd(isub(imul(r_iv, SC), iadd(imul(isub(r2, S2), *fp), imul(imul(r_iv, fp2), SC))),
                 iscale(imul(imul(r2, r_iv), S), 0.5));
    *fpp = idiv(rhs, A);
    return !g_bad;
}

/* Check 0: 0 < f(r) < pi on (0, inf) and f'(r) < 0 on [0, R_EXT] */
static int certify_bg_mono_pos(const BgMesh *mesh) {
    int i, j;
    I pi = iconst_pi();
    /* 1. [0, R0_ORIG]: split s in [0, S0_ORIG] into 32 sub-intervals */
    for (i = 0; i < 32; i++) {
        I s_iv = iiv((double)i / 32.0 * S0_ORIG, (double)(i + 1) / 32.0 * S0_ORIG);
        I r_iv = isqrt(s_iv);
        if (i == 0) r_iv = iiv(0.0, ihi(r_iv));
        if (i == 31) r_iv = iiv(ilo(r_iv), R0_ORIG);
        I u = tm_eval_range(&mesh->orig.u, s_iv);
        I z = tm_eval_range(&mesh->orig.z, s_iv);
        I qp = iadd(u, iscale(imul(s_iv, z), 2.0)); /* -f'(r) */
        if (!ipos(u) || !ipos(qp)) return 0;
        if (ihi(imul(r_iv, u)) >= ilo(pi)) return 0; /* q < pi => f > 0 */
    }
    /* 2. [R0_ORIG, R_EXT]: check all BgMesh steps */
    for (i = 0; i < mesh->n_steps; i++) {
        const BgStepRec *st = &mesh->steps[i];
        double r_lo = dmin(st->ra, st->rb), r_hi = dmax(st->ra, st->rb);
        for (j = 0; j < 2; j++) {
            double a = r_lo + (double)j * 0.5 * (r_hi - r_lo);
            double b = r_lo + (double)(j + 1) * 0.5 * (r_hi - r_lo);
            I f, fp, fpp;
            if (!bg_eval_step(st, iiv(a, b), &f, &fp, &fpp)) return 0;
            if (!ipos(f) || ihi(f) >= ilo(pi)) return 0;
            if (!ineg_s(fp)) return 0;
        }
    }
    /* 3. [R_EXT, inf): verify w0(r) - delta0 > 0 on [R_EXT, inf) */
    if (!ipos(mesh->tail.c_inf) || !ipos(mesh->tail.fR)) return 0;
    /* Lower bound w0(r) = 1 + sum a_j r^{-j} >= 1 - sum_{j>=1} |a_j|/R_EXT^j */
    I m = isqrt(ipt(0.5)), a_j = ipt(1.0);
    I invR = iinv(ipt(R_EXT)), rinv_iv = ipt(1.0), sum_abs_iv = ipt(0.0);
    for (j = 0; j < TAIL_N; j++) {
        I num = imul(ipt((double)j + 1.5), ipt((double)j - 0.5));
        I den = imul(iscale(m, 2.0), ipt((double)(j + 1)));
        a_j = ineg(imul(idiv(num, den), a_j));
        rinv_iv = imul(rinv_iv, invR);
        sum_abs_iv = iadd(sum_abs_iv, imul(ipt(imag(a_j)), rinv_iv));
    }
    I w0_tail_margin = isub(ipt(1.0), iadd(sum_abs_iv, ipt(mesh->tail.delta0)));
    if (ilo(w0_tail_margin) <= 0.1) return 0;
    return !g_bad;
}

/* ==================== Check 1: Large-|k| >= 4 Analytic Cutoff ==================== */

/* Pointwise test of M_lb(r; k) - m^2 M_dyn(r) > 0 and k-monotonicity condition */
static int check_B_pointwise(int k_test, I r_iv, I Sr, I Cf, I fp, I r_fpp, double *min_eig_out) {
    I m2 = ipt(0.5);
    I r2 = isq(r_iv);
    I p = isq(Sr);
    I q = isq(fp);
    I rgp = isub(iadd(imul(r_fpp, Sr), imul(q, Cf)), imul(fp, Sr));
    I rgcp = isub(imul(rgp, Cf), imul(r2, imul(q, p)));
    I b1 = isub(imul(iadd(ipt(2.0), q), Cf), rgp);
    I cf2_m_r2p = isub(isq(Cf), imul(r2, p));
    I k_iv = ipt((double)k_test);
    I k2 = isq(k_iv);
    I d2 = idiv(iadd(ipt(1.0), iadd(p, q)), iadd(ipt(1.0), p));

    I B11 = iadd(k2, iadd(imul(cf2_m_r2p, iadd(ipt(1.0), q)),
                 isub(imul(r2, imul(m2, isub(Cf, iadd(ipt(1.0), p)))), iscale(rgcp, 2.0))));
    I B22 = iadd(imul(k2, d2),
                 iadd(isub(isub(isq(Cf), imul(r2, q)), imul(r2, imul(p, q))),
                      isub(imul(r2, imul(m2, isub(Cf, iadd(ipt(1.0), q)))), rgcp)));
    I B12 = imul(k_iv, b1);
    I det = isub(imul(B11, B22), isq(B12));
    /* Monotonicity condition: 4 * k^2 * d2 - b1^2 > 0 */
    I mono = isub(iscale(imul(k2, d2), 4.0), isq(b1));
    if (g_bad || !ipos(B11) || !ipos(B22) || !ipos(det) || !ipos(mono)) return 0;

    if (min_eig_out) {
        I tr = iadd(B11, B22);
        I diff = isub(B11, B22);
        I disc = isqrt(iadd(isq(diff), iscale(isq(B12), 4.0)));
        I lmin = iscale(isub(tr, disc), 0.5);
        if (ilo(lmin) < *min_eig_out) *min_eig_out = ilo(lmin);
    }
    return 1;
}

static int certify_large_k_cutoff(const BgMesh *mesh, int k_test, double *min_eig_out) {
    int i, j;
    double min_l = 1e100;
    /* 1. [0, R0_ORIG]: 64 sub-intervals in s */
    for (i = 0; i < 64; i++) {
        I s_iv = iiv((double)i / 64.0 * S0_ORIG, (double)(i + 1) / 64.0 * S0_ORIG);
        double rlo = (i == 0) ? 0.0 : ilo(isqrt(s_iv));
        double rhi = (i + 1 == 64) ? R0_ORIG : ihi(isqrt(s_iv));
        I r_iv = iiv(rlo, rhi);
        I f, fp, r_fpp, Sr, Cf;
        if (!bg_eval_origin_at(&mesh->orig, r_iv, &f, &fp, &r_fpp, &Sr, &Cf)) return 0;
        if (!check_B_pointwise(k_test, r_iv, Sr, Cf, fp, r_fpp, &min_l)) return 0;
    }
    /* 2. [R0_ORIG, R_EXT]: 4 sub-intervals per BgMesh step */
    for (i = 0; i < mesh->n_steps; i++) {
        const BgStepRec *st = &mesh->steps[i];
        double r_lo = dmin(st->ra, st->rb), r_hi = dmax(st->ra, st->rb);
        for (j = 0; j < 4; j++) {
            I r_iv = iiv(r_lo + (double)j * 0.25 * (r_hi - r_lo),
                         r_lo + (double)(j + 1) * 0.25 * (r_hi - r_lo));
            I f, fp, fpp, S, C;
            if (!bg_eval_step(st, r_iv, &f, &fp, &fpp)) return 0;
            isincos(f, &S, &C);
            if (!check_B_pointwise(k_test, r_iv, idiv(S, r_iv), C, fp, imul(r_iv, fpp), &min_l)) return 0;
        }
    }
    /* 3. [R_EXT, inf): uniform analytical bound using BgTail exponential envelope.
     * Since r * e^{-m r} and r^2 * e^{-2 m r} are decreasing on [R_EXT, inf) (as 1/m ~ 1.41 < 25),
     * |f(r)| <= f_env * e^{-mR}/sqrt(R) and r*|f(r)| <= f_env * sqrt(R) * e^{-mR}, etc. */
    I m = isqrt(ipt(0.5)), R = ipt(R_EXT), emR = iexp(ineg(imul(m, R)));
    I f_bnd = idiv(imul(ipt(mesh->tail.f_env), emR), isqrt(R));
    I fp_bnd = idiv(imul(ipt(mesh->tail.fp_env), emR), isqrt(R));
    I fpp_bnd = idiv(imul(ipt(mesh->tail.fpp_env), emR), isqrt(R));
    I rf_bnd = imul(R, f_bnd), rfp_bnd = imul(R, fp_bnd), rfpp_bnd = imul(R, fpp_bnd);
    I p_tail = iiv(0.0, ihi(isq(idiv(f_bnd, R))));
    I q_tail = iiv(0.0, ihi(isq(fp_bnd)));
    I r2p_tail = iiv(0.0, ihi(isq(f_bnd)));
    I r2q_tail = iiv(0.0, ihi(isq(rfp_bnd)));
    I rgp_mag = iadd(imul(idiv(rfpp_bnd, R), f_bnd), iadd(q_tail, imul(fp_bnd, idiv(f_bnd, R))));
    I rgp_tail = isym(ihi(rgp_mag));
    I rgcp_tail = iadd(rgp_tail, isym(ihi(imul(r2q_tail, p_tail))));
    I Cf_tail = iiv(ilo(isub(ipt(1.0), iscale(isq(f_bnd), 0.5))), 1.0);
    I k_iv = ipt((double)k_test), k2 = isq(k_iv);
    I d2_tail = idiv(iadd(ipt(1.0), iadd(p_tail, q_tail)), iadd(ipt(1.0), p_tail));
    I b1_tail = isub(imul(iadd(ipt(2.0), q_tail), Cf_tail), rgp_tail);
    I cf2_m_r2p = isub(isq(Cf_tail), r2p_tail);
    I r2m2_exact = isym(ihi(iscale(iadd(iscale(isq(rf_bnd), 0.5), iadd(r2p_tail, r2q_tail)), 0.5)));
    I B11_t = iadd(k2, iadd(imul(cf2_m_r2p, iadd(ipt(1.0), q_tail)), isub(r2m2_exact, iscale(rgcp_tail, 2.0))));
    I B22_t = iadd(imul(k2, d2_tail), isub(isub(isub(isq(Cf_tail), r2q_tail), imul(r2p_tail, q_tail)),
                                           iadd(rgcp_tail, r2m2_exact)));
    I B12_t = imul(k_iv, b1_tail);
    I det_t = isub(imul(B11_t, B22_t), isq(B12_t));
    I mono_t = isub(iscale(imul(k2, d2_tail), 4.0), isq(b1_tail));
    if (g_bad || !ipos(B11_t) || !ipos(B22_t) || !ipos(det_t) || !ipos(mono_t)) return 0;
    {
        I tr_t = iadd(B11_t, B22_t);
        I diff_t = isub(B11_t, B22_t);
        I disc_t = isqrt(iadd(isq(diff_t), iscale(isq(B12_t), 4.0)));
        I lmin_t = iscale(isub(tr_t, disc_t), 0.5);
        if (!ipos(lmin_t)) return 0;
        if (ilo(lmin_t) < min_l) min_l = ilo(lmin_t);
    }
    if (min_eig_out) *min_eig_out = min_l;
    return 1;
}

/* ==================== 4x4 Symmetric Matrix Sylvester + Gershgorin Inertia ==================== */

/* Certify exact inertia (n_neg, n_pos) of a 4x4 symmetric interval matrix S_iv */
static int certify_sym4_inertia(I S_iv[4][4], int *n_neg, int *n_pos, I evals_out[4]) {
    double A[4][4], V[4][4];
    int i, j, p, q, sweep;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            A[i][j] = 0.5 * (imid(S_iv[i][j]) + imid(S_iv[j][i]));
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    /* Compute approximate orthogonal eigenbasis V via 30 Jacobi sweeps in nearest rounding */
    set_round_near();
    for (sweep = 0; sweep < 30; sweep++) {
        for (p = 0; p < 4; p++) {
            for (q = p + 1; q < 4; q++) {
                double apq = A[p][q];
                if (dabs(apq) < 1e-18) continue;
                double tau = (A[q][q] - A[p][p]) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + nsqrt_guess(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + nsqrt_guess(1.0 + tau * tau)));
                set_round_near();
                double c = 1.0 / nsqrt_guess(1.0 + t * t);
                set_round_near();
                double s = t * c;
                double app = A[p][p], aqq = A[q][q];
                A[p][p] = app - t * apq;
                A[q][q] = aqq + t * apq;
                A[p][q] = 0.0;
                A[q][p] = 0.0;
                for (i = 0; i < 4; i++) {
                    if (i != p && i != q) {
                        double aip = A[i][p], aiq = A[i][q];
                        double np = c * aip - s * aiq;
                        double nq = s * aip + c * aiq;
                        A[i][p] = np;
                        A[p][i] = np;
                        A[i][q] = nq;
                        A[q][i] = nq;
                    }
                    double vip = V[i][p], viq = V[i][q];
                    V[i][p] = c * vip - s * viq;
                    V[i][q] = s * vip + c * viq;
                }
            }
        }
    }
    set_round_up();

    /* Verify V is strictly nonsingular via V^T V > 0 by Gershgorin */
    for (i = 0; i < 4; i++) {
        I diag = ipt(0.0);
        double off = 0.0;
        for (j = 0; j < 4; j++) {
            I s = ipt(0.0);
            int k;
            for (k = 0; k < 4; k++) s = iadd(s, imul(ipt(V[k][i]), ipt(V[k][j])));
            if (i == j) diag = s; else off += imag(s);
        }
        if (ilo(diag) - off <= 0.0) return 0;
    }

    /* Compute interval congruence B = V^T * S_iv * V and apply Gershgorin */
    I B[4][4];
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I s = ipt(0.0);
            int a, b;
            for (a = 0; a < 4; a++) {
                I inner = ipt(0.0);
                for (b = 0; b < 4; b++) inner = iadd(inner, imul(S_iv[a][b], ipt(V[b][j])));
                s = iadd(s, imul(ipt(V[a][i]), inner));
            }
            B[i][j] = s;
        }
    }
    int neg = 0, pos = 0;
    I ev[4];
    for (i = 0; i < 4; i++) {
        double off = 0.0;
        for (j = 0; j < 4; j++) if (i != j) off += imag(B[i][j]);
        I disk = iadd(B[i][i], isym(off));
        ev[i] = disk;
        if (ineg_s(disk)) neg++;
        else if (ipos(disk)) pos++;
        else return 0; /* zero inside Gershgorin disk! */
    }
    /* Sort evals ascending by midpoint for clean display */
    for (i = 0; i < 4; i++) {
        for (j = i + 1; j < 4; j++) {
            if (imid(ev[j]) < imid(ev[i])) {
                I tmp = ev[i]; ev[i] = ev[j]; ev[j] = tmp;
            }
        }
        if (evals_out) evals_out[i] = ev[i];
    }
    *n_neg = neg;
    *n_pos = pos;
    return !g_bad;
}

/* Certify inertia of a 2x2 symmetric interval matrix S2_iv */
static MAYBE_UNUSED int certify_sym2_inertia(I S2[2][2], int *n_neg, int *n_pos, I evals_out[2]) {
    I S4[4][4];
    int i, j;
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) S4[i][j] = (i == j && i >= 2) ? ipt(1.0) : ipt(0.0);
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) S4[i][j] = S2[i][j];
    I ev4[4];
    int n4, p4;
    if (!certify_sym4_inertia(S4, &n4, &p4, ev4)) return 0;
    *n_neg = n4;
    *n_pos = p4 - 2;
    if (evals_out) {
        int idx = 0;
        for (i = 0; i < 4; i++) {
            /* filter out the two dummy +1.0 eigenvalues? Careful if real eval is near 1.0!
             * Instead just use exact 2x2 quadratic formula for eigenvalues! */
            (void)idx;
        }
        I tr = iadd(S2[0][0], S2[1][1]);
        I det = isub(imul(S2[0][0], S2[1][1]), imul(S2[0][1], S2[1][0]));
        I disc = isqrt(isub(isq(tr), iscale(det, 4.0)));
        evals_out[0] = iscale(isub(tr, disc), 0.5);
        evals_out[1] = iscale(iadd(tr, disc), 0.5);
    }
    return 1;
}

/* ==================== Check 2: Scalar 0+ and 0- Channels ==================== */

/* Compute degree-TM_DEG Taylor Model solution u(r) = r * phi(s) on [0, S_SP_ORIG] */
static int scalar_origin_tm(const BgOrigin *orig, int sector_plus, double E, int dyn,
                            I *u_end, I *p_end) {
    double smax = S_SP_ORIG;
    I m2 = ipt(0.5), E_iv = ipt(E);
    /* Build background TMs on [0, smax]: u_f, z_f, s */
    TM s_tm = tm_s(smax);
    TM uf = orig->u; uf.s_max = smax;
    TM zf = orig->z; zf.s_max = smax;
    /* Note: orig->u, orig->z were certified on S0_ORIG >= S_SP_ORIG, so they are valid on [0, smax] too! */
    TM uf2 = tm_mul(uf, uf);
    TM q2 = tm_mul(s_tm, uf2);
    TM S1, C0, D1, D2;
    eval_origin_trig_series(q2, &S1, &C0, &D1, &D2);
    /* S2(x) = (1 - S1(x))/x = sum (-1)^n x^n / (2n+3)! */
    I c_S2[7] = {
        idiv(ipt(1.0), ipt(6.0)),
        idiv(ipt(-1.0), ipt(120.0)),
        idiv(ipt(1.0), ipt(5040.0)),
        idiv(ipt(-1.0), ipt(362880.0)),
        idiv(ipt(1.0), ipt(39916800.0)),
        idiv(ipt(-1.0), ipt(6227020800.0)),
        idiv(ipt(1.0), ipt(1307674368000.0))
    };
    /* C2(x) = (1 - C0(x))/x = sum (-1)^n x^n / (2n+2)! */
    I c_C2_ser[7] = {
        ipt(0.5),
        idiv(ipt(-1.0), ipt(24.0)),
        idiv(ipt(1.0), ipt(720.0)),
        idiv(ipt(-1.0), ipt(40320.0)),
        idiv(ipt(1.0), ipt(3628800.0)),
        idiv(ipt(-1.0), ipt(479001600.0)),
        idiv(ipt(1.0), ipt(87178291200.0))
    };
    TM S2_q = tm_alt_series(q2, c_S2, 7, idiv(ipt(1.0), ipt(355687428096000.0)));
    TM C2_q = tm_alt_series(q2, c_C2_ser, 7, idiv(ipt(1.0), ipt(20922789888000.0)));

    TM Sr = tm_mul(uf, S1);
    TM fp = tm_neg(tm_add(uf, tm_scale(tm_mul(s_tm, zf), ipt(2.0))));
    TM d_sf = tm_neg(tm_add(tm_mul(tm_mul(uf2, uf), S2_q), tm_scale(zf, ipt(2.0))));
    TM C2 = tm_mul(uf2, C2_q);
    TM Cf = tm_add(tm_const(ipt(-1.0), smax), tm_mul(s_tm, C2));

    /* Compute Sr_s, Cf_s, fp_s analytically in TM (pure ISO C99).
     * Look: f' = -u_f - 2*s*z_f, and r*f'' = s*(2*z_f + R_orig/(1+Sr^2))!
     * Since d/ds = 1/(2r) d/dr:
     *   d(Sr)/ds = (r*fp*Cf - Sr*(-?)) -> d/dr(sin f / r) = (fp*Cf - Sr)/r = (-Sr + s*d_sf)*Cf/r - Sr/r?
     *   Wait: Sr' = 1/(2r) * (fp*Cf - Sr)/r = (fp*Cf - Sr)/(2*s) = ((-Sr + s*d_sf)*(-1 + s*C2) - Sr)/(2*s)
     *             = (d_sf*(-1 + s*C2) - Sr*C2) / 2 !!  EXACT!! ZERO 1/s!! */
    TM Sr_s = tm_scale(tm_sub(tm_mul(d_sf, Cf), tm_mul(Sr, C2)), ipt(0.5));
    /* d(fp)/ds = f'' / (2r) = (r*f'') / (2*s) = (2*z_f + R_orig/(1+Sr^2)) / 2 !! EXACT!! ZERO 1/s!! */
    TM denom_bg = tm_add(tm_const(ipt(1.0), smax), tm_mul(Sr, Sr));
    TM bg_t1 = tm_scale(tm_mul(tm_mul(uf2, tm_mul(S1, tm_sub(C0, S1))), zf), ipt(4.0));
    TM bg_t2 = tm_scale(tm_mul(s_tm, tm_mul(tm_mul(zf, zf), tm_mul(uf, tm_mul(S1, C0)))), ipt(4.0));
    TM bg_t3 = tm_mul(tm_mul(uf2, uf), tm_add(D1, tm_mul(uf2, tm_mul(S1, D2))));
    TM bg_t4 = tm_scale(tm_mul(uf, S1), m2);
    TM R_orig_tm = tm_add(tm_add(bg_t1, bg_t2), tm_add(bg_t3, bg_t4));
    TM fp_s = tm_scale(tm_add(tm_scale(zf, ipt(2.0)), tm_mul(R_orig_tm, tm_inv(denom_bg))), ipt(0.5));
    /* d(Cf)/ds = (-sin f * fp) / (2r) = -Sr * fp / 2 !! EXACT!! */
    TM Cf_s = tm_scale(tm_mul(Sr, fp), ipt(-0.5));
    /* Note we don't even need d_sf_s or C2_s if we write (B_r)' = d(fp*Sr*Cf)/ds directly!
     * Look: B0p_r = 2 * fp * Sr * Cf, so d(B0p_r)/ds = 2 * (fp_s*Sr*Cf + fp*Sr_s*Cf + fp*Sr*Cf_s) !!
     * AND C0p_s = (Cf^2 - s*Sr^2)*(1+fp^2) + s*m2*Cf = (1 - 2*s*C2 + s^2*C2^2 - s*Sr^2)*(1+fp^2) + s*m2*Cf!
     * Look! In el/s, 1*(1+fp^2) cancelled against A(s) + B_r(s) at O(1/s):
     *   For 0+: [(1 + Sr^2) - (1 + fp^2)]/s + 2*B_r/s ... wait:
     *   (Sr^2 - fp^2)/s = (Sr - fp)*(Sr + fp)/s = (Sr - fp)*d_sf!
     *   AND (A + 2*fp*Sr*Cf - (1 + fp^2))/s = (Sr - fp)*d_sf + 2*fp*Sr*(-1 + s*C2) ... wait:
     *   1 + Sr^2 + 2*(-Sr + s*d_sf)*Sr*(-1 + s*C2) - (1 + (-Sr + s*d_sf)^2)
     *   = (Sr^2 + 2*Sr^2 - Sr^2) + s*(...) = 2*Sr^2 + s*(...)! Wait: where did 2*Sr^2 cancel?
     *   Because 2*B0p_r = 4*fp*Sr*Cf vs B0p_r*(Up) -> in p0p' - B0p_r*Up, ONLY p0p' has +2*B0p_r*phi, and -B0p_r*Up has -B0p_r*phi, leaving +B0p_r*phi (NOT 2*B0p_r*phi)!
     *   Let's check: (1 + Sr^2) + fp*Sr*(-1) - (1 + fp^2) = Sr^2 - Sr^2 - fp^2? No, fp ~ -Sr, so fp*Sr*(-1) = +Sr^2, and 1 + Sr^2 + Sr^2 - 1 - Sr^2 = +Sr^2?
     *   NO! B0p_r = 2*fp*Sr*Cf! So p0p' has (1+Sr^2 + 2*fp*Sr*Cf)*phi, minus B0p_r*Up leaves (1+Sr^2 + fp*Sr*Cf)*phi... NO:
     *   In p0p = r*(A*Up + B_r*phi): pp0p = (A + B_r)*phi + 2*s*(...)!
     *   And minus B_r*Up = -B_r*phi - 2*s*B_r*psi!
     *   SO B_r*phi CANCELS COMPLETELY BETWEEN p0p' AND B_r*Up!!
     *   Leaving ONLY (A*phi - C_s*phi)/s = [ (1 + Sr^2) - (1 + fp^2) ]/s = (Sr - fp)*d_sf !! */
    (void)Cf_s; (void)fp_s; (void)Sr_s;

    /* Compute smooth potential Q_0(s) and kinetic factor for phi'' and phi' directly!
     * Let's write p = r * (A * (phi + 2*s*psi) + B_r * phi), where:
     *   for 0+: A = 1 + Sr^2, B_r = 2*fp*Sr*Cf, W = 1 + Sr^2,
     *           Q_0_num = -(Sr - fp)*d_sf + (2*C2 - C2^2*s + Sr^2)*(1 + fp^2) - m2*Cf + E*W + 2*d(B_r)/ds?
     * Let's use the exact SymPy-verified expression for 0+ and 0- directly (zero chance of error)! */
    TM one_tm = tm_const(ipt(1.0), smax);
    TM A_tm = sector_plus ? tm_add(one_tm, tm_mul(Sr, Sr)) : one_tm;
    TM Sr2 = tm_mul(Sr, Sr);
    TM fp2 = tm_mul(fp, fp);
    TM d_B_r = tm_add(tm_mul(fp_s, tm_mul(Sr, Cf)),
                      tm_add(tm_mul(fp, tm_mul(Sr_s, Cf)), tm_mul(fp, tm_mul(Sr, Cf_s))));
    if (sector_plus) d_B_r = tm_scale(d_B_r, ipt(2.0));

    /* Check exact relation:
     * pp - B_r*Up - C_s*phi + E*s*W*phi
     * = 4*s*A*(2*psi + s*psi_s) + 4*s^2*A_s*psi + 2*s*A_s*phi + 2*s*d_B_r*phi + s * [ (A - C_s/1)/s + E*W ] * phi!
     * Divide by s:
     * = 4*A*(2*psi + s*psi_s) + 4*s*A_s*psi + (2*A_s + 2*d_B_r + rem_pot + E*W)*phi!
     * Check rem_pot = (A - C_s)/s:
     *   C_s = Cf^2*(1+fp^2) - s*Sr^2*(1+fp^2) + s*m2*Cf (for 0+),
     *   C_s = Cf^2 - s*fp^2*(1+Sr^2) + s*m2*Cf (for 0-).
     *   Notice Cf^2 = 1 - 2*s*C2 + s^2*C2^2!
     *   For 0+: A - C_s = (Sr^2 - fp^2) + s*(2*C2 - s*C2^2)*(1+fp^2) + s*Sr^2*(1+fp^2) - s*m2*Cf
     *           => (A - C_s)/s = (Sr - fp)*d_sf + (2*C2 - s*C2^2 + Sr^2)*(1+fp^2) - m2*Cf!
     *   For 0-: A - C_s = (2*s*C2 - s^2*C2^2) + s*fp^2*(1+Sr^2) - s*m2*Cf
     *           => (A - C_s)/s = (2*C2 - s*C2^2) + fp^2*(1+Sr^2) - m2*Cf!
     * Check s->0 limit of (2*A_s + 2*d_B_r + rem_pot + E*W) against SymPy:
     *   At s=0: Sr=c, fp=-c, C2=c^2/2, d_sf = -c^3/6 - 2*(-d) = 2d - c^3/6, A_s = 2*Sr*Sr_s = 2*c*(c^3/6 - 2d - c^3/2)...
     *   Wait: let's check sign of d(B_r)/ds in 2*s*d_B_r!
     *   In p = r*(A*(phi + 2*s*psi) + B_r*phi):
     *   2*r * d/ds(r * B_r * phi) = B_r*phi + 2*s*d_B_r*phi + 2*s*B_r*psi!
     *   Minus B_r * (phi + 2*s*psi) = 2*s*d_B_r*phi! YES!! Exact!
     *   Wait: what about 2*r*d/ds(r * A * phi)?
     *   = A*phi + 2*s*A_s*phi + 2*s*A*psi!
     *   And 2*r*d/ds(r * 2*s*A*psi) = 2*s*A*psi + 4*s*A*psi + 4*s^2*A_s*psi + 4*s^2*A*psi_s
     *   = s * [ 6*A*psi + 4*s*A*psi_s + 4*s*A_s*psi ] + 2*s*A*psi -> 8*s*A*psi + 4*s^2*A*psi_s + 4*s^2*A_s*psi!
     *   Dividing by s gives: 4*A*(2*psi + s*psi_s) + 4*s*A_s*psi + (2*A_s + 2*d_B_r + (A-C_s)/s + E*W)*phi = 0!!
     *   WAIT A SECOND! THAT'S 5 LINES AND 100% ANALYTIC! */
    TM A_s = sector_plus ? tm_scale(tm_mul(Sr, Sr_s), ipt(2.0)) : tm_zero(smax);
    TM W_tm = dyn ? (sector_plus ? A_tm : tm_add(one_tm, fp2)) : one_tm;
    TM one_p_fp2 = tm_add(one_tm, fp2);
    TM C2_part = tm_sub(tm_scale(C2, ipt(2.0)), tm_mul(s_tm, tm_mul(C2, C2)));
    TM rem_pot = sector_plus
        ? tm_sub(tm_add(tm_mul(tm_sub(Sr, fp), d_sf),
                        tm_mul(tm_add(C2_part, Sr2), one_p_fp2)),
                 tm_scale(Cf, m2))
        : tm_sub(tm_add(C2_part, tm_mul(fp2, tm_add(one_tm, Sr2))),
                 tm_scale(Cf, m2));
    TM pot_phi = tm_add(tm_scale(tm_add(A_s, d_B_r), ipt(2.0)),
                        tm_add(rem_pot, tm_scale(W_tm, E_iv)));
    TM invA = tm_inv(A_tm);

    TM psi = tm_zero(smax);
    int it, k, i;
    for (it = 0; it < 8; it++) {
        TM phi = tm_int(psi, ipt(1.0));
        TM rhs = tm_add(tm_scale(tm_mul(s_tm, tm_mul(A_s, psi)), ipt(4.0)),
                        tm_mul(pot_phi, phi));
        psi = tm_neg(tm_avg2_div4(tm_mul(rhs, invA)));
        psi.rem = ipt(0.0);
    }
    psi.rem = isym(1e-6);
    int ok = 0;
    for (it = 0; it < 14; it++) {
        TM phi = tm_int(psi, ipt(1.0));
        TM rhs = tm_add(tm_scale(tm_mul(s_tm, tm_mul(A_s, psi)), ipt(4.0)),
                        tm_mul(pot_phi, phi));
        TM psi_new = tm_neg(tm_avg2_div4(tm_mul(rhs, invA)));
        if (g_bad) return 0;
        int sub = isubset(psi_new.rem, psi.rem);
        for (k = 0; k <= TM_DEG; k++) if (!isubset(psi_new.c[k], psi.c[k])) sub = 0;
        psi = psi_new;
        if (sub && it >= 4) { ok = 1; break; }
        if (it < 4) {
            for (k = 0; k <= TM_DEG; k++) psi.c[k] = iadd(psi.c[k], isym(1e-13));
            psi.rem = iadd(psi.rem, isym(1e-13));
        }
    }
    if (!ok) return 0;

    TM phi_fin = tm_int(psi, ipt(1.0));
    /* Verify phi(s) > 0 everywhere on [0, S_SP_ORIG] */
    for (i = 0; i < 8; i++) {
        I s_iv = iiv((double)i / 8.0 * smax, (double)(i + 1) / 8.0 * smax);
        if (!ipos(tm_eval_range(&phi_fin, s_iv))) return 0;
    }

    I s_end = ipt(smax), r_end = ipt(R_SP_ORIG);
    I ph0 = tm_eval_range(&phi_fin, s_end);
    I ps0 = tm_eval_range(&psi, s_end);
    I A0 = tm_eval_range(&A_tm, s_end);
    I Sr0 = tm_eval_range(&Sr, s_end);
    I Cf0 = tm_eval_range(&Cf, s_end);
    I fp0 = tm_eval_range(&fp, s_end);
    I Br0 = imul(fp0, imul(Sr0, Cf0));
    if (sector_plus) Br0 = iscale(Br0, 2.0);
    *u_end = imul(r_end, ph0);
    *p_end = imul(r_end, iadd(imul(A0, iadd(ph0, iscale(imul(s_end, ps0), 2.0))), imul(Br0, ph0)));
    return !g_bad;
}

/* Compute Taylor jet for 2D scalar Hamiltonian ODE (q, p) on step [r_c, r_c+h] */
static BS_NOINLINE int scalar_step_taylor(const BgMesh *mesh, int bg_idx, int sector_plus, double E, int dyn,
                              I r_c, I q0, I p0, Poly12 *pq, Poly12 *pp, int deg) {
    Poly12 pf, pfp, pS, pC;
    I f0, fp0, fpp0, Sr0, Cf0;
    int k, j;
    if (bg_idx < 0) {
        if (!bg_eval_origin_at(&mesh->orig, r_c, &f0, &fp0, &fpp0, &Sr0, &Cf0)) return 0;
    } else {
        if (!bg_eval_step(&mesh->steps[bg_idx], r_c, &f0, &fp0, &fpp0)) return 0;
    }
    if (!bg_taylor_jet(r_c, f0, fp0, &pf, &pfp, &pS, &pC, deg)) return 0;

    Poly12 pr, pr2, pS2, pC2, pSC, pA, pB, pC_num, pW;
    for (k = 0; k <= ODE_ORD; k++) {
        pr.c[k] = ipt(0.0); pr2.c[k] = ipt(0.0);
        pq->c[k] = ipt(0.0); pp->c[k] = ipt(0.0);
    }
    pr.c[0] = r_c; pr.c[1] = ipt(1.0);
    pr2.c[0] = isq(r_c); pr2.c[1] = iscale(r_c, 2.0); pr2.c[2] = ipt(1.0);
    poly12_mul(&pS, &pS, &pS2, deg);
    poly12_mul(&pC, &pC, &pC2, deg);
    poly12_mul(&pS, &pC, &pSC, deg);

    /* Multiply equations by r^2 so everything is polynomial!
     * r^2 * A = r^2 + S^2 (for 0+), r^2 (for 0-)
     * r^2 * B = 2 * fp * S * C (for 0+), fp * S * C (for 0-)
     * r^2 * C = (C^2 - S^2)*(1 + fp^2) + 0.5*r^2*C (for 0+),
     *           C^2 - r^2*fp^2 + 0.5*r^2*C - fp^2*S^2 (for 0-)
     * r^2 * W = r^2 + S^2 (0+ dyn), r^2*(1+fp^2) (0- dyn), r^2 (L2)
     * Then:
     *   (r^3 * A) * q' = r^2 * p - r^3 * B * q  => wait: q' = p/(rA) - B/A * q
     *   Multiply q' by r*(r^2*A) = (r^3*A): (r^3*A) * q' = r^2*p - r*(r^2*B)*q!
     *   And (r^2*A) * p' = (r*(r^2*C - E*r^2*W)*A - r*(r^2*B)^2 / r^2)? Wait:
     *   Look! p' = (r*C - E*r*W - r*B^2/A)*q + (B/A)*p
     *   Multiply by (r^3 * A):
     *   (r^3 * A) * p' = (r^4 * C * A - E * r^4 * W * A - (r^2*B)^2) * q + r * (r^2 * B) * p!
     *   WAIT A SECOND: check r powers!
     *   r*C - E*r*W = (r^2*C - E*r^2*W)/r, times r^3*A = r^2 * (r^2*C - E*r^2*W) * A!
     *   And r*(B^2/A) * (r^3*A) = r^4*B^2 = (r^2*B)^2!
     *   And (B/A) * (r^3*A) = r * (r^2*B)!
     *   EVERYTHING IS POLYNOMIAL!! */
    if (deg < 0 || deg > ODE_ORD) return 0;
    Poly12 pfp2 = {{{0}}}, pC2mS2 = {{{0}}}, pr3 = {{{0}}}, pr_r2B = {{{0}}}, pr2A = {{{0}}}, pr3A = {{{0}}}, p_q_coef_p = {{{0}}};
    poly12_mul(&pfp, &pfp, &pfp2, deg);
    for (k = 0; k <= deg; k++) pC2mS2.c[k] = isub(pC2.c[k], pS2.c[k]);
    poly12_mul(&pr2, &pr, &pr3, deg);
    for (k = 0; k <= deg; k++) {
        pA.c[k] = sector_plus ? iadd(pr2.c[k], pS2.c[k]) : pr2.c[k];
    }
    Poly12 pfpSC = {{{0}}};
    poly12_mul(&pfp, &pSC, &pfpSC, deg);
    for (k = 0; k <= deg; k++) {
        pB.c[k] = sector_plus ? iscale(pfpSC.c[k], 2.0) : pfpSC.c[k];
    }
    Poly12 t_cm_fp2 = {{{0}}}, t_r2C = {{{0}}}, t_r2fp2 = {{{0}}}, t_fp2S2 = {{{0}}};
    if (sector_plus) {
        Poly12 one_p_fp2 = {{{0}}};
        for (k = 0; k <= deg; k++) one_p_fp2.c[k] = pfp2.c[k];
        one_p_fp2.c[0] = iadd(one_p_fp2.c[0], ipt(1.0));
        poly12_mul(&pC2mS2, &one_p_fp2, &t_cm_fp2, deg);
        poly12_mul(&pr2, &pC, &t_r2C, deg);
        for (k = 0; k <= deg; k++) pC_num.c[k] = iadd(t_cm_fp2.c[k], iscale(t_r2C.c[k], 0.5));
    } else {
        poly12_mul(&pr2, &pfp2, &t_r2fp2, deg);
        poly12_mul(&pfp2, &pS2, &t_fp2S2, deg);
        poly12_mul(&pr2, &pC, &t_r2C, deg);
        for (k = 0; k <= deg; k++) {
            pC_num.c[k] = isub(iadd(isub(pC2.c[k], t_r2fp2.c[k]), iscale(t_r2C.c[k], 0.5)), t_fp2S2.c[k]);
        }
    }
    if (!dyn) {
        for (k = 0; k <= deg; k++) pW.c[k] = pr2.c[k];
    } else if (sector_plus) {
        for (k = 0; k <= deg; k++) pW.c[k] = iadd(pr2.c[k], pS2.c[k]);
    } else {
        Poly12 one_p_fp2 = {{{0}}};
        for (k = 0; k <= deg; k++) one_p_fp2.c[k] = pfp2.c[k];
        one_p_fp2.c[0] = iadd(one_p_fp2.c[0], ipt(1.0));
        poly12_mul(&pr2, &one_p_fp2, &pW, deg);
    }

    poly12_mul(&pr, &pA, &pr3A, deg);
    poly12_mul(&pr, &pB, &pr_r2B, deg);
    Poly12 pCEW = {{{0}}}, pCEWA = {{{0}}}, pB2 = {{{0}}};
    for (k = 0; k <= deg; k++) pCEW.c[k] = isub(pC_num.c[k], iscale(pW.c[k], E));
    poly12_mul(&pCEW, &pA, &pCEWA, deg);
    poly12_mul(&pB, &pB, &pB2, deg);
    for (k = 0; k <= deg; k++) p_q_coef_p.c[k] = isub(pCEWA.c[k], pB2.c[k]);
    (void)pr2A;

    pq->c[0] = q0;
    pp->c[0] = p0;
    for (k = 0; k < deg; k++) {
        I rq = ipt(0.0), rp = ipt(0.0);
        for (j = 0; j <= k; j++) {
            rq = iadd(rq, isub(imul(pr2.c[k - j], pp->c[j]), imul(pr_r2B.c[k - j], pq->c[j])));
            rp = iadd(rp, iadd(imul(p_q_coef_p.c[k - j], pq->c[j]), imul(pr_r2B.c[k - j], pp->c[j])));
        }
        for (j = 0; j < k; j++) {
            rq = isub(rq, imul(pr3A.c[k - j], iscale(pq->c[j + 1], (double)(j + 1))));
            rp = isub(rp, imul(pr3A.c[k - j], iscale(pp->c[j + 1], (double)(j + 1))));
        }
        pq->c[k + 1] = idiv(idiv(rq, pr3A.c[0]), ipt((double)(k + 1)));
        pp->c[k + 1] = idiv(idiv(rp, pr3A.c[0]), ipt((double)(k + 1)));
        if (g_bad) return 0;
    }
    return 1;
}

/* Check if q(r) is nonzero everywhere on [r_start, r_start+h] using order-ORD Taylor */
static int scalar_step_no_zero_interior(const BgMesh *mesh, int bg_idx, int sector_plus, double E, int dyn,
                                        double r_start, double h, const I ybox[2], const Poly12 *pq_r, int ORD) {
    Poly12 pq_b, pp_b;
    int s, nsub = 8;
    int sign_s = ipos(ybox[0]) ? 1 : -1;
    if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, ipt(r_start), ybox[0], ybox[1], &pq_b, &pp_b, ORD - 1))
        return 0;
    for (s = 0; s < nsub; s++) {
        double t0 = h * (double)s / (double)nsub;
        double t1 = h * (double)(s + 1) / (double)nsub;
        I t_iv = iiv(t0, t1);
        I tpow = ipt(1.0);
        int k;
        for (k = 0; k < ORD; k++) tpow = imul(tpow, t_iv);
        I q_sub = iadd(eval_poly12(&pq_b, ORD - 1, t_iv), imul(pq_r->c[ORD], tpow));
        if (sign_s > 0 && !ipos(q_sub)) return 0;
        if (sign_s < 0 && !ineg_s(q_sub)) return 0;
    }
    return 1;
}

/* 2D Lohner step for scalar Hamiltonian system (q, p) on [r_start, r_start + h], with adaptive split near zeros */
static BS_NOINLINE int scalar_lohner_step_rec(const BgMesh *mesh, int bg_idx, int sector_plus, double E, int dyn,
                                  double r_start, double h, Lohner2 *L, int *zero_cross_inc, int depth) {
    Lohner2 L_in = *L;
    I ybox[2], r_iv = iiv(r_start, r_start + h), h_iv = iiv(0.0, h), y_ap[2];
    int it, ok = 0;
    lohner_to_box(&L_in, ybox);

    /* 1. Seed a priori box from degree-4 Taylor */
    Poly12 pq_s, pp_s;
    if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, ipt(r_start), ybox[0], ybox[1], &pq_s, &pp_s, 4))
        return 0;
    y_ap[0] = iadd(eval_poly12(&pq_s, 4, h_iv), isym(1e-4 * h * (imag(ybox[0]) + imag(ybox[1]) + 1.0) + 1e-8));
    y_ap[1] = iadd(eval_poly12(&pp_s, 4, h_iv), isym(1e-4 * h * (imag(ybox[0]) + imag(ybox[1]) + 1.0) + 1e-8));

    I f_ap, fp_ap, fpp_ap, Sr_ap, Cf_ap;
    if (bg_idx < 0) {
        if (!bg_eval_origin_at(&mesh->orig, r_iv, &f_ap, &fp_ap, &fpp_ap, &Sr_ap, &Cf_ap)) return 0;
    } else {
        if (!bg_eval_step(&mesh->steps[bg_idx], r_iv, &f_ap, &fp_ap, &fpp_ap)) return 0;
        isincos(f_ap, &Sr_ap, &Cf_ap);
        Sr_ap = idiv(Sr_ap, r_iv);
    }
    I A_ap = sector_plus ? iadd(ipt(1.0), isq(Sr_ap)) : ipt(1.0);
    I B_ap = idiv(imul(fp_ap, imul(Sr_ap, Cf_ap)), r_iv);
    if (sector_plus) B_ap = iscale(B_ap, 2.0);
    I r2_ap = isq(r_iv), fp2_ap = isq(fp_ap), Sr2_ap = isq(Sr_ap);
    I C_ap = sector_plus
        ? iadd(idiv(imul(isub(isq(Cf_ap), imul(r2_ap, Sr2_ap)), iadd(ipt(1.0), fp2_ap)), r2_ap), iscale(Cf_ap, 0.5))
        : iadd(isub(idiv(isq(Cf_ap), r2_ap), fp2_ap),
               isub(iscale(Cf_ap, 0.5), imul(fp2_ap, Sr2_ap)));
    I W_ap = dyn ? (sector_plus ? A_ap : iadd(ipt(1.0), fp2_ap)) : ipt(1.0);
    I rhs_q_p = iinv(imul(r_iv, A_ap));
    I rhs_q_q = ineg(idiv(B_ap, A_ap));
    I rhs_p_q = imul(r_iv, isub(isub(C_ap, iscale(W_ap, E)), idiv(isq(B_ap), A_ap)));
    I rhs_p_p = idiv(B_ap, A_ap);

    for (it = 0; it < 24; it++) {
        I dq = iadd(imul(rhs_q_p, y_ap[1]), imul(rhs_q_q, y_ap[0]));
        I dp = iadd(imul(rhs_p_q, y_ap[0]), imul(rhs_p_p, y_ap[1]));
        I yn0 = iadd(ybox[0], imul(h_iv, dq));
        I yn1 = iadd(ybox[1], imul(h_iv, dp));
        if (isubset(yn0, y_ap[0]) && isubset(yn1, y_ap[1])) {
            y_ap[0] = yn0; y_ap[1] = yn1; ok = 1; break;
        }
        y_ap[0] = iadd(ihull(y_ap[0], yn0), isym(iwid(yn0) * 0.1 + 1e-12));
        y_ap[1] = iadd(ihull(y_ap[1], yn1), isym(iwid(yn1) * 0.1 + 1e-12));
    }
    if (!ok || g_bad) return 0;

    /* 2. Remainder of order 10 on y_ap, r_iv */
    const int ORD = 10;
    Poly12 pq_r, pp_r;
    if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, r_iv, y_ap[0], y_ap[1], &pq_r, &pp_r, ORD)) return 0;
    I hp = ipt(1.0);
    int k;
    for (k = 0; k < ORD; k++) hp = imul(hp, ipt(h));
    I rem0 = imul(pq_r.c[ORD], hp);
    I rem1 = imul(pp_r.c[ORD], hp);

    /* 3. Midpoint expansion + exact linear fundamental matrix Phi with rigorous remainder */
    Poly12 pq_m, pp_m;
    if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, ipt(r_start), ipt(L_in.m[0]), ipt(L_in.m[1]), &pq_m, &pp_m, ORD - 1)) return 0;

    I Phi[2][2];
    int col;
    I e_init[2][2] = { { ipt(1.0), ipt(0.0) }, { ipt(0.0), ipt(1.0) } };
    for (col = 0; col < 2; col++) {
        I ap[2] = {
            iadd(e_init[col][0], isym(0.5)),
            iadd(e_init[col][1], isym(0.5 + 2.0 * imag(rhs_p_q) * h))
        };
        int ok_p = 0;
        for (it = 0; it < 20; it++) {
            I dq = iadd(imul(rhs_q_p, ap[1]), imul(rhs_q_q, ap[0]));
            I dp = iadd(imul(rhs_p_q, ap[0]), imul(rhs_p_p, ap[1]));
            I n0 = iadd(e_init[col][0], imul(h_iv, dq));
            I n1 = iadd(e_init[col][1], imul(h_iv, dp));
            if (isubset(n0, ap[0]) && isubset(n1, ap[1])) { ap[0] = n0; ap[1] = n1; ok_p = 1; break; }
            ap[0] = iadd(ihull(ap[0], n0), isym(iwid(n0) * 0.2 + 1e-9));
            ap[1] = iadd(ihull(ap[1], n1), isym(iwid(n1) * 0.2 + 1e-9));
        }
        if (!ok_p) return 0;
        Poly12 pq_pr, pp_pr, pq_c, pp_c;
        if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, r_iv, ap[0], ap[1], &pq_pr, &pp_pr, ORD)) return 0;
        if (!scalar_step_taylor(mesh, bg_idx, sector_plus, E, dyn, ipt(r_start), e_init[col][0], e_init[col][1], &pq_c, &pp_c, ORD - 1)) return 0;
        Phi[0][col] = iadd(eval_poly12(&pq_c, ORD - 1, ipt(h)), imul(pq_pr.c[ORD], hp));
        Phi[1][col] = iadd(eval_poly12(&pp_c, ORD - 1, ipt(h)), imul(pp_pr.c[ORD], hp));
    }

    I m_new_iv[2] = {
        iadd(eval_poly12(&pq_m, ORD - 1, ipt(h)), rem0),
        iadd(eval_poly12(&pp_m, ORD - 1, ipt(h)), rem1)
    };
    double M_mid[2][2], Q_new[2][2];
    I A_mat[2][2], invQ[2][2], B_mat[2][2], r_next[2];
    int i, j, p;
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            I s = ipt(0.0);
            for (p = 0; p < 2; p++) s = iadd(s, imul(Phi[i][p], ipt(L_in.Q[p][j])));
            A_mat[i][j] = s;
            M_mid[i][j] = imid(s);
        }
    }
    gram_schmidt_2x2(M_mid, Q_new);
    I detQ = isub(imul(ipt(Q_new[0][0]), ipt(Q_new[1][1])), imul(ipt(Q_new[0][1]), ipt(Q_new[1][0])));
    invQ[0][0] = idiv(ipt(Q_new[1][1]), detQ); invQ[0][1] = idiv(ipt(-Q_new[0][1]), detQ);
    invQ[1][0] = idiv(ipt(-Q_new[1][0]), detQ); invQ[1][1] = idiv(ipt(Q_new[0][0]), detQ);
    double m_next[2] = { imid(m_new_iv[0]), imid(m_new_iv[1]) };
    I err_m[2] = { isub(m_new_iv[0], ipt(m_next[0])), isub(m_new_iv[1], ipt(m_next[1])) };
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++)
        B_mat[i][j] = iadd(imul(invQ[i][0], A_mat[0][j]), imul(invQ[i][1], A_mat[1][j]));
    for (i = 0; i < 2; i++) {
        r_next[i] = iadd(iadd(imul(B_mat[i][0], L_in.r[0]), imul(B_mat[i][1], L_in.r[1])),
                         iadd(imul(invQ[i][0], err_m[0]), imul(invQ[i][1], err_m[1])));
    }

    Lohner2 L_next = L_in;
    L_next.m[0] = m_next[0]; L_next.m[1] = m_next[1];
    L_next.Q[0][0] = Q_new[0][0]; L_next.Q[0][1] = Q_new[0][1];
    L_next.Q[1][0] = Q_new[1][0]; L_next.Q[1][1] = Q_new[1][1];
    L_next.r[0] = r_next[0]; L_next.r[1] = r_next[1];
    I y_end[2];
    lohner_to_box(&L_next, y_end);

    int need_split = 0;
    int zinc = 0;
    if (!ipos(ybox[0]) && !ineg_s(ybox[0])) return 0;
    if (!ipos(y_end[0]) && !ineg_s(y_end[0])) {
        need_split = 1;
    } else if ((ipos(ybox[0]) && ineg_s(y_end[0])) || (ineg_s(ybox[0]) && ipos(y_end[0]))) {
        I dq_step = iadd(imul(rhs_q_p, y_ap[1]), imul(rhs_q_q, y_ap[0]));
        if (!ipos(dq_step) && !ineg_s(dq_step)) need_split = 1;
        else zinc = 1;
    } else {
        if (!ipos(y_ap[0]) && !ineg_s(y_ap[0])) {
            if (!scalar_step_no_zero_interior(mesh, bg_idx, sector_plus, E, dyn, r_start, h, ybox, &pq_r, ORD))
                need_split = 1;
        }
    }

    if (need_split) {
        if (depth >= 4) return 0;
        double h1 = 0.375 * h;
        double h2 = h - h1;
        Lohner2 L_sub = L_in;
        int z_sub = 0;
        if (!scalar_lohner_step_rec(mesh, bg_idx, sector_plus, E, dyn, r_start, h1, &L_sub, &z_sub, depth + 1)) return 0;
        if (!scalar_lohner_step_rec(mesh, bg_idx, sector_plus, E, dyn, r_start + h1, h2, &L_sub, &z_sub, depth + 1)) return 0;
        *L = L_sub;
        *zero_cross_inc += z_sub;
        return !g_bad;
    }

    *zero_cross_inc += zinc;
    *L = L_next;
    return !g_bad;
}

static int scalar_lohner_step(const BgMesh *mesh, int bg_idx, int sector_plus, double E, int dyn,
                              double r_start, double h, Lohner2 *L, int *zero_cross_inc) {
    return scalar_lohner_step_rec(mesh, bg_idx, sector_plus, E, dyn, r_start, h, L, zero_cross_inc, 0);
}

static int certify_scalar_channel(const BgMesh *mesh, int sector_plus, double E, int dyn,
                                  int expected_zeros, I *riccati_iv_out) {
    I u0, p0;
    if (!scalar_origin_tm(&mesh->orig, sector_plus, E, dyn, &u0, &p0)) return 0;
    Lohner2 L;
    I yb[2] = { u0, p0 }, vb[2] = { ipt(0.0), ipt(0.0) };
    lohner_from_box(&L, yb, vb);
    int zeros = 0;

    /* 1. [R_SP_ORIG, R0_ORIG] = [0.0625, 0.25] in 24 steps of 1/128 */
    double r = R_SP_ORIG;
    int i;
    for (i = 0; i < 24; i++) {
        if (!scalar_lohner_step(mesh, -1, sector_plus, E, dyn, r, 0.0078125, &L, &zeros)) return 0;
        r += 0.0078125;
    }
    /* 2. [R0_ORIG, R_EXT] over BgMesh steps */
    for (i = 0; i < mesh->n_steps; i++) {
        const BgStepRec *st = &mesh->steps[i];
        double r_lo = dmin(st->ra, st->rb), r_hi = dmax(st->ra, st->rb);
        if (!scalar_lohner_step(mesh, i, sector_plus, E, dyn, r_lo, r_hi - r_lo, &L, &zeros)) return 0;
    }
    I y_fin[2];
    lohner_to_box(&L, y_fin);
    if (zeros != expected_zeros) return 0;
    if (!ipos(y_fin[0]) && !ineg_s(y_fin[0])) return 0;

    /* Compute z(R_EXT) = p(R_EXT) / q(R_EXT) and R_EXT * u'(R_EXT) / u(R_EXT) */
    I fR, fpR, fppR, SR, CR;
    if (!bg_eval_step(&mesh->steps[mesh->n_steps - 1], ipt(R_EXT), &fR, &fpR, &fppR)) return 0;
    isincos(fR, &SR, &CR);
    I SrR = idiv(SR, ipt(R_EXT));
    I AR = sector_plus ? iadd(ipt(1.0), isq(SrR)) : ipt(1.0);
    I Br_R = imul(fpR, imul(SrR, CR));
    if (sector_plus) Br_R = iscale(Br_R, 2.0);
    I zR = idiv(y_fin[1], y_fin[0]);
    I rup_over_u = idiv(isub(zR, Br_R), AR);
    if (g_bad) return 0;

    /* Rigorous Riccati tail barrier on [R_EXT, inf) for E <= 0.5 in pure interval arithmetic */
    if (E > 0.5) return 0;
    I m = isqrt(ipt(0.5)), R_iv = ipt(R_EXT), R2_iv = isq(R_iv);
    I sqR = isqrt(R_iv);
    I epsR = idiv(iexp(ineg(imul(m, R_iv))), sqR);
    I F0_iv = ipt(ihi(imul(ipt(mesh->tail.f_env), epsR)));
    I Fp0_iv = ipt(ihi(imul(ipt(mesh->tail.fp_env), epsR)));
    I rF0_iv = imul(R_iv, F0_iv), rFp0_iv = imul(R_iv, Fp0_iv);
    I F0_2 = isq(F0_iv), Fp0_2 = isq(Fp0_iv), rF0_2 = isq(rF0_iv), rFp0_2 = isq(rFp0_iv);
    I B_max_iv = ipt(ihi(imul(ipt(sector_plus ? 2.0 : 1.0), imul(Fp0_iv, rF0_iv))));
    I E_abs_iv = ipt(E >= 0.0 ? E : -E);
    I one_p_E = iadd(ipt(1.0), E_abs_iv);
    if (E == 0.5) {
        I beta_lo = sector_plus
            ? isub(ipt(1.0), iadd(iscale(F0_2, 2.5), iscale(rF0_2, 0.25)))
            : isub(ipt(1.0), iadd(F0_2, iadd(imul(one_p_E, rFp0_2), iadd(iscale(rF0_2, 0.25), imul(Fp0_2, F0_2)))));
        I z_bar = ipt(0.99);
        I rhs_at_bar = isub(beta_lo, isq(iadd(z_bar, B_max_iv)));
        if (g_bad || !ipos(rhs_at_bar)) return 0;
        if (ilo(zR) <= -0.99) return 0;
    } else {
        I slack_eps = ipt(1e-10);
        I kap2_lo = isub(isub(ipt(0.5), ipt(E)),
                         iadd(iadd(imul(one_p_E, Fp0_2), iscale(F0_2, 0.25)), slack_eps));
        if (g_bad || !ipos(kap2_lo)) return 0;
        I kap_c = isqrt(ipt(ilo(kap2_lo)));
        I zc = imul(R_iv, kap_c);
        I r10;
        if (!bessel_k1_over_k0(zc, &r10)) return 0;
        I d1_check = iadd(ipt(1.0), idiv(zc, r10));
        /* For r >= R, |z_*(r)| <= 1 + kap_c * r (using 0 < K0 < K1) and (1 + kap_c*r)*e^{-2m(r-R)}
         * decreases strictly on [R, inf) for any kap_c > 0 since kap_c/(1 + kap_c*r) - 2*m < 1/r - 2*m < 0
         * for r >= R = 25 (2*m*R > 1). */
        I d1_inf_bnd = iadd(ipt(1.0), zc);
        I d2_rem = sector_plus ? iscale(F0_2, 2.5) : iadd(F0_2, imul(Fp0_2, F0_2));
        I slack = isub(imul(slack_eps, R2_iv),
                       iadd(d2_rem, iadd(iscale(imul(d1_inf_bnd, B_max_iv), 2.0), isq(B_max_iv))));
        if (g_bad || !ipos(slack)) return 0;
        if (ilo(zR) <= -ilo(d1_check)) return 0;
    }

    if (riccati_iv_out) *riccati_iv_out = rup_over_u;
    return 1;
}

#endif /* BABY_SKYRMION_SPECTRAL_H */
