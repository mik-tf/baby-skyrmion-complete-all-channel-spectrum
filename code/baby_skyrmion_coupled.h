/* baby_skyrmion_coupled.h
 *
 * Coupled 2x2 radial-angular spectral certification for k = 1, 2, 3:
 *   - Coupled origin TM + removable-singularity / Jordan-resonance contraction
 *   - 4D Hamiltonian AD-Taylor + 4D Lohner QR integrator (per-step Phi)
 *   - Exterior DtN enclosures D_ext^- and D_ext^+ on [R_EXT, inf)
 *   - Check 3: k = 2, 3 at E = m^2 = 1/2 (dyn => L^2), min eig > 0
 *   - Check 4: k = 1 2-segment Schur complement at R_SPLIT = 1.5, R_EXT = 25.0:
 *       * E = -1e-4 (L^2): n_neg = 0 (min ev > 0)
 *       * E = +1e-4 (L^2): n_neg = 1 (Morse index = 0 & 2D translation kernel)
 *       * E = 0.5   (L^2): n_neg = 1 (0 bound states in (0, 1/2))
 *       * E_- = 0.49934625 (dyn): n_neg = 1
 *       * E_+ = 0.49934635 (dyn): n_neg = 2 (unique dipole doublet omega_{1,1}^2)
 *       * E = 0.5   (dyn): n_neg = 2 (0 bound states in [E_+, 1/2))
 */
#ifndef BABY_SKYRMION_COUPLED_H
#define BABY_SKYRMION_COUPLED_H

#include "baby_skyrmion_spectral.h"

/* ==================== STM / STM2 Exact s-Split Taylor Models ==================== */

typedef struct {
    I c0, c1;
    TM r2; /* represents c0 + c1*s + s^2 * r2(s) on [0, smax] */
} STM2;

static STM2 stm2_const(I c0, double smax) {
    STM2 r; r.c0 = c0; r.c1 = ipt(0.0); r.r2 = tm_zero(smax); return r;
}

static STM2 stm2_add(STM2 a, STM2 b) {
    STM2 r; r.c0 = iadd(a.c0, b.c0); r.c1 = iadd(a.c1, b.c1); r.r2 = tm_add(a.r2, b.r2); return r;
}

static STM2 stm2_sub(STM2 a, STM2 b) {
    STM2 r; r.c0 = isub(a.c0, b.c0); r.c1 = isub(a.c1, b.c1); r.r2 = tm_sub(a.r2, b.r2); return r;
}

static STM2 stm2_neg(STM2 a) {
    STM2 r; r.c0 = ineg(a.c0); r.c1 = ineg(a.c1); r.r2 = tm_neg(a.r2); return r;
}

static STM2 stm2_scale(STM2 a, I sc) {
    STM2 r; r.c0 = imul(a.c0, sc); r.c1 = imul(a.c1, sc); r.r2 = tm_scale(a.r2, sc); return r;
}

static STM2 stm2_mul(STM2 a, STM2 b) {
    STM2 r;
    double smax = a.r2.s_max;
    TM s_tm = tm_s(smax);
    TM s2_tm = tm_mul(s_tm, s_tm);
    r.c0 = imul(a.c0, b.c0);
    r.c1 = iadd(imul(a.c0, b.c1), imul(a.c1, b.c0));
    TM lin_cross = tm_add(tm_scale(b.r2, a.c1), tm_scale(a.r2, b.c1));
    r.r2 = tm_add(tm_add(tm_scale(b.r2, a.c0), tm_scale(a.r2, b.c0)),
                  tm_add(tm_const(imul(a.c1, b.c1), smax),
                         tm_add(tm_mul(s_tm, lin_cross), tm_mul(s2_tm, tm_mul(a.r2, b.r2)))));
    return r;
}

static TM stm2_to_tm(STM2 a) {
    double smax = a.r2.s_max;
    TM s_tm = tm_s(smax);
    TM s2_tm = tm_mul(s_tm, s_tm);
    return tm_add(tm_const(a.c0, smax), tm_add(tm_scale(s_tm, a.c1), tm_mul(s2_tm, a.r2)));
}

/* Return c1 + s * r2(s) = (a(s) - c0) / s without remainder division */
static TM stm2_div_s_tail(STM2 a) {
    double smax = a.r2.s_max;
    return tm_add(tm_const(a.c1, smax), tm_mul(tm_s(smax), a.r2));
}

static STM2 stm2_inv(STM2 a) {
    STM2 r;
    double smax = a.r2.s_max;
    TM s_tm = tm_s(smax);
    TM A_tm = stm2_to_tm(a);
    TM invA = tm_inv(A_tm);
    I inv0 = iinv(a.c0);
    I inv0_2 = isq(inv0);
    r.c0 = inv0;
    r.c1 = ineg(imul(a.c1, inv0_2));
    TM num = tm_sub(tm_const(isq(a.c1), smax), tm_scale(a.r2, a.c0));
    num = tm_add(num, tm_mul(s_tm, tm_scale(a.r2, a.c1)));
    r.r2 = tm_scale(tm_mul(num, invA), inv0_2);
    return r;
}

/* Solves 4*s*z1_s + 12*z1 = -f1 => z1 = -1/4 * int_0^1 tau^2 f1(tau*s) dtau */
static TM tm_avg3_div4_neg(TM f1) {
    TM r = tm_zero(f1.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = ineg(idiv(f1.c[i], ipt(4.0 * (double)(i + 3))));
    r.rem = ineg(idiv(f1.rem, ipt(12.0)));
    return r;
}

/* Compute int_0^1 tau * z1(tau*s) dtau */
static TM tm_avg_tau(TM z1) {
    TM r = tm_zero(z1.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = idiv(z1.c[i], ipt((double)(i + 2)));
    r.rem = idiv(z1.rem, ipt(2.0));
    return r;
}

/* Solves 2*s*w_s + 2*mu*w = a(s) for mu >= 1 */
static TM tm_avg_mu(TM a, double mu) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = idiv(a.c[i], ipt(2.0 * (mu + (double)i)));
    r.rem = idiv(a.rem, ipt(2.0 * mu));
    return r;
}

static STM2 stm2_series_of_q2(STM2 q2, I c0, I c1, const I tail_c[6], I tail_rem) {
    TM q2_tm = stm2_to_tm(q2);
    TM x1 = stm2_div_s_tail(q2); /* q2 = s * x1(s) because q2.c0 = 0 */
    TM tail_tm = tm_alt_series(q2_tm, tail_c, 6, tail_rem);
    STM2 out;
    out.c0 = c0;
    out.c1 = imul(q2.c1, c1);
    out.r2 = tm_add(tm_scale(q2.r2, c1), tm_mul(tm_mul(x1, x1), tail_tm));
    return out;
}

/* Build STM2 origin background (Sr, fp, Cf) on [0, S_SP_ORIG] via z(s) = d + s*z1(s) contraction */
static BS_NOINLINE int coupled_bg_origin_stm2(I c_iv, STM2 *Sr_out, STM2 *fp_out, STM2 *Cf_out) {
    double smax = S_SP_ORIG;
    I c2 = isq(c_iv), c4 = isq(c2);
    I d_iv = idiv(imul(c_iv, isub(isub(iscale(c4, 2.0), iscale(c2, 4.0)), ipt(3.0))),
                  iscale(iadd(c2, ipt(1.0)), 48.0));
    STM2 s_stm = { ipt(0.0), ipt(1.0), tm_zero(smax) };
    TM s_tm = tm_s(smax);
    TM z1 = tm_zero(smax);

    const I t_S1[6] = {
        idiv(ipt(1.0), ipt(120.0)),
        idiv(ipt(-1.0), ipt(5040.0)),
        idiv(ipt(1.0), ipt(362880.0)),
        idiv(ipt(-1.0), ipt(39916800.0)),
        idiv(ipt(1.0), ipt(6227020800.0)),
        idiv(ipt(-1.0), ipt(1307674368000.0))
    };
    const I t_C0[6] = {
        idiv(ipt(1.0), ipt(24.0)),
        idiv(ipt(-1.0), ipt(720.0)),
        idiv(ipt(1.0), ipt(40320.0)),
        idiv(ipt(-1.0), ipt(3628800.0)),
        idiv(ipt(1.0), ipt(479001600.0)),
        idiv(ipt(-1.0), ipt(87178291200.0))
    };
    const I t_D1[6] = {
        idiv(ipt(64.0), ipt(5040.0)),
        idiv(ipt(-256.0), ipt(362880.0)),
        idiv(ipt(1024.0), ipt(39916800.0)),
        idiv(ipt(-4096.0), ipt(6227020800.0)),
        idiv(ipt(16384.0), ipt(1307674368000.0)),
        idiv(ipt(-65536.0), ipt(355687428096000.0))
    };
    const I t_D2[6] = {
        idiv(ipt(-6.0), ipt(5040.0)),
        idiv(ipt(8.0), ipt(362880.0)),
        idiv(ipt(-10.0), ipt(39916800.0)),
        idiv(ipt(12.0), ipt(6227020800.0)),
        idiv(ipt(-14.0), ipt(1307674368000.0)),
        idiv(ipt(16.0), ipt(355687428096000.0))
    };
    const I r_S1 = idiv(ipt(1.0), ipt(355687428096000.0));
    const I r_C0 = idiv(ipt(1.0), ipt(20922789888000.0));
    const I r_D1 = idiv(ipt(262144.0), ipt(1.21645100408832e17));
    const I r_D2 = idiv(ipt(18.0), ipt(1.21645100408832e17));
    const I c_m1_6 = idiv(ipt(-1.0), ipt(6.0));
    const I c_m1_2 = ipt(-0.5);
    const I c_d1_0 = idiv(ipt(4.0), ipt(6.0));
    const I c_d1_1 = idiv(ipt(-16.0), ipt(120.0));
    const I c_d2_0 = idiv(ipt(-2.0), ipt(6.0));
    const I c_d2_1 = idiv(ipt(4.0), ipt(120.0));

    int it, k, ok = 0;
    STM2 u_st, Sr_st;
    for (it = 0; it < 14; it++) {
        if (it == 6) {
            z1.rem = isym(1e-7);
        }
        u_st.c0 = c_iv; u_st.c1 = d_iv; u_st.r2 = tm_avg_tau(z1);
        STM2 u2 = stm2_mul(u_st, u_st);
        STM2 q2 = stm2_mul(s_stm, u2);
        STM2 S1 = stm2_series_of_q2(q2, ipt(1.0), c_m1_6, t_S1, r_S1);
        STM2 C0 = stm2_series_of_q2(q2, ipt(1.0), c_m1_2, t_C0, r_C0);
        STM2 D1 = stm2_series_of_q2(q2, c_d1_0,   c_d1_1, t_D1, r_D1);
        STM2 D2 = stm2_series_of_q2(q2, c_d2_0,   c_d2_1, t_D2, r_D2);

        Sr_st = stm2_mul(u_st, S1);
        STM2 z_st = { d_iv, ipt(0.0), tm_zero(smax) };
        /* z = d + s*z1 as STM2 */
        z_st.c0 = d_iv; z_st.c1 = ipt(0.0);
        /* wait: z1 is TM, so z = d + s * z1 -> c0 = d, s*z1 = c1*s + s^2*z1_tail? Easier: z(s) as STM2 has z = d + s*(z1_0 + ...), or keep z_stm = {d, z1.c[0], ...}: actually z only multiplies O(s) terms (C0 - S1) and s*z^2! */
        TM z_tm = tm_add(tm_const(d_iv, smax), tm_mul(s_tm, z1));
        z_st.c0 = d_iv; z_st.c1 = z1.c[0]; /* only used if we need O(s) from z, wait: z1.rem isn't O(s) unless we avoid z_st.c1! Instead put z = d + s*z1 directly inside TM after cancelling c0! */
        (void)z_st;

        STM2 denom = stm2_add(stm2_const(ipt(1.0), smax), stm2_mul(Sr_st, Sr_st));
        STM2 inv_den = stm2_inv(denom);
        /* bg_t1 = 4 * u2 * S1 * (C0 - S1) * z. Notice C0 - S1 has c0 = 0! So (C0 - S1) * z has c0 = 0 and c1 = (-1/2 + 1/6)*c2 * d! */
        STM2 C0mS1 = stm2_sub(C0, S1);
        TM t1_div_s = tm_mul(tm_scale(stm2_to_tm(stm2_mul(u2, S1)), ipt(4.0)),
                             tm_mul(stm2_div_s_tail(C0mS1), z_tm));
        /* bg_t2 = 4 * s * z^2 * u * S1 * C0 -> explicitly O(s)! */
        TM t2_div_s = tm_scale(tm_mul(tm_mul(z_tm, z_tm), stm2_to_tm(stm2_mul(u_st, stm2_mul(S1, C0)))), ipt(4.0));
        /* bg_t3 = u^3 * (D1 + u2*S1*D2) and bg_t4 = 0.5 * u * S1 */
        STM2 t3_st = stm2_mul(stm2_mul(u2, u_st), stm2_add(D1, stm2_mul(u2, stm2_mul(S1, D2))));
        STM2 t4_st = stm2_scale(Sr_st, ipt(0.5));
        STM2 t34 = stm2_add(t3_st, t4_st);
        /* R_orig / denom = (t34 + s * (t1_div_s + t2_div_s)) * inv_den */
        STM2 t12_st = { ipt(0.0), ipt(0.0), tm_zero(smax) };
        TM t12 = tm_add(t1_div_s, t2_div_s);
        (void)t12_st;
        /* Full STM2: (t34 * inv_den).c1 + s*(t34*inv_den).r2 + t12 * inv_den_tm */
        STM2 r34 = stm2_mul(t34, inv_den);
        TM rhs_div_s = tm_add(stm2_div_s_tail(r34), tm_mul(t12, stm2_to_tm(inv_den)));
        TM z1_new = tm_avg3_div4_neg(rhs_div_s);
        if (g_bad) return 0;
        if (it >= 6) {
            int sub = isubset(z1_new.rem, z1.rem);
            for (k = 0; k <= TM_DEG; k++) if (!isubset(z1_new.c[k], z1.c[k])) sub = 0;
            if (sub && it >= 8) { z1 = z1_new; ok = 1; break; }
            z1 = z1_new;
            for (k = 0; k <= TM_DEG; k++) z1.c[k] = iadd(z1.c[k], isym(1e-13));
            z1.rem = iadd(z1.rem, isym(1e-13));
        } else {
            z1 = z1_new;
            z1.rem = ipt(0.0);
        }
    }
    if (!ok || g_bad) return 0;

    u_st.c0 = c_iv; u_st.c1 = d_iv; u_st.r2 = tm_avg_tau(z1);
    STM2 u2 = stm2_mul(u_st, u_st);
    STM2 q2 = stm2_mul(s_stm, u2);
    STM2 S1 = stm2_series_of_q2(q2, ipt(1.0), c_m1_6, t_S1, r_S1);
    STM2 C0 = stm2_series_of_q2(q2, ipt(1.0), c_m1_2, t_C0, r_C0);
    *Sr_out = stm2_mul(u_st, S1);
    *Cf_out = stm2_neg(C0);
    /* fp(s) = -u(s) - 2*s*z(s) = -c - 3*d*s + s^2 * (-u2 - 2*z1) */
    fp_out->c0 = ineg(c_iv);
    fp_out->c1 = iscale(d_iv, -3.0);
    fp_out->r2 = tm_neg(tm_add(u_st.r2, tm_scale(z1, ipt(2.0))));
    return !g_bad;
}

/* Compute coupled origin basis (Q0_end, P0_end) at R_SP_ORIG and verify det Q0(r)/r^{2k} > 0 on [0, R_SP_ORIG] */
static BS_NOINLINE int coupled_origin_tm(const BgOrigin *orig, int k_ang, double E, int dyn,
                                         I Q0_end[2][2], I P0_end[2][2]) {
    double smax = S_SP_ORIG;
    STM2 Sr, fp, Cf;
    if (!coupled_bg_origin_stm2(orig->c_iv, &Sr, &fp, &Cf)) return 0;

    I c = orig->c_iv;
    I c2 = isq(c), c4 = isq(c2);
    I cm1 = isub(c2, ipt(1.0)), cp1 = iadd(c2, ipt(1.0));
    I k_iv = ipt((double)k_ang);
    I E_iv = ipt(E);
    STM2 s_stm = { ipt(0.0), ipt(1.0), tm_zero(smax) };
    STM2 one_stm = stm2_const(ipt(1.0), smax);

    /* Build 4x4 smooth operator M(s) in STM2 */
    STM2 Sr2 = stm2_mul(Sr, Sr);
    STM2 Cf2 = stm2_mul(Cf, Cf);
    STM2 fp2 = stm2_mul(fp, fp);
    STM2 A_uu = stm2_add(one_stm, Sr2);
    STM2 invA = stm2_inv(A_uu);
    STM2 fpSr = stm2_mul(fp, Sr);
    STM2 fpSrCf = stm2_mul(fpSr, Cf);
    STM2 rBuu = stm2_scale(fpSrCf, ipt(2.0));
    STM2 rBvv = fpSrCf;
    STM2 rBuv = stm2_scale(fpSr, ipt(2.0 * (double)k_ang));
    STM2 rBvu = stm2_scale(fpSr, k_iv);

    STM2 sSr2 = stm2_mul(s_stm, Sr2);
    STM2 sfp2 = stm2_mul(s_stm, fp2);
    STM2 hm2sCf = stm2_scale(stm2_mul(s_stm, Cf), ipt(0.5));
    STM2 Cf2_m_sSr2 = stm2_sub(Cf2, sSr2);
    STM2 k2_stm = stm2_const(isq(k_iv), smax);

    STM2 r2Cuu = stm2_add(stm2_add(k2_stm, Cf2_m_sSr2),
                          stm2_add(hm2sCf, stm2_mul(fp2, Cf2_m_sSr2)));
    STM2 r2Cvv = stm2_add(stm2_sub(stm2_add(k2_stm, Cf2), sfp2),
                          stm2_add(hm2sCf, stm2_mul(fp2, stm2_sub(k2_stm, sSr2))));
    STM2 r2Cuv = stm2_mul(Cf, stm2_add(stm2_const(ipt(2.0 * (double)k_ang), smax), stm2_scale(fp2, k_iv)));
    STM2 r2Wu = dyn ? stm2_mul(s_stm, A_uu) : s_stm;
    STM2 r2Wv = dyn ? stm2_mul(s_stm, stm2_add(one_stm, fp2)) : s_stm;

    STM2 r2C_EW[2][2];
    r2C_EW[0][0] = stm2_sub(r2Cuu, stm2_scale(r2Wu, E_iv));
    r2C_EW[0][1] = r2Cuv;
    r2C_EW[1][0] = r2Cuv;
    r2C_EW[1][1] = stm2_sub(r2Cvv, stm2_scale(r2Wv, E_iv));

    /* Compute M_stm[4][4]:
     * top-left = -A^{-1} rB, top-right = A^{-1},
     * bot-left = r2C_EW - rB^T A^{-1} rB, bot-right = rB^T A^{-1} */
    STM2 M[4][4];
    M[0][0] = stm2_neg(stm2_mul(invA, rBuu)); M[0][1] = stm2_neg(stm2_mul(invA, rBuv));
    M[0][2] = invA;                           M[0][3] = stm2_const(ipt(0.0), smax);
    M[1][0] = stm2_neg(rBvu);                 M[1][1] = stm2_neg(rBvv);
    M[1][2] = stm2_const(ipt(0.0), smax);     M[1][3] = one_stm;

    M[2][2] = stm2_mul(rBuu, invA); M[2][3] = rBvu;
    M[3][2] = stm2_mul(rBuv, invA); M[3][3] = rBvv;

    M[2][0] = stm2_sub(r2C_EW[0][0], stm2_add(stm2_mul(stm2_mul(rBuu, rBuu), invA), stm2_mul(rBvu, rBvu)));
    M[2][1] = stm2_sub(r2C_EW[0][1], stm2_add(stm2_mul(stm2_mul(rBuu, rBuv), invA), stm2_mul(rBvu, rBvv)));
    M[3][0] = stm2_sub(r2C_EW[1][0], stm2_add(stm2_mul(stm2_mul(rBuv, rBuu), invA), stm2_mul(rBvv, rBvu)));
    M[3][1] = stm2_sub(r2C_EW[1][1], stm2_add(stm2_mul(stm2_mul(rBuv, rBuv), invA), stm2_mul(rBvv, rBvv)));

    /* Exact algebraic Jordan / eigenbasis P and Pinv at s = 0 */
    I P[4][4], Pinv[4][4];
    I d0 = isub(isub(isub(imul(c4, k_iv), iscale(c4, 2.0)), imul(c2, k_iv)), iadd(iscale(c2, 4.0), ipt(2.0)));
    I kp1 = ipt((double)(k_ang + 1));
    I den0 = imul(kp1, d0);
    I num_p3 = iadd(isub(imul(c4, k_iv), imul(c2, k_iv)), iadd(iscale(c2, 6.0), ipt(2.0)));
    /* Col 0: lam = k+1 */
    P[0][0] = idiv(ineg(isub(imul(c2, k_iv), ipt(2.0))), den0);
    P[1][0] = idiv(ineg(iadd(imul(c2, k_iv), iadd(iscale(c2, 2.0), ipt(2.0)))), den0);
    P[2][0] = idiv(num_p3, d0);
    P[3][0] = ipt(1.0);
    /* Col 1: lam = k-1 (normalized to [1, 1, (c2-1)(1-k), (c2-1)(1-k)]) */
    I p_1k = imul(cm1, ipt((double)(1 - k_ang)));
    P[0][1] = ipt(1.0); P[1][1] = ipt(1.0); P[2][1] = p_1k; P[3][1] = p_1k;

    /* Row 0 of Pinv (left eigenvector of k+1, valid for ALL k >= 1) */
    I den8 = iscale(cp1, 8.0);
    I fac0 = idiv(d0, den8);
    Pinv[0][0] = ineg(imul(imul(cm1, kp1), fac0));
    Pinv[0][1] = imul(imul(cm1, kp1), fac0);
    Pinv[0][2] = fac0;
    Pinv[0][3] = ineg(fac0);

    if (k_ang == 1) {
        I dA = iadd(c4, iadd(iscale(c2, 5.0), ipt(2.0)));
        I dB = iadd(c4, iadd(c2, ipt(2.0)));
        I c2p2 = iadd(c2, ipt(2.0));
        I den4 = iscale(cp1, 4.0);
        /* Col 2: generalized eigenvector for lam=0, Col 3: lam=-2 */
        P[0][2] = idiv(ineg(c2), c2p2);
        P[1][2] = ipt(0.0);
        P[2][2] = idiv(ineg(isub(isub(c4, iscale(c2, 3.0)), ipt(2.0))), c2p2);
        P[3][2] = idiv(dB, c2p2);
        I inv2cm1 = iinv(iscale(cm1, 2.0));
        P[0][3] = ineg(inv2cm1); P[1][3] = inv2cm1; P[2][3] = ipt(-1.0); P[3][3] = ipt(1.0);

        Pinv[1][0] = idiv(ineg(isub(isub(c4, iscale(c2, 3.0)), ipt(2.0))), den4);
        Pinv[1][1] = idiv(dB, den4);
        Pinv[1][2] = idiv(c2, den4);
        Pinv[1][3] = ipt(0.0);

        Pinv[2][0] = ipt(0.0); Pinv[2][1] = ipt(0.0);
        Pinv[2][2] = idiv(c2p2, den4); Pinv[2][3] = idiv(c2p2, den4);

        Pinv[3][0] = idiv(ineg(imul(cm1, dA)), den4);
        Pinv[3][1] = idiv(imul(cm1, dA), den4);
        Pinv[3][2] = idiv(ineg(imul(cm1, isub(c2, ipt(2.0)))), den8);
        Pinv[3][3] = idiv(ineg(imul(cm1, iadd(iscale(c2, 3.0), ipt(2.0)))), den8);
    } else {
        I km1 = ipt((double)(k_ang - 1));
        I d2 = iadd(isub(iadd(imul(c4, k_iv), iscale(c4, 2.0)), imul(c2, k_iv)), iadd(iscale(c2, 4.0), ipt(2.0)));
        I num_p2 = isub(isub(imul(c4, k_iv), imul(c2, k_iv)), iadd(iscale(c2, 6.0), ipt(2.0)));
        /* Col 2: lam = 1-k, Col 3: lam = -k-1 */
        P[0][2] = idiv(ineg(iadd(imul(c2, k_iv), ipt(2.0))), imul(km1, d2));
        P[1][2] = idiv(isub(imul(c2, k_iv), iadd(iscale(c2, 2.0), ipt(2.0))), imul(km1, d2));
        P[2][2] = idiv(ineg(num_p2), d2);
        P[3][2] = ipt(1.0);
        I inv_cm1_kp1 = iinv(imul(cm1, kp1));
        P[0][3] = ineg(inv_cm1_kp1); P[1][3] = inv_cm1_kp1; P[2][3] = ipt(-1.0); P[3][3] = ipt(1.0);

        Pinv[1][0] = ineg(idiv(num_p2, den8));
        Pinv[1][1] = idiv(d2, den8);
        Pinv[1][2] = idiv(iadd(imul(c2, k_iv), ipt(2.0)), imul(den8, km1));
        Pinv[1][3] = ineg(idiv(isub(imul(c2, k_iv), iadd(iscale(c2, 2.0), ipt(2.0))), imul(den8, km1)));

        I f2 = idiv(d2, den8);
        Pinv[2][0] = imul(imul(cm1, km1), f2);
        Pinv[2][1] = imul(imul(cm1, km1), f2);
        Pinv[2][2] = f2;
        Pinv[2][3] = f2;

        I f3 = idiv(cm1, den8);
        Pinv[3][0] = ineg(imul(imul(kp1, num_p3), f3));
        Pinv[3][1] = ineg(imul(imul(kp1, d0), f3));
        Pinv[3][2] = ineg(imul(isub(imul(c2, k_iv), ipt(2.0)), f3));
        Pinv[3][3] = ineg(imul(iadd(imul(c2, k_iv), iadd(iscale(c2, 2.0), ipt(2.0))), f3));
    }

    /* Extract M1_tm[4][4] = (M - M0)/s and M2_tm[4][4] = (M1 - M1(0))/s */
    TM M1[4][4], M2[4][4];
    int i, j, m;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            M1[i][j] = stm2_div_s_tail(M[i][j]);
            M2[i][j] = M[i][j].r2;
        }
    }

    /* Verify Pinv * P encloses I cleanly (sanity check on algebraic formula) */
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I s = ipt(0.0);
            for (m = 0; m < 4; m++) s = iadd(s, imul(Pinv[i][m], P[m][j]));
            if (imag(isub(s, ipt(i == j ? 1.0 : 0.0))) > 1e-8) return 0;
        }
    }

    /* Precompute A_mat[i][j] = (Pinv * M1 * P)[i][j] in TM once to eliminate iterative wrapping */
    TM A_mat[4][4];
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            TM acc = tm_zero(smax);
            for (int r = 0; r < 4; r++) {
                for (int q = 0; q < 4; q++) {
                    I wgt = imul(Pinv[i][r], P[q][j]);
                    acc = tm_add(acc, tm_scale(M1[r][q], wgt));
                }
            }
            A_mat[i][j] = acc;
        }
    }

    /* Solve for Basis 1 (b=0, a=k-1, v0=P[:,1]) and Basis 2 (b=1, a=k+1, v0=P[:,0]) */
    TM X_fin[2][4];
    TM s_tm = tm_s(smax);
    I s_all = iiv(0.0, smax);
    I A_rng[4][4];
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) A_rng[i][j] = tm_eval_range(&A_mat[i][j], s_all);

    for (int b = 0; b < 2; b++) {
        int col_v0 = (b == 0) ? 1 : 0;
        I v0[4];
        for (i = 0; i < 4; i++) v0[i] = P[i][col_v0];

        /* Precompute inhomogeneous forcing F_inh[4] = Pinv * M1 * v0, and F_res0 = (Pinv * M2 * v0)[0] */
        TM F1_v0[4], PM_1[4], PM_2_0 = tm_zero(smax);
        for (i = 0; i < 4; i++) {
            F1_v0[i] = tm_zero(smax);
            for (j = 0; j < 4; j++) F1_v0[i] = tm_add(F1_v0[i], tm_scale(M1[i][j], v0[j]));
        }
        for (i = 0; i < 4; i++) {
            PM_1[i] = tm_zero(smax);
            for (m = 0; m < 4; m++) PM_1[i] = tm_add(PM_1[i], tm_scale(F1_v0[m], Pinv[i][m]));
        }
        if (b == 0) {
            /* Verify exact algebraic cancellation (P^{-1} M_1(0) v_0)_0 = 0 inside interval enclosure */
            if (ilo(PM_1[0].c[0]) > 0.0 || ihi(PM_1[0].c[0]) < 0.0) return 0;
            TM F2_v0[4];
            for (i = 0; i < 4; i++) {
                F2_v0[i] = tm_zero(smax);
                for (j = 0; j < 4; j++) F2_v0[i] = tm_add(F2_v0[i], tm_scale(M2[i][j], v0[j]));
            }
            for (m = 0; m < 4; m++) PM_2_0 = tm_add(PM_2_0, tm_scale(F2_v0[m], Pinv[0][m]));
        }

        double mu[4];
        if (b == 0) {
            mu[0] = 0.0; mu[1] = 1.0; mu[2] = (double)(k_ang == 1 ? 1 : k_ang); mu[3] = (double)(k_ang + 1);
        } else {
            mu[0] = 1.0; mu[1] = 2.0; mu[2] = (double)(k_ang + 1); mu[3] = (double)(k_ang + 2);
        }

        /* Exact lower-triangular polynomial solve t = 0..TM_DEG (zero wrapping!) */
        TM W[4];
        for (i = 0; i < 4; i++) W[i] = tm_zero(smax);
        static const int ord[4] = { 3, 2, 1, 0 };
        for (int t = 0; t <= TM_DEG; t++) {
            for (int oi = 0; oi < 4; oi++) {
                int r = ord[oi];
                if (b == 0 && r == 0) {
                    if (t == 0) {
                        W[0].c[0] = ipt(0.0);
                    } else {
                        I rhs = PM_2_0.c[t - 1];
                        for (j = 0; j < 4; j++) {
                            for (int p = 0; p <= t - 1; p++) {
                                rhs = iadd(rhs, imul(A_mat[0][j].c[p], W[j].c[t - 1 - p]));
                            }
                        }
                        W[0].c[t] = idiv(rhs, ipt(2.0 * (double)t));
                    }
                } else {
                    I rhs = PM_1[r].c[t];
                    if (t > 0) {
                        for (j = 0; j < 4; j++) {
                            for (int p = 0; p <= t - 1; p++) {
                                rhs = iadd(rhs, imul(A_mat[r][j].c[p], W[j].c[t - 1 - p]));
                            }
                        }
                    }
                    if (k_ang == 1 && r == 1) rhs = iadd(rhs, W[2].c[t]);
                    W[r].c[t] = idiv(rhs, ipt(2.0 * (mu[r] + (double)t)));
                }
            }
        }

        /* Compute truncation + forcing polynomial remainder base_rem[4] once */
        I base_rem[4];
        for (int oi = 0; oi < 4; oi++) {
            int r = ord[oi];
            TM aw = tm_zero(smax);
            for (j = 0; j < 4; j++) aw = tm_add(aw, tm_mul(A_mat[r][j], W[j]));
            if (b == 0 && r == 0) {
                TM r0_div_s = tm_add(PM_2_0, aw);
                base_rem[0] = tm_scale(tm_int(r0_div_s, ipt(0.0)), ipt(0.5)).rem;
            } else {
                TM rhs = tm_add(PM_1[r], tm_mul(s_tm, aw));
                if (k_ang == 1 && r == 1) rhs = tm_add(rhs, W[2]);
                base_rem[r] = tm_avg_mu(rhs, mu[r]).rem;
            }
        }

        /* Contract the 4 scalar remainder intervals rem[0..3] */
        I rem[4] = { isym(1e-6), isym(1e-6), isym(1e-6), isym(1e-6) };
        int ok_b = 0;
        for (int it = 0; it < 12; it++) {
            I rem_new[4];
            for (int oi = 0; oi < 4; oi++) {
                int r = ord[oi];
                I s_aw = ipt(0.0);
                for (j = 0; j < 4; j++) s_aw = iadd(s_aw, imul(A_rng[r][j], rem[j]));
                if (b == 0 && r == 0) {
                    rem_new[0] = iadd(base_rem[0], iscale(imul(s_all, s_aw), 0.5));
                } else {
                    I num = imul(s_all, s_aw);
                    if (k_ang == 1 && r == 1) num = iadd(num, rem_new[2]);
                    rem_new[r] = iadd(base_rem[r], idiv(num, ipt(2.0 * mu[r])));
                }
            }
            if (g_bad) return 0;
            int sub = 1;
            for (i = 0; i < 4; i++) if (!isubset(rem_new[i], rem[i])) sub = 0;
            if (sub && it >= 1) {
                for (i = 0; i < 4; i++) W[i].rem = rem_new[i];
                ok_b = 1; break;
            }
            for (i = 0; i < 4; i++) rem[i] = iadd(rem_new[i], isym(1e-13));
        }
        if (!ok_b || g_bad) return 0;

        for (i = 0; i < 4; i++) {
            TM sZi = tm_zero(smax);
            for (j = 0; j < 4; j++) sZi = tm_add(sZi, tm_scale(W[j], P[i][j]));
            X_fin[b][i] = tm_add(tm_const(v0[i], smax), tm_mul(s_tm, sZi));
        }
    }

    /* Certify det(Q(r)) / r^{2k} > 0 on [0, R_SP_ORIG] */
    TM detY = tm_sub(tm_mul(X_fin[0][0], X_fin[1][1]), tm_mul(X_fin[0][1], X_fin[1][0]));
    for (i = 0; i < 8; i++) {
        I s_iv = iiv((double)i / 8.0 * smax, (double)(i + 1) / 8.0 * smax);
        if (!ipos(tm_eval_range(&detY, s_iv))) return 0;
    }

    /* Evaluate at r = R_SP_ORIG */
    I s_end = ipt(smax), r_end = ipt(R_SP_ORIG);
    I rk_m1 = ipt(1.0);
    for (i = 0; i < k_ang - 1; i++) rk_m1 = imul(rk_m1, r_end);
    I rk_p1 = imul(rk_m1, isq(r_end));
    for (i = 0; i < 2; i++) {
        Q0_end[i][0] = imul(rk_m1, tm_eval_range(&X_fin[0][i], s_end));
        P0_end[i][0] = imul(rk_m1, tm_eval_range(&X_fin[0][i + 2], s_end));
        Q0_end[i][1] = imul(rk_p1, tm_eval_range(&X_fin[1][i], s_end));
        P0_end[i][1] = imul(rk_p1, tm_eval_range(&X_fin[1][i + 2], s_end));
    }
    return !g_bad;
}

/* ==================== 4D Lohner QR + Coupled Taylor Step ==================== */

typedef struct {
    double m[4];
    double Q[4][4];
    I r[4];
} Lohner4;

static void lohner4_from_box(Lohner4 *L, const I box[4]) {
    int i, j;
    for (i = 0; i < 4; i++) {
        L->m[i] = imid(box[i]);
        L->r[i] = isub(box[i], ipt(L->m[i]));
        for (j = 0; j < 4; j++) L->Q[i][j] = (i == j) ? 1.0 : 0.0;
    }
}

static void lohner4_to_box(const Lohner4 *L, I out[4]) {
    int i, j;
    for (i = 0; i < 4; i++) {
        I s = ipt(L->m[i]);
        for (j = 0; j < 4; j++) s = iadd(s, imul(ipt(L->Q[i][j]), L->r[j]));
        out[i] = s;
    }
}

static void gram_schmidt_4x4(double A[4][4], double Q[4][4]) {
    double cols[4][4];
    int i, j, p;
    set_round_near();
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) cols[j][i] = A[i][j];
    for (j = 0; j < 4; j++) {
        double v[4];
        for (i = 0; i < 4; i++) v[i] = cols[j][i];
        for (p = 0; p < j; p++) {
            double dot = 0.0;
            for (i = 0; i < 4; i++) dot += Q[i][p] * v[i];
            for (i = 0; i < 4; i++) v[i] -= dot * Q[i][p];
        }
        double n2 = 0.0;
        for (i = 0; i < 4; i++) n2 += v[i] * v[i];
        if (n2 < 1e-30) {
            /* Pick coordinate axis maximally orthogonal to Q[:, 0..j-1] */
            int best_e = 0; double best_s = 1e30;
            for (int e = 0; e < 4; e++) {
                double s = 0.0;
                for (p = 0; p < j; p++) s += Q[e][p] * Q[e][p];
                if (s < best_s) { best_s = s; best_e = e; }
            }
            for (i = 0; i < 4; i++) v[i] = (i == best_e) ? 1.0 : 0.0;
            for (p = 0; p < j; p++) {
                double dot = Q[best_e][p];
                for (i = 0; i < 4; i++) v[i] -= dot * Q[i][p];
            }
            n2 = 0.0;
            for (i = 0; i < 4; i++) n2 += v[i] * v[i];
        }
        /* Zero-libm Newton sqrt for Gram-Schmidt double normalization */
        double invn = 1.0 / nsqrt_guess(n2);
        set_round_near();
        for (i = 0; i < 4; i++) Q[i][j] = v[i] * invn;
    }
    set_round_up();
}

static int inv4x4_interval(double M_in[4][4], I inv_out[4][4]) {
    I A[4][8];
    int i, j, k;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            A[i][j] = ipt(M_in[i][j]);
            A[i][j + 4] = ipt(i == j ? 1.0 : 0.0);
        }
    }
    for (i = 0; i < 4; i++) {
        int piv = i;
        double best = imag(A[i][i]);
        for (k = i + 1; k < 4; k++) {
            double v = imag(A[k][i]);
            if (v > best) { best = v; piv = k; }
        }
        if (piv != i) {
            for (j = 0; j < 8; j++) { I tmp = A[i][j]; A[i][j] = A[piv][j]; A[piv][j] = tmp; }
        }
        if (!ipos(A[i][i]) && !ineg_s(A[i][i])) return 0;
        I invp = iinv(A[i][i]);
        for (j = i; j < 8; j++) A[i][j] = imul(A[i][j], invp);
        for (k = 0; k < 4; k++) {
            if (k == i) continue;
            I fac = A[k][i];
            for (j = i; j < 8; j++) A[k][j] = isub(A[k][j], imul(fac, A[i][j]));
        }
    }
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) inv_out[i][j] = A[i][j + 4];
    return !g_bad;
}

typedef struct {
    Poly12 pr, prA, prBuu, prBvv, prBuv, prBvu, p_ArBvu, p_ArBvv, c_uu, c_uv, c_vv;
} CoupledStepCoeffs;

static BS_NOINLINE int coupled_step_coeffs(const BgMesh *mesh, int bg_idx, int k_ang, double E, int dyn,
                                           I r_c, CoupledStepCoeffs *sc, int deg) {
    if (deg < 0 || deg > ODE_ORD) return 0;
    Poly12 pf = {{{0}}}, pfp = {{{0}}}, pS = {{{0}}}, pC = {{{0}}};
    I f0, fp0, fpp0, Sr0, Cf0;
    int k;
    if (bg_idx < 0) {
        if (!bg_eval_origin_at(&mesh->orig, r_c, &f0, &fp0, &fpp0, &Sr0, &Cf0)) return 0;
    } else {
        if (!bg_eval_step(&mesh->steps[bg_idx], r_c, &f0, &fp0, &fpp0)) return 0;
    }
    if (!bg_taylor_jet(r_c, f0, fp0, &pf, &pfp, &pS, &pC, deg)) return 0;

    Poly12 pSr = {{{0}}}, pr2 = {{{0}}};
    for (k = 0; k <= ODE_ORD; k++) { sc->pr.c[k] = ipt(0.0); sc->prA.c[k] = ipt(0.0); }
    sc->pr.c[0] = r_c; sc->pr.c[1] = ipt(1.0);
    pr2.c[0] = isq(r_c); pr2.c[1] = iscale(r_c, 2.0); pr2.c[2] = ipt(1.0);
    pSr.c[0] = idiv(pS.c[0], r_c);
    for (k = 1; k <= deg; k++) pSr.c[k] = idiv(isub(pS.c[k], pSr.c[k - 1]), r_c);

    Poly12 pSr2 = {{{0}}}, pS2 = {{{0}}}, pC2 = {{{0}}}, pfp2 = {{{0}}}, pA = {{{0}}};
    poly12_mul(&pSr, &pSr, &pSr2, deg);
    poly12_mul(&pS, &pS, &pS2, deg);
    poly12_mul(&pC, &pC, &pC2, deg);
    poly12_mul(&pfp, &pfp, &pfp2, deg);
    for (k = 0; k <= deg; k++) pA.c[k] = pSr2.c[k];
    pA.c[0] = iadd(pA.c[0], ipt(1.0));
    poly12_mul(&sc->pr, &pA, &sc->prA, deg);

    Poly12 pfpSr = {{{0}}}, pfpSrCf = {{{0}}};
    poly12_mul(&pfp, &pSr, &pfpSr, deg);
    poly12_mul(&pfpSr, &pC, &pfpSrCf, deg);
    for (k = 0; k <= deg; k++) {
        sc->prBuu.c[k] = iscale(pfpSrCf.c[k], 2.0);
        sc->prBvv.c[k] = pfpSrCf.c[k];
        sc->prBuv.c[k] = iscale(pfpSr.c[k], 2.0 * (double)k_ang);
        sc->prBvu.c[k] = iscale(pfpSr.c[k], (double)k_ang);
    }

    Poly12 pC2mS2 = {{{0}}}, pr2C = {{{0}}}, pr2fp2 = {{{0}}}, pfp2C2mS2 = {{{0}}};
    Poly12 pk2_m_S2 = {{{0}}}, pfp2k2S2 = {{{0}}}, pr2Cuu = {{{0}}}, pr2Cvv = {{{0}}}, pr2Cuv = {{{0}}};
    Poly12 pr2Wu = {{{0}}}, pr2Wv = {{{0}}};
    for (k = 0; k <= deg; k++) {
        pC2mS2.c[k] = isub(pC2.c[k], pS2.c[k]);
        pk2_m_S2.c[k] = ineg(pS2.c[k]);
    }
    pk2_m_S2.c[0] = iadd(pk2_m_S2.c[0], ipt((double)(k_ang * k_ang)));
    poly12_mul(&pr2, &pC, &pr2C, deg);
    poly12_mul(&pr2, &pfp2, &pr2fp2, deg);
    poly12_mul(&pfp2, &pC2mS2, &pfp2C2mS2, deg);
    poly12_mul(&pfp2, &pk2_m_S2, &pfp2k2S2, deg);
    double k2_d = (double)(k_ang * k_ang);
    for (k = 0; k <= deg; k++) {
        pr2Cuu.c[k] = iadd(iadd(pC2mS2.c[k], iscale(pr2C.c[k], 0.5)), pfp2C2mS2.c[k]);
        pr2Cvv.c[k] = iadd(iadd(isub(pC2.c[k], pr2fp2.c[k]), iscale(pr2C.c[k], 0.5)), pfp2k2S2.c[k]);
    }
    pr2Cuu.c[0] = iadd(pr2Cuu.c[0], ipt(k2_d));
    pr2Cvv.c[0] = iadd(pr2Cvv.c[0], ipt(k2_d));

    Poly12 p2k_p_kfp2 = {{{0}}};
    for (k = 0; k <= deg; k++) p2k_p_kfp2.c[k] = iscale(pfp2.c[k], (double)k_ang);
    p2k_p_kfp2.c[0] = iadd(p2k_p_kfp2.c[0], ipt(2.0 * (double)k_ang));
    poly12_mul(&p2k_p_kfp2, &pC, &pr2Cuv, deg);

    if (!dyn) {
        for (k = 0; k <= deg; k++) { pr2Wu.c[k] = pr2.c[k]; pr2Wv.c[k] = pr2.c[k]; }
    } else {
        Poly12 one_p_fp2 = {{{0}}};
        for (k = 0; k <= deg; k++) {
            pr2Wu.c[k] = iadd(pr2.c[k], pS2.c[k]);
            one_p_fp2.c[k] = pfp2.c[k];
        }
        one_p_fp2.c[0] = iadd(one_p_fp2.c[0], ipt(1.0));
        poly12_mul(&pr2, &one_p_fp2, &pr2Wv, deg);
    }

    Poly12 tB11 = {{{0}}}, tB12 = {{{0}}}, tB22 = {{{0}}}, tA1 = {{{0}}}, tA2 = {{{0}}}, tA3 = {{{0}}};
    Poly12 p_CEWu = {{{0}}}, p_CEWv = {{{0}}}, p_CEWCuv = {{{0}}};
    poly12_mul(&pA, &sc->prBvu, &sc->p_ArBvu, deg);
    poly12_mul(&pA, &sc->prBvv, &sc->p_ArBvv, deg);
    poly12_mul(&sc->prBuu, &sc->prBuu, &tB11, deg);
    poly12_mul(&sc->prBuu, &sc->prBuv, &tB12, deg);
    poly12_mul(&sc->prBuv, &sc->prBuv, &tB22, deg);

    Poly12 pBvu2 = {{{0}}}, pBvuBvv = {{{0}}}, pBvv2 = {{{0}}};
    poly12_mul(&sc->prBvu, &sc->prBvu, &pBvu2, deg);
    poly12_mul(&sc->prBvu, &sc->prBvv, &pBvuBvv, deg);
    poly12_mul(&sc->prBvv, &sc->prBvv, &pBvv2, deg);
    for (k = 0; k <= deg; k++) {
        p_CEWu.c[k] = isub(isub(pr2Cuu.c[k], iscale(pr2Wu.c[k], E)), pBvu2.c[k]);
        p_CEWv.c[k] = isub(isub(pr2Cvv.c[k], iscale(pr2Wv.c[k], E)), pBvv2.c[k]);
        p_CEWCuv.c[k] = isub(pr2Cuv.c[k], pBvuBvv.c[k]);
    }
    poly12_mul(&pA, &p_CEWu, &tA1, deg);
    poly12_mul(&pA, &p_CEWCuv, &tA2, deg);
    poly12_mul(&pA, &p_CEWv, &tA3, deg);
    for (k = 0; k <= deg; k++) {
        sc->c_uu.c[k] = isub(tA1.c[k], tB11.c[k]);
        sc->c_uv.c[k] = isub(tA2.c[k], tB12.c[k]);
        sc->c_vv.c[k] = isub(tA3.c[k], tB22.c[k]);
    }
    return !g_bad;
}

static BS_NOINLINE int coupled_step_taylor_with_coeffs(const CoupledStepCoeffs *sc, const I y0[4], Poly12 py[4], int deg) {
    int k, j;
    if (deg < 0 || deg > ODE_ORD) return 0;
    for (j = 0; j < 4; j++) {
        for (k = 0; k <= ODE_ORD; k++) py[j].c[k] = ipt(0.0);
        py[j].c[0] = y0[j];
    }

    for (k = 0; k < deg; k++) {
        I ru = ipt(0.0), rv = ipt(0.0), rpu = ipt(0.0), rpv = ipt(0.0);
        for (j = 0; j <= k; j++) {
            int l = k - j;
            I u = py[0].c[j], v = py[1].c[j], pu = py[2].c[j], pv = py[3].c[j];
            if (l == 0) ru = iadd(ru, pu);
            ru = isub(ru, iadd(imul(sc->prBuu.c[l], u), imul(sc->prBuv.c[l], v)));

            if (l == 0) rv = iadd(rv, pv);
            rv = isub(rv, iadd(imul(sc->prBvu.c[l], u), imul(sc->prBvv.c[l], v)));

            rpu = iadd(rpu, iadd(iadd(imul(sc->prBuu.c[l], pu), imul(sc->p_ArBvu.c[l], pv)),
                                 iadd(imul(sc->c_uu.c[l], u), imul(sc->c_uv.c[l], v))));
            rpv = iadd(rpv, iadd(iadd(imul(sc->prBuv.c[l], pu), imul(sc->p_ArBvv.c[l], pv)),
                                 iadd(imul(sc->c_uv.c[l], u), imul(sc->c_vv.c[l], v))));
        }
        for (j = 0; j < k; j++) {
            int l = k - j;
            I df = ipt((double)(j + 1));
            ru  = isub(ru,  imul(sc->prA.c[l], imul(df, py[0].c[j + 1])));
            rv  = isub(rv,  imul(sc->pr.c[l],  imul(df, py[1].c[j + 1])));
            rpu = isub(rpu, imul(sc->prA.c[l], imul(df, py[2].c[j + 1])));
            rpv = isub(rpv, imul(sc->prA.c[l], imul(df, py[3].c[j + 1])));
        }
        I kp1_iv = ipt((double)(k + 1));
        py[0].c[k + 1] = idiv(idiv(ru,  sc->prA.c[0]), kp1_iv);
        py[1].c[k + 1] = idiv(idiv(rv,  sc->pr.c[0]),  kp1_iv);
        py[2].c[k + 1] = idiv(idiv(rpu, sc->prA.c[0]), kp1_iv);
        py[3].c[k + 1] = idiv(idiv(rpv, sc->prA.c[0]), kp1_iv);
        if (g_bad) return 0;
    }
    return 1;
}

static BS_NOINLINE int coupled_lohner_step(const BgMesh *mesh, int bg_idx, int k_ang, double E, int dyn,
                                           double r_start, double h, int ncols, Lohner4 L[],
                                           int check_det_non0, int is_QA_init_step, int depth) {
    I r_iv = iiv(r_start, r_start + h), h_iv = iiv(0.0, h);
    const int ORD = 10;
    Lohner4 L_in[4];
    int c, i, j, p, it;
    for (c = 0; c < ncols; c++) L_in[c] = L[c];

    /* 1. Background interval enclosure on [r_start, r_start+h] for linear Picard M_ap[4][4] */
    I f_ap, fp_ap, fpp_ap, Sr_ap, Cf_ap;
    if (bg_idx < 0) {
        if (!bg_eval_origin_at(&mesh->orig, r_iv, &f_ap, &fp_ap, &fpp_ap, &Sr_ap, &Cf_ap)) return 0;
    } else {
        if (!bg_eval_step(&mesh->steps[bg_idx], r_iv, &f_ap, &fp_ap, &fpp_ap)) return 0;
        isincos(f_ap, &Sr_ap, &Cf_ap);
        Sr_ap = idiv(Sr_ap, r_iv);
    }
    I invr = iinv(r_iv), r2 = isq(r_iv), Sr2 = isq(Sr_ap), Cf2 = isq(Cf_ap), fp2 = isq(fp_ap);
    I A_uu = iadd(ipt(1.0), Sr2), invA = iinv(A_uu);
    I k_iv = ipt((double)k_ang);
    I rBuu = iscale(imul(fp_ap, imul(Sr_ap, Cf_ap)), 2.0);
    I rBvv = imul(fp_ap, imul(Sr_ap, Cf_ap));
    I rBuv = iscale(imul(fp_ap, Sr_ap), 2.0 * (double)k_ang);
    I rBvu = imul(fp_ap, imul(Sr_ap, k_iv));
    I sf2 = imul(r2, Sr2);
    I C2mS2 = isub(Cf2, sf2);
    I r2Cuu = iadd(iadd(ipt((double)(k_ang * k_ang)), C2mS2),
                   iadd(iscale(imul(r2, Cf_ap), 0.5), imul(fp2, C2mS2)));
    I r2Cvv = iadd(iadd(ipt((double)(k_ang * k_ang)), isub(Cf2, imul(r2, fp2))),
                   iadd(iscale(imul(r2, Cf_ap), 0.5), imul(fp2, isub(ipt((double)(k_ang * k_ang)), sf2))));
    I r2Cuv = imul(Cf_ap, iadd(ipt(2.0 * (double)k_ang), imul(fp2, k_iv)));
    I r2Wu = dyn ? imul(r2, A_uu) : r2;
    I r2Wv = dyn ? imul(r2, iadd(ipt(1.0), fp2)) : r2;
    I CEWu = isub(isub(r2Cuu, iscale(r2Wu, E)), isq(rBvu));
    I CEWv = isub(isub(r2Cvv, iscale(r2Wv, E)), isq(rBvv));
    I CEWC = isub(r2Cuv, imul(rBvu, rBvv));

    I Map[4][4];
    Map[0][0] = ineg(imul(invr, imul(invA, rBuu))); Map[0][1] = ineg(imul(invr, imul(invA, rBuv)));
    Map[0][2] = imul(invr, invA);                   Map[0][3] = ipt(0.0);
    Map[1][0] = ineg(imul(invr, rBvu));             Map[1][1] = ineg(imul(invr, rBvv));
    Map[1][2] = ipt(0.0);                           Map[1][3] = invr;
    Map[2][0] = imul(invr, isub(CEWu, imul(invA, isq(rBuu))));
    Map[2][1] = imul(invr, isub(CEWC, imul(invA, imul(rBuu, rBuv))));
    Map[2][2] = imul(invr, imul(invA, rBuu));       Map[2][3] = imul(invr, rBvu);
    Map[3][0] = Map[2][1];
    Map[3][1] = imul(invr, isub(CEWv, imul(invA, isq(rBuv))));
    Map[3][2] = imul(invr, imul(invA, rBuv));       Map[3][3] = imul(invr, rBvv);

    /* 2. Fundamental matrix Phi[4][4] on [r_start, r_start+h] */
    I hp = ipt(1.0);
    for (i = 0; i < ORD; i++) hp = imul(hp, ipt(h));
    I Phi[4][4];
    double normM = 0.0;
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) normM += imag(Map[i][j]);
    if (h * normM > 0.6 && depth < 4) {
        double h1 = 0.5 * h;
        Lohner4 L_sub[4];
        for (c = 0; c < ncols; c++) L_sub[c] = L_in[c];
        if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start, h1, ncols, L_sub,
                                 check_det_non0, is_QA_init_step, depth + 1)) return 0;
        if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start + h1, h - h1, ncols, L_sub,
                                 check_det_non0, 0, depth + 1)) return 0;
        for (c = 0; c < ncols; c++) L[c] = L_sub[c];
        return !g_bad;
    }

    CoupledStepCoeffs sc_pt, sc_iv;
    if (!coupled_step_coeffs(mesh, bg_idx, k_ang, E, dyn, ipt(r_start), &sc_pt, ORD - 1)) return 0;
    if (!coupled_step_coeffs(mesh, bg_idx, k_ang, E, dyn, r_iv, &sc_iv, ORD)) return 0;

    for (int col = 0; col < 4; col++) {
        I e0[4] = { ipt(col == 0), ipt(col == 1), ipt(col == 2), ipt(col == 3) };
        Poly12 py_e0[4];
        if (!coupled_step_taylor_with_coeffs(&sc_pt, e0, py_e0, 4)) return 0;
        I ap[4];
        for (i = 0; i < 4; i++) {
            ap[i] = iadd(eval_poly12(&py_e0[i], 4, h_iv), isym(1e-2 * h * (1.0 + normM * h) + 1e-7));
        }
        int ok_p = 0;
        for (it = 0; it < 20; it++) {
            I nvec[4];
            for (i = 0; i < 4; i++) {
                I s = ipt(0.0);
                for (j = 0; j < 4; j++) s = iadd(s, imul(Map[i][j], ap[j]));
                nvec[i] = iadd(e0[i], imul(h_iv, s));
            }
            int sub = 1;
            for (i = 0; i < 4; i++) if (!isubset(nvec[i], ap[i])) sub = 0;
            if (sub) { for (i = 0; i < 4; i++) ap[i] = nvec[i]; ok_p = 1; break; }
            for (i = 0; i < 4; i++) ap[i] = iadd(nvec[i], isym(iwid(nvec[i]) * 0.25 + 1e-7));
        }
        if (!ok_p) {
            if (depth < 4) {
                double h1 = 0.5 * h;
                Lohner4 L_sub[4];
                for (c = 0; c < ncols; c++) L_sub[c] = L_in[c];
                if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start, h1, ncols, L_sub,
                                         check_det_non0, is_QA_init_step, depth + 1)) return 0;
                if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start + h1, h - h1, ncols, L_sub,
                                         check_det_non0, 0, depth + 1)) return 0;
                for (c = 0; c < ncols; c++) L[c] = L_sub[c];
                return !g_bad;
            }
            return 0;
        }
        Poly12 py_r[4], py_c[4];
        if (!coupled_step_taylor_with_coeffs(&sc_iv, ap, py_r, ORD)) return 0;
        if (!coupled_step_taylor_with_coeffs(&sc_pt, e0, py_c, ORD - 1)) return 0;
        for (i = 0; i < 4; i++) {
            Phi[i][col] = iadd(eval_poly12(&py_c[i], ORD - 1, ipt(h)), imul(py_r[i].c[ORD], hp));
        }
    }

    /* 3. Advance each column via Phi and midpoint Taylor + check det Q != 0 */
    I y_ap_cols[4][4];
    Poly12 py_b_cols[2][4], py_r_cols[2][4];
    Lohner4 L_next[4];

    for (c = 0; c < ncols; c++) {
        I ybox[4], m_iv[4];
        lohner4_to_box(&L_in[c], ybox);
        for (i = 0; i < 4; i++) m_iv[i] = ipt(L_in[c].m[i]);

        /* Seed a priori box */
        Poly12 py_s[4];
        if (!coupled_step_taylor_with_coeffs(&sc_pt, ybox, py_s, 4)) return 0;
        I y_ap[4];
        double sc_box = imag(ybox[0]) + imag(ybox[1]) + imag(ybox[2]) + imag(ybox[3]) + 1.0;
        for (i = 0; i < 4; i++) {
            y_ap[i] = iadd(eval_poly12(&py_s[i], 4, h_iv), isym(1e-3 * h * sc_box + 1e-8));
        }
        int ok = 0;
        for (it = 0; it < 24; it++) {
            I nvec[4];
            for (i = 0; i < 4; i++) {
                I s = ipt(0.0);
                for (j = 0; j < 4; j++) s = iadd(s, imul(Map[i][j], y_ap[j]));
                nvec[i] = iadd(ybox[i], imul(h_iv, s));
            }
            int sub = 1;
            for (i = 0; i < 4; i++) if (!isubset(nvec[i], y_ap[i])) sub = 0;
            if (sub) { for (i = 0; i < 4; i++) y_ap[i] = nvec[i]; ok = 1; break; }
            for (i = 0; i < 4; i++) y_ap[i] = iadd(ihull(y_ap[i], nvec[i]), isym(iwid(nvec[i]) * 0.15 + 1e-10));
        }
        if (!ok || g_bad) return 0;
        for (i = 0; i < 4; i++) y_ap_cols[c][i] = y_ap[i];

        Poly12 py_r[4], py_m[4];
        if (!coupled_step_taylor_with_coeffs(&sc_iv, y_ap, py_r, ORD)) return 0;
        if (!coupled_step_taylor_with_coeffs(&sc_pt, m_iv, py_m, ORD - 1)) return 0;
        if (check_det_non0 && c < 2) {
            for (i = 0; i < 4; i++) py_r_cols[c][i] = py_r[i];
            if (!coupled_step_taylor_with_coeffs(&sc_pt, ybox, py_b_cols[c], ORD - 1)) return 0;
        }

        I m_new_iv[4];
        for (i = 0; i < 4; i++) {
            m_new_iv[i] = iadd(eval_poly12(&py_m[i], ORD - 1, ipt(h)), imul(py_r[i].c[ORD], hp));
        }
        double M_mid[4][4], Q_new[4][4];
        I A_mat[4][4], invQ[4][4], B_mat[4][4], r_next[4];
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (p = 0; p < 4; p++) s = iadd(s, imul(Phi[i][p], ipt(L_in[c].Q[p][j])));
                A_mat[i][j] = s;
                M_mid[i][j] = imid(s);
            }
        }
        gram_schmidt_4x4(M_mid, Q_new);
        if (!inv4x4_interval(Q_new, invQ)) return 0;
        double m_next[4];
        I err_m[4];
        for (i = 0; i < 4; i++) {
            m_next[i] = imid(m_new_iv[i]);
            err_m[i] = isub(m_new_iv[i], ipt(m_next[i]));
        }
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (p = 0; p < 4; p++) s = iadd(s, imul(invQ[i][p], A_mat[p][j]));
                B_mat[i][j] = s;
            }
        }
        for (i = 0; i < 4; i++) {
            I tr = ipt(0.0), te = ipt(0.0);
            for (j = 0; j < 4; j++) {
                tr = iadd(tr, imul(B_mat[i][j], L_in[c].r[j]));
                te = iadd(te, imul(invQ[i][j], err_m[j]));
            }
            r_next[i] = iadd(tr, te);
        }
        for (i = 0; i < 4; i++) {
            L_next[c].m[i] = m_next[i];
            L_next[c].r[i] = r_next[i];
            for (j = 0; j < 4; j++) L_next[c].Q[i][j] = Q_new[i][j];
        }
    }

    if (check_det_non0) {
        int det_ok = 1;
        if (is_QA_init_step) {
            /* Q_A(r_start) = 0, so det Q_A(r_start + t) = t^2 * det(Q_A(r_start + t)/t) */
            for (int sub = 0; sub < 4; sub++) {
                I t_iv = iiv(h * (double)sub / 4.0, h * (double)(sub + 1) / 4.0);
                I Qdivt[2][2];
                for (c = 0; c < 2; c++) {
                    for (i = 0; i < 2; i++) {
                        I acc = py_r_cols[c][i].c[ORD];
                        for (j = ORD - 1; j >= 1; j--) acc = iadd(py_b_cols[c][i].c[j], imul(t_iv, acc));
                        Qdivt[i][c] = acc;
                    }
                }
                I det = isub(imul(Qdivt[0][0], Qdivt[1][1]), imul(Qdivt[0][1], Qdivt[1][0]));
                if (!ipos(det) && !ineg_s(det)) { det_ok = 0; break; }
            }
        } else {
            I det_ap = isub(imul(y_ap_cols[0][0], y_ap_cols[1][1]), imul(y_ap_cols[0][1], y_ap_cols[1][0]));
            if (!ipos(det_ap) && !ineg_s(det_ap)) {
                /* Sub-interval check using 10th-order Taylor */
                for (int sub = 0; sub < 4; sub++) {
                    I t_iv = iiv(h * (double)sub / 4.0, h * (double)(sub + 1) / 4.0);
                    I tpow = ipt(1.0);
                    for (j = 0; j < ORD; j++) tpow = imul(tpow, t_iv);
                    I Qs[2][2];
                    for (c = 0; c < 2; c++) {
                        for (i = 0; i < 2; i++) {
                            Qs[i][c] = iadd(eval_poly12(&py_b_cols[c][i], ORD - 1, t_iv),
                                            imul(py_r_cols[c][i].c[ORD], tpow));
                        }
                    }
                    I det = isub(imul(Qs[0][0], Qs[1][1]), imul(Qs[0][1], Qs[1][0]));
                    if (!ipos(det) && !ineg_s(det)) { det_ok = 0; break; }
                }
            }
        }
        if (!det_ok) {
            if (depth >= 3) return 0;
            double h1 = 0.5 * h;
            Lohner4 L_sub[4];
            for (c = 0; c < ncols; c++) L_sub[c] = L_in[c];
            if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start, h1, ncols, L_sub,
                                     check_det_non0, is_QA_init_step, depth + 1)) return 0;
            if (!coupled_lohner_step(mesh, bg_idx, k_ang, E, dyn, r_start + h1, h - h1, ncols, L_sub,
                                     check_det_non0, 0, depth + 1)) return 0;
            for (c = 0; c < ncols; c++) L[c] = L_sub[c];
            return !g_bad;
        }
    }

    for (c = 0; c < ncols; c++) L[c] = L_next[c];
    return !g_bad;
}

/* ==================== Exterior DtN Enclosures D_ext^-, D_ext^+ ==================== */

static int coupled_ext_dtn(const BgTail *tail, int k_ang, double E, int dyn, int upper_bound, I Dext[2][2]) {
    if (E > 0.5) return 0;
    I m = isqrt(ipt(0.5));
    I R = ipt(R_EXT), R2 = isq(R);
    I sqR = isqrt(R);
    I epsR = idiv(iexp(ineg(imul(m, R))), sqR);
    I F0 = imul(ipt(tail->f_env), epsR);
    I Fp0 = imul(ipt(tail->fp_env), epsR);
    I Sr0 = idiv(F0, R);
    I F02 = isq(F0), Fp02 = isq(Fp0), Sr02 = isq(Sr0);
    I E_abs = ipt(E >= 0.0 ? E : -E);
    I k_iv = ipt((double)k_ang);
    I k2 = isq(k_iv);

    /* Pure interval bounds on ||A-I||, ||r*B_mix||_op, r^2 ||Delta C||, ||Delta W|| on [R_EXT, inf) */
    I epsA_raw = Sr02;
    I Bop_r = imul(isqrt(iadd(ipt(5.0), iscale(k2, 5.0))), imul(Fp0, Sr0));
    I epsA = iadd(ipt(imag(epsA_raw)), ipt(1e-9));
    I one_m_epsA = isub(ipt(1.0), epsA);
    if (!ipos(one_m_epsA)) return 0;

    I dyn_wt = dyn ? iadd(ipt(1.0), E_abs) : ipt(1.0);
    I delC_0 = iadd(iscale(F02, 0.25), imul(dyn_wt, Fp02));
    I off_k = imul(k_iv, iadd(F02, Fp02));
    I delC_2_core = iadd(iadd(imul(iadd(ipt(2.0), E_abs), F02),
                              imul(Fp02, iadd(ipt(1.0), iadd(k2, F02)))), off_k);
    I delC_2_lb = iadd(delC_2_core, idiv(isq(Bop_r), epsA));
    I delV_r2 = iadd(delC_2_lb, imul(R2, delC_0)); /* valid on [R_EXT, inf) since r^2 e^{-2m(r-R)} <= R^2 when m*R >= 1 */
    if (ilo(imul(m, R)) < 2.0) return 0;

    I dp, dm;
    if (E == 0.5) {
        if (upper_bound) return 0;
        I beta_p = isub(isq(iadd(k_iv, ipt(1.0))), delV_r2);
        if (!ipos(beta_p)) return 0;
        dp = isqrt(imul(one_m_epsA, beta_p));
        if (k_ang >= 2) {
            I beta_m = isub(isq(isub(k_iv, ipt(1.0))), delV_r2);
            if (!ipos(beta_m)) return 0;
            dm = isqrt(imul(one_m_epsA, beta_m));
        } else {
            /* Critical 2D Hardy inequality on [R_EXT, inf) with phi(r) = L + ln(r/R_EXT):
             * Since m*R >= 2 and L >= 1, both (L + ln(r/R))^2 e^{-2m(r-R)} and r^2 (L + ln(r/R))^2 e^{-2m(r-R)}
             * decrease strictly on [R_EXT, inf), so 4 L^2 delV_r2 < (1 - epsA) certifies positivity of the Hardy tail,
             * leaving negative boundary trace dm = -(1 - epsA) / (2 * L_h). */
            I L_h = ipt(1000.0);
            if (ilo(L_h) < 1.0) return 0;
            I hardy_lhs = imul(ipt(4.0), imul(isq(L_h), delV_r2));
            if (ihi(hardy_lhs) >= ilo(one_m_epsA)) return 0;
            dm = ineg(idiv(one_m_epsA, iscale(L_h, 2.0)));
        }
    } else {
        if (k_ang != 1) return 0;
        if (!upper_bound) {
            I eps_bnd = ipt(ihi(epsA_raw));
            I kap2_lo = isub(isub(isub(ipt(0.5), ipt(E)), delC_0),
                             idiv(iadd(delC_2_lb, iscale(eps_bnd, 4.0)), R2));
            if (!ipos(kap2_lo)) return 0;
            I kap2_hat = idiv(kap2_lo, one_m_epsA);
            if (!bessel_k1_dtn(R, kap2_hat, &dp, &dm)) return 0;
            dp = imul(one_m_epsA, dp);
            dm = imul(one_m_epsA, dm);
        } else {
            I kap2 = isub(ipt(0.5), ipt(E));
            if (!bessel_k1_dtn(R, kap2, &dp, &dm)) return 0;
            /* Since r*B_mix(r) <= Bop_r * e^{-2m(r-R)} and r >= R:
             * |2 y'^T B_mix y| <= (Bop_r / R) e^{-2m(r-R)} (|y'|^2 + |y|^2). */
            I tail_int_wt = iadd(idiv(R, iscale(m, 2.0)), idiv(ipt(1.0), iscale(isq(m), 4.0)));
            I delC_2_up = iadd(delC_2_core, imul(Bop_r, R));
            I tail_int = imul(tail_int_wt, iadd(idiv(delC_2_up, R2), delC_0));
            I kin_up = iadd(iadd(ipt(1.0), epsA_raw), idiv(Bop_r, R));
            dp = iadd(imul(kin_up, dp), tail_int);
            dm = iadd(imul(kin_up, dm), tail_int);
        }
    }

    Dext[0][0] = iscale(iadd(dp, dm), 0.5);
    Dext[1][1] = Dext[0][0];
    Dext[0][1] = iscale(isub(dp, dm), 0.5);
    Dext[1][0] = Dext[0][1];
    return !g_bad;
}

/* ==================== Check 3 (k = 2, 3) & Check 4 (k = 1) ==================== */

static int coupled_integrate_segment(const BgMesh *mesh, int k_ang, double E, int dyn,
                                     double r0, double r1, int ncols, Lohner4 L[],
                                     int check_det_non0, int is_QA_seg) {
    if (r0 < R0_ORIG - 1e-12) {
        double r = r0;
        int n24 = (int)((R0_ORIG - r0) / 0.0078125 + 0.5);
        for (int i = 0; i < n24; i++) {
            if (!coupled_lohner_step(mesh, -1, k_ang, E, dyn, r, 0.0078125, ncols, L,
                                     check_det_non0, 0, 0)) return 0;
            r += 0.0078125;
        }
    }
    int first_qa = is_QA_seg;
    for (int i = 0; i < mesh->n_steps; i++) {
        const BgStepRec *st = &mesh->steps[i];
        double a = dmax(dmin(st->ra, st->rb), r0);
        double b = dmin(dmax(st->ra, st->rb), r1);
        if (b - a > 1e-12) {
            if (!coupled_lohner_step(mesh, i, k_ang, E, dyn, a, b - a, ncols, L,
                                     check_det_non0, first_qa, 0)) return 0;
            first_qa = 0;
        }
    }
    return 1;
}

static int inv2x2_and_W(I Q[2][2], I P[2][2], I Qinv[2][2], I W[2][2]) {
    I det = isub(imul(Q[0][0], Q[1][1]), imul(Q[0][1], Q[1][0]));
    if (!ipos(det) && !ineg_s(det)) return 0;
    Qinv[0][0] = idiv(Q[1][1], det);
    Qinv[0][1] = ineg(idiv(Q[0][1], det));
    Qinv[1][0] = ineg(idiv(Q[1][0], det));
    Qinv[1][1] = idiv(Q[0][0], det);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            W[i][j] = iadd(imul(P[i][0], Qinv[0][j]), imul(P[i][1], Qinv[1][j]));
        }
    }
    return !g_bad;
}

static int certify_coupled_high_k(const BgMesh *mesh, int k_ang, I *min_ev_iv_out) {
    I Q0[2][2], P0[2][2];
    if (!coupled_origin_tm(&mesh->orig, k_ang, 0.5, 1, Q0, P0)) return 0;
    Lohner4 L[2];
    for (int c = 0; c < 2; c++) {
        I box[4] = { Q0[0][c], Q0[1][c], P0[0][c], P0[1][c] };
        lohner4_from_box(&L[c], box);
    }
    if (!coupled_integrate_segment(mesh, k_ang, 0.5, 1, R_SP_ORIG, R_EXT, 2, L, 1, 0)) return 0;

    I Q_fin[2][2], P_fin[2][2], Qinv[2][2], W[2][2], Dext[2][2], M[2][2], Ms[2][2];
    for (int c = 0; c < 2; c++) {
        I b[4]; lohner4_to_box(&L[c], b);
        Q_fin[0][c] = b[0]; Q_fin[1][c] = b[1]; P_fin[0][c] = b[2]; P_fin[1][c] = b[3];
    }
    if (!inv2x2_and_W(Q_fin, P_fin, Qinv, W)) return 0;
    if (!coupled_ext_dtn(&mesh->tail, k_ang, 0.5, 1, 0, Dext)) return 0;
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) M[i][j] = iadd(W[i][j], Dext[i][j]);
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) Ms[i][j] = iscale(iadd(M[i][j], M[j][i]), 0.5);
    int n_neg = 0, n_pos = 0;
    I ev[2];
    if (!certify_sym2_inertia(Ms, &n_neg, &n_pos, ev)) return 0;
    if (n_neg != 0 || n_pos != 2) return 0;
    if (min_ev_iv_out) *min_ev_iv_out = ev[0];
    return 1;
}

static int certify_coupled_k1(const BgMesh *mesh, double E, int dyn, int upper_bound,
                              int expected_nneg, I *min_abs_ev_iv_out, I evs_out[4]) {
    I Q0[2][2], P0[2][2];
    if (!coupled_origin_tm(&mesh->orig, 1, E, dyn, Q0, P0)) return 0;
    Lohner4 L1[2];
    for (int c = 0; c < 2; c++) {
        I box[4] = { Q0[0][c], Q0[1][c], P0[0][c], P0[1][c] };
        lohner4_from_box(&L1[c], box);
    }
    if (!coupled_integrate_segment(mesh, 1, E, dyn, R_SP_ORIG, R_SPLIT, 2, L1, 1, 0)) return 0;
    I Q0_sp[2][2], P0_sp[2][2], Q0inv[2][2], W0[2][2];
    for (int c = 0; c < 2; c++) {
        I b[4]; lohner4_to_box(&L1[c], b);
        Q0_sp[0][c] = b[0]; Q0_sp[1][c] = b[1]; P0_sp[0][c] = b[2]; P0_sp[1][c] = b[3];
    }
    if (!inv2x2_and_W(Q0_sp, P0_sp, Q0inv, W0)) return 0;

    /* Segment 2: [R_SPLIT, R_EXT] for (QA, PA) and (QB, PB) */
    Lohner4 L2[4];
    I boxA0[4] = { ipt(0.0), ipt(0.0), ipt(1.0), ipt(0.0) };
    I boxA1[4] = { ipt(0.0), ipt(0.0), ipt(0.0), ipt(1.0) };
    I boxB0[4] = { ipt(1.0), ipt(0.0), ipt(0.0), ipt(0.0) };
    I boxB1[4] = { ipt(0.0), ipt(1.0), ipt(0.0), ipt(0.0) };
    lohner4_from_box(&L2[0], boxA0); lohner4_from_box(&L2[1], boxA1);
    lohner4_from_box(&L2[2], boxB0); lohner4_from_box(&L2[3], boxB1);
    if (!coupled_integrate_segment(mesh, 1, E, dyn, R_SPLIT, R_EXT, 4, L2, 1, 1)) return 0;

    I QA[2][2], PA[2][2], QB[2][2], PB[2][2], QAinv[2][2], WA[2][2], Dext[2][2];
    for (int c = 0; c < 2; c++) {
        I bA[4], bB[4];
        lohner4_to_box(&L2[c], bA); lohner4_to_box(&L2[c + 2], bB);
        QA[0][c] = bA[0]; QA[1][c] = bA[1]; PA[0][c] = bA[2]; PA[1][c] = bA[3];
        QB[0][c] = bB[0]; QB[1][c] = bB[1]; PB[0][c] = bB[2]; PB[1][c] = bB[3];
    }
    (void)PB;
    if (!inv2x2_and_W(QA, PA, QAinv, WA)) return 0;
    if (!coupled_ext_dtn(&mesh->tail, 1, E, dyn, upper_bound, Dext)) return 0;

    /* Assemble 4x4 Schur matrix S and symmetrize as enclosure */
    I S[4][4], S_sym[4][4];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            I qinv_qb = iadd(imul(QAinv[i][0], QB[0][j]), imul(QAinv[i][1], QB[1][j]));
            S[i][j]         = iadd(W0[i][j], qinv_qb);
            S[i][j + 2]     = ineg(QAinv[i][j]);
            S[i + 2][j]     = ineg(QAinv[j][i]);
            S[i + 2][j + 2] = iadd(WA[i][j], Dext[i][j]);
        }
    }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) S_sym[i][j] = iscale(iadd(S[i][j], S[j][i]), 0.5);

    int n_neg = 0, n_pos = 0;
    I ev[4];
    if (!certify_sym4_inertia(S_sym, &n_neg, &n_pos, ev)) return 0;
    double mabs = 1e30;
    I mabs_iv = ipt(0.0);
    for (int i = 0; i < 4; i++) {
        double ab = dmin(dabs(ilo(ev[i])), dabs(ihi(ev[i])));
        if (ab < mabs) {
            mabs = ab;
            if (ilo(ev[i]) >= 0.0) {
                mabs_iv = ev[i];
            } else {
                mabs_iv = ineg(ev[i]);
            }
        }
        if (evs_out) evs_out[i] = ev[i];
    }
    if (min_abs_ev_iv_out) *min_abs_ev_iv_out = mabs_iv;
    return (n_neg == expected_nneg && n_neg + n_pos == 4);
}

#endif /* BABY_SKYRMION_COUPLED_H */
