/* baby_skyrmion_common.h
 *
 * Zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99 interval
 * engine for the charge-1 hedgehog baby Skyrmion (alpha = 1, gamma = 1, m^2 = 1/2):
 *   - MXCSR RC = +inf interval arithmetic (+, -, *, /, isqrt, isin, icos, iexp, ilog)
 *   - Degree-6 Taylor Model (TM6 / DTM6) in s = r^2 at r = 0
 *   - Asymptotic + Banach-contraction tail on [R_EXT, inf)
 *   - Order-12 automatic-differentiation Taylor + 2D Lohner QR ODE integrator
 *   - 2D Krawczyk bidirectional shooting certifier for (c_*, c_inf)
 *   - Certified background mesh BgMesh on [0, R_EXT]
 */
#ifndef BABY_SKYRMION_COMMON_H
#define BABY_SKYRMION_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define R0_ORIG    0.25       /* 1/4, exact binary64 */
#define S0_ORIG    0.0625     /* 1/16, exact binary64 */
#define R_MATCH    6.0
#define R_EXT      25.0
#define R_SPLIT    1.5
#define ODE_ORD    12
#define MAX_STEPS  1024

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m));
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

#define BS_NOINLINE __attribute__((noinline))

static int g_bad = 0;

static BS_NOINLINE void set_round_up(void) {
    unsigned int m = get_mxcsr();
    if ((m & 0x8040u) != 0u) g_bad = 1; /* require FTZ=0, DAZ=0 (IEEE-754 subnormals intact) */
    m = (m & ~0x6000u) | 0x4000u; /* +inf */
    set_mxcsr(m);
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u); /* round to nearest-even */
    set_mxcsr(m);
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */

typedef struct { double n, h; } I; /* [-n, h] under RC = +inf */

static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }
static double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    set_round_near();
    m = 0.5 * (a.h - a.n);
    set_round_up();
    return m;
}

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = dmax(dabs(l), dabs(h));
    double s = dmin(dabs(l), dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_bad = 1;
    return r;
}

static I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_bad = 1; r.n = r.h = 1e300; return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) { return imul(a, iinv(b)); }
#define MAYBE_UNUSED __attribute__((unused))

static MAYBE_UNUSED I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static I iscale(I a, double c) { return imul(a, ipt(c)); }
static I ihull(I a, I b) { I r; r.n = dmax(a.n, b.n); r.h = dmax(a.h, b.h); return r; }
static I isym(double r) { return iiv(-r, r); }
static int ipos(I a) { return (-a.n) > 0.0; }
static MAYBE_UNUSED int ineg_s(I a) { return a.h < 0.0; }
static int isubset(I a, I b) { return (-a.n >= -b.n) && (a.h <= b.h); }

static int iintersect(I a, I b, I *out) {
    double lo = dmax(-a.n, -b.n);
    double hi = dmin(a.h, b.h);
    if (lo > hi) return 0;
    *out = iiv(lo, hi);
    return 1;
}

/* Certified binary64 enclosures of mathematical constants */
static I iconst_pi(void) {
    return iiv(3.14159265358979312e+00, 3.14159265358979356e+00);
}
static I iconst_pi2(void) {
    return iiv(1.57079632679489656e+00, 1.57079632679489678e+00);
}
static I iconst_ln2(void) {
    return iiv(6.93147180559945286e-01, 6.93147180559945397e-01);
}
static MAYBE_UNUSED I iconst_euler(void) {
    return iiv(5.77215664901532755e-01, 5.77215664901532866e-01);
}

/* Software sqrt (zero hardware sqrt, zero libm), rigorously outward-rounded */
static __attribute__((noinline)) double nsqrt_guess(double x) {
    double y;
    int k;
    set_round_near();
    if (!(x > 0.0)) { set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* Exact power-of-2 scaling in IEEE binary64 */
static I iscale_pow2(I a, int p) {
    double f = 1.0;
    int i;
    if (p >= 0) {
        for (i = 0; i < p; i++) f *= 2.0;
        return imul(a, ipt(f));
    } else {
        for (i = 0; i < -p; i++) f *= 0.5;
        return imul(a, ipt(f));
    }
}

/* Zero-libm interval exp(x) via x = k * ln2 + t, |t| <= 0.35 */
static I iexp(I x) {
    double xm = imid(x), ln2 = 0.6931471805599453;
    int k, j;
    I t, s, term, rem;
    double mag_t, fact17 = 355687428096000.0;
    set_round_near();
    double kd = xm / ln2;
    k = (int)((kd >= 0.0) ? (kd + 0.5) : (kd - 0.5));
    set_round_up();
    t = isub(x, iscale(iconst_ln2(), (double)k));
    mag_t = imag(t);
    if (mag_t > 1.0) { g_bad = 1; return ipt(1.0); }
    s = ipt(1.0);
    term = ipt(1.0);
    for (j = 1; j <= 16; j++) {
        term = idiv(imul(term, t), ipt((double)j));
        s = iadd(s, term);
    }
    I tm_iv = ipt(1.0);
    I mt_iv = ipt(mag_t);
    for (j = 0; j < 17; j++) tm_iv = imul(tm_iv, mt_iv);
    I rbound_iv = idiv(tm_iv, imul(ipt(fact17), isub(ipt(1.0), idiv(mt_iv, ipt(18.0)))));
    rem = isym(ihi(rbound_iv));
    s = iadd(s, rem);
    return iscale_pow2(s, k);
}

/* Zero-libm interval log(x) for x > 0 via x = 2^k * m, m in [0.707, 1.415] */
static MAYBE_UNUSED I ilog(I x) {
    double xm;
    int k = 0;
    I m, y, y2, s, pwr, rem;
    double my;
    int j;
    if (!ipos(x)) { g_bad = 1; return ipt(0.0); }
    xm = imid(x);
    while (xm > 1.41421356) { xm *= 0.5; k++; }
    while (xm < 0.70710678) { xm *= 2.0; k--; }
    m = iscale_pow2(x, -k);
    y = idiv(isub(m, ipt(1.0)), iadd(m, ipt(1.0)));
    y2 = isq(y);
    s = ipt(0.0);
    pwr = y;
    for (j = 0; j < 11; j++) {
        s = iadd(s, idiv(pwr, ipt((double)(2 * j + 1))));
        pwr = imul(pwr, y2);
    }
    s = iscale(s, 2.0);
    my = imag(y);
    if (my >= 0.99) { g_bad = 1; return ipt(0.0); }
    I my_iv = ipt(my);
    I p23_iv = ipt(1.0);
    for (j = 0; j < 23; j++) p23_iv = imul(p23_iv, my_iv);
    I rbound_iv = idiv(iscale(p23_iv, 2.0), imul(ipt(23.0), isub(ipt(1.0), isq(my_iv))));
    rem = isym(ihi(rbound_iv));
    return iadd(iadd(s, rem), iscale(iconst_ln2(), (double)k));
}

/* Zero-libm interval sin(x) and cos(x) simultaneously */
static void isincos(I x, I *sout, I *cout) {
    double xm = imid(x), pi2 = 1.5707963267948966;
    int k, q;
    I t, t2, s, c, term_s, term_c;
    double mt, fact16 = 20922789888000.0, fact17 = 355687428096000.0;
    int j;
    if (iwid(x) > 1.5) {
        *sout = iiv(-1.0, 1.0);
        *cout = iiv(-1.0, 1.0);
        return;
    }
    set_round_near();
    double kd = xm / pi2;
    k = (int)((kd >= 0.0) ? (kd + 0.5) : (kd - 0.5));
    set_round_up();
    t = isub(x, iscale(iconst_pi2(), (double)k));
    mt = imag(t);
    if (mt > 1.0) {
        *sout = iiv(-1.0, 1.0);
        *cout = iiv(-1.0, 1.0);
        return;
    }
    t2 = isq(t);
    /* Taylor degree 15 for sin(t) and degree 14 for cos(t) */
    s = t; term_s = t;
    for (j = 1; j <= 7; j++) {
        term_s = imul(term_s, iscale(t2, -1.0));
        term_s = idiv(term_s, ipt((double)(2 * j) * (double)(2 * j + 1)));
        s = iadd(s, term_s);
    }
    c = ipt(1.0); term_c = ipt(1.0);
    for (j = 1; j <= 7; j++) {
        term_c = imul(term_c, iscale(t2, -1.0));
        term_c = idiv(term_c, ipt((double)(2 * j - 1) * (double)(2 * j)));
        c = iadd(c, term_c);
    }
    I mt_iv = ipt(mt), p16_iv = ipt(1.0);
    for (j = 0; j < 16; j++) p16_iv = imul(p16_iv, mt_iv);
    I p17_iv = imul(p16_iv, mt_iv);
    s = iadd(s, isym(ihi(idiv(p17_iv, ipt(fact17)))));
    c = iadd(c, isym(ihi(idiv(p16_iv, ipt(fact16)))));
    if (!iintersect(s, iiv(-1.0, 1.0), &s)) s = iiv(-1.0, 1.0);
    if (!iintersect(c, iiv(-1.0, 1.0), &c)) c = iiv(-1.0, 1.0);
    q = ((k % 4) + 4) % 4;
    if (q == 0) { *sout = s; *cout = c; }
    else if (q == 1) { *sout = c; *cout = ineg(s); }
    else if (q == 2) { *sout = ineg(s); *cout = ineg(c); }
    else { *sout = ineg(c); *cout = s; }
}

static MAYBE_UNUSED I isin(I x) { I s, c; isincos(x, &s, &c); return s; }
static MAYBE_UNUSED I icos(I x) { I s, c; isincos(x, &s, &c); return c; }

/* ==================== Taylor Model TM6 on [0, S0] ==================== */

#define TM_DEG 10

typedef struct {
    I c[TM_DEG + 1];
    I rem;
    double s_max;
} TM;

static TM tm_zero(double smax) {
    TM r;
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = ipt(0.0);
    r.rem = ipt(0.0);
    r.s_max = smax;
    return r;
}

static TM tm_const(I v, double smax) {
    TM r = tm_zero(smax);
    r.c[0] = v;
    return r;
}

static TM tm_s(double smax) {
    TM r = tm_zero(smax);
    r.c[1] = ipt(1.0);
    return r;
}

static I tm_eval_range(const TM *a, I s_iv) {
    I acc = a->c[TM_DEG];
    int i;
    for (i = TM_DEG - 1; i >= 0; i--) {
        acc = iadd(a->c[i], imul(s_iv, acc));
    }
    return iadd(acc, a->rem);
}

static TM tm_add(TM a, TM b) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = iadd(a.c[i], b.c[i]);
    r.rem = iadd(a.rem, b.rem);
    return r;
}

static TM tm_sub(TM a, TM b) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = isub(a.c[i], b.c[i]);
    r.rem = isub(a.rem, b.rem);
    return r;
}

static TM tm_neg(TM a) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = ineg(a.c[i]);
    r.rem = ineg(a.rem);
    return r;
}

static TM tm_scale(TM a, I sc) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) r.c[i] = imul(a.c[i], sc);
    r.rem = imul(a.rem, sc);
    return r;
}

static TM tm_mul(TM a, TM b) {
    TM r = tm_zero(a.s_max);
    double sm = a.s_max;
    I s_iv = iiv(0.0, sm);
    I pa = ipt(0.0), pb = ipt(0.0);
    I tail = ipt(0.0);
    I spow[2 * TM_DEG + 1];
    int i, j;
    spow[0] = ipt(1.0);
    for (i = 1; i <= 2 * TM_DEG; i++) spow[i] = imul(spow[i - 1], s_iv);
    for (i = 0; i <= TM_DEG; i++) {
        pa = iadd(pa, imul(a.c[i], spow[i]));
        pb = iadd(pb, imul(b.c[i], spow[i]));
        for (j = 0; j <= TM_DEG; j++) {
            I pr = imul(a.c[i], b.c[j]);
            if (i + j <= TM_DEG) {
                r.c[i + j] = iadd(r.c[i + j], pr);
            } else {
                tail = iadd(tail, imul(pr, spow[i + j]));
            }
        }
    }
    r.rem = iadd(tail, iadd(iadd(imul(pa, b.rem), imul(a.rem, pb)), imul(a.rem, b.rem)));
    return r;
}

static TM tm_inv(TM a) {
    /* 1 / (a0 + h), where h = a - a0 has small range */
    I a0 = a.c[0];
    TM a0_tm = tm_const(a0, a.s_max);
    TM h = tm_sub(a, a0_tm);
    I inv0 = iinv(a0);
    TM r = tm_scale(h, ineg(inv0)); /* r = -h/a0 */
    I a_rng = tm_eval_range(&a, iiv(0.0, a.s_max));
    I r_rng = tm_eval_range(&r, iiv(0.0, a.s_max));
    I cur = tm_const(ipt(1.0), a.s_max).c[0]; /* unused */
    (void)cur;
    TM poly = tm_const(ipt(1.0), a.s_max);
    TM rp = tm_const(ipt(1.0), a.s_max);
    int k;
    for (k = 1; k <= TM_DEG; k++) {
        rp = tm_mul(rp, r);
        poly = tm_add(poly, rp);
    }
    /* Remainder of 1/(1 - r) = sum_{k=0}^D r^k + r^{D+1}/(1 - r) = ... + r^{D+1} * (a0 / a) */
    I r_pow = ipt(1.0);
    for (k = 0; k <= TM_DEG; k++) r_pow = imul(r_pow, r_rng);
    I tail_fac = idiv(imul(r_pow, a0), a_rng);
    poly.rem = iadd(poly.rem, tail_fac);
    return tm_scale(poly, inv0);
}

/* int_0^s f(t) dt */
static TM tm_int(TM a, I c0) {
    TM r = tm_zero(a.s_max);
    int i;
    r.c[0] = c0;
    for (i = 0; i < TM_DEG; i++) {
        r.c[i + 1] = idiv(a.c[i], ipt((double)(i + 1)));
    }
    /* Highest c[TM_DEG] * s^{TM_DEG+1}/(TM_DEG+1) + a.rem * s */
    double sm = a.s_max;
    I s_iv = iiv(0.0, sm);
    I s_high = ipt(1.0);
    for (i = 0; i <= TM_DEG; i++) s_high = imul(s_high, s_iv);
    r.rem = iadd(idiv(imul(a.c[TM_DEG], s_high), ipt((double)(TM_DEG + 1))),
                 imul(a.rem, s_iv));
    return r;
}

/* 1 / (4 * s^2) * int_0^s t * F(t) dt */
static TM tm_avg2_div4(TM a) {
    TM r = tm_zero(a.s_max);
    int i;
    for (i = 0; i <= TM_DEG; i++) {
        r.c[i] = idiv(a.c[i], ipt(4.0 * (double)(i + 2)));
    }
    /* 1/(4*s^2) * int_0^s t * a.rem dt in a.rem / 8 */
    r.rem = idiv(a.rem, ipt(8.0));
    return r;
}

/* Evaluate alternating power series in q2 = s * u^2 with interval coefficients */
static TM tm_alt_series(TM q2, const I *coeffs, int nterms, I rem_coeff) {
    TM sum = tm_const(coeffs[0], q2.s_max);
    TM qp = tm_const(ipt(1.0), q2.s_max);
    I q_rng = tm_eval_range(&q2, iiv(0.0, q2.s_max));
    I q_pow = ipt(1.0);
    int j;
    if (imag(q_rng) > 0.5) { g_bad = 1; return sum; }
    for (j = 1; j < nterms; j++) {
        qp = tm_mul(qp, q2);
        sum = tm_add(sum, tm_scale(qp, coeffs[j]));
    }
    for (j = 0; j < nterms; j++) q_pow = imul(q_pow, q_rng);
    /* Alternating series with |q_rng| <= 0.5 < 1: remainder bounded by |rem_coeff| * |q_rng|^nterms */
    I b_iv = imul(ipt(imag(rem_coeff)), ipt(imag(q_pow)));
    sum.rem = iadd(sum.rem, isym(ihi(b_iv)));
    return sum;
}

/* Dual Taylor Model (value, dc) for automatic shooting sensitivity w.r.t. c */
typedef struct { TM v, dv; } DTM;

static DTM dtm_const(I val, I dval, double smax) {
    DTM r; r.v = tm_const(val, smax); r.dv = tm_const(dval, smax); return r;
}
static DTM dtm_add(DTM a, DTM b) { DTM r; r.v = tm_add(a.v, b.v); r.dv = tm_add(a.dv, b.dv); return r; }
static DTM dtm_sub(DTM a, DTM b) { DTM r; r.v = tm_sub(a.v, b.v); r.dv = tm_sub(a.dv, b.dv); return r; }
static DTM dtm_neg(DTM a) { DTM r; r.v = tm_neg(a.v); r.dv = tm_neg(a.dv); return r; }
static DTM dtm_scale(DTM a, I sc) { DTM r; r.v = tm_scale(a.v, sc); r.dv = tm_scale(a.dv, sc); return r; }
static DTM dtm_mul(DTM a, DTM b) {
    DTM r;
    r.v = tm_mul(a.v, b.v);
    r.dv = tm_add(tm_mul(a.v, b.dv), tm_mul(a.dv, b.v));
    return r;
}
static DTM dtm_inv(DTM a) {
    DTM r;
    r.v = tm_inv(a.v);
    r.dv = tm_neg(tm_mul(a.dv, tm_mul(r.v, r.v)));
    return r;
}
static DTM dtm_int(DTM a, I c0, I dc0) {
    DTM r; r.v = tm_int(a.v, c0); r.dv = tm_int(a.dv, dc0); return r;
}
static DTM dtm_avg2_div4(DTM a) {
    DTM r; r.v = tm_avg2_div4(a.v); r.dv = tm_avg2_div4(a.dv); return r;
}

/* ==================== Certified Origin Solution on [0, R0_ORIG] ==================== */

typedef struct {
    TM u, z;     /* q(r) = pi - f(r) = r * u(s), z = du/ds */
    TM uc, zc;   /* d/dc of u, z */
    I c_iv;
} BgOrigin;

/* Alternating power series in q2 = q^2 with interval rational coefficients */
static void eval_origin_trig_series(TM q2, TM *S1, TM *C0, TM *D1, TM *D2) {
    I c_S1[7] = {
        ipt(1.0),
        idiv(ipt(-1.0), ipt(6.0)),
        idiv(ipt(1.0), ipt(120.0)),
        idiv(ipt(-1.0), ipt(5040.0)),
        idiv(ipt(1.0), ipt(362880.0)),
        idiv(ipt(-1.0), ipt(39916800.0)),
        idiv(ipt(1.0), ipt(6227020800.0))
    };
    I c_C0[7] = {
        ipt(1.0),
        idiv(ipt(-1.0), ipt(2.0)),
        idiv(ipt(1.0), ipt(24.0)),
        idiv(ipt(-1.0), ipt(720.0)),
        idiv(ipt(1.0), ipt(40320.0)),
        idiv(ipt(-1.0), ipt(3628800.0)),
        idiv(ipt(1.0), ipt(479001600.0))
    };
    I c_D1[7] = {
        idiv(ipt(4.0), ipt(6.0)),
        idiv(ipt(-16.0), ipt(120.0)),
        idiv(ipt(64.0), ipt(5040.0)),
        idiv(ipt(-256.0), ipt(362880.0)),
        idiv(ipt(1024.0), ipt(39916800.0)),
        idiv(ipt(-4096.0), ipt(6227020800.0)),
        idiv(ipt(16384.0), ipt(1307674368000.0))
    };
    I c_D2[7] = {
        idiv(ipt(-2.0), ipt(6.0)),
        idiv(ipt(4.0), ipt(120.0)),
        idiv(ipt(-6.0), ipt(5040.0)),
        idiv(ipt(8.0), ipt(362880.0)),
        idiv(ipt(-10.0), ipt(39916800.0)),
        idiv(ipt(12.0), ipt(6227020800.0)),
        idiv(ipt(-14.0), ipt(1307674368000.0))
    };
    *S1 = tm_alt_series(q2, c_S1, 7, idiv(ipt(1.0), ipt(87178291200.0)));
    *C0 = tm_alt_series(q2, c_C0, 7, idiv(ipt(1.0), ipt(6227020800.0)));
    *D1 = tm_alt_series(q2, c_D1, 7, idiv(ipt(65536.0), ipt(355687428096000.0)));
    *D2 = tm_alt_series(q2, c_D2, 7, idiv(ipt(16.0), ipt(355687428096000.0)));
}

/* Derivatives w.r.t. q2 for dual propagation */
static void eval_origin_trig_dual(DTM q2, DTM *S1, DTM *C0, DTM *D1, DTM *D2) {
    I f18_19 = imul(ipt(355687428096000.0), ipt(342.0)); /* 17! * 18 * 19 = 19!, exact factors < 2^53 */
    I c_S1p[7] = {
        idiv(ipt(-1.0), ipt(6.0)),
        idiv(ipt(2.0), ipt(120.0)),
        idiv(ipt(-3.0), ipt(5040.0)),
        idiv(ipt(4.0), ipt(362880.0)),
        idiv(ipt(-5.0), ipt(39916800.0)),
        idiv(ipt(6.0), ipt(6227020800.0)),
        idiv(ipt(-7.0), ipt(1307674368000.0))
    };
    I c_C0p[7] = {
        idiv(ipt(-1.0), ipt(2.0)),
        idiv(ipt(2.0), ipt(24.0)),
        idiv(ipt(-3.0), ipt(720.0)),
        idiv(ipt(4.0), ipt(40320.0)),
        idiv(ipt(-5.0), ipt(3628800.0)),
        idiv(ipt(6.0), ipt(479001600.0)),
        idiv(ipt(-7.0), ipt(87178291200.0))
    };
    I c_D1p[7] = {
        idiv(ipt(-16.0), ipt(120.0)),
        idiv(ipt(128.0), ipt(5040.0)),
        idiv(ipt(-768.0), ipt(362880.0)),
        idiv(ipt(4096.0), ipt(39916800.0)),
        idiv(ipt(-20480.0), ipt(6227020800.0)),
        idiv(ipt(98304.0), ipt(1307674368000.0)),
        idiv(ipt(-458752.0), ipt(355687428096000.0))
    };
    I c_D2p[7] = {
        idiv(ipt(4.0), ipt(120.0)),
        idiv(ipt(-12.0), ipt(5040.0)),
        idiv(ipt(24.0), ipt(362880.0)),
        idiv(ipt(-40.0), ipt(39916800.0)),
        idiv(ipt(60.0), ipt(6227020800.0)),
        idiv(ipt(-84.0), ipt(1307674368000.0)),
        idiv(ipt(112.0), ipt(355687428096000.0))
    };
    TM s1p = tm_alt_series(q2.v, c_S1p, 7, idiv(ipt(8.0), ipt(355687428096000.0)));
    TM c0p = tm_alt_series(q2.v, c_C0p, 7, idiv(ipt(8.0), ipt(20922789888000.0)));
    TM d1p = tm_alt_series(q2.v, c_D1p, 7, idiv(ipt(2097152.0), f18_19));
    TM d2p = tm_alt_series(q2.v, c_D2p, 7, idiv(ipt(144.0), f18_19));
    eval_origin_trig_series(q2.v, &S1->v, &C0->v, &D1->v, &D2->v);
    S1->dv = tm_mul(s1p, q2.dv);
    C0->dv = tm_mul(c0p, q2.dv);
    D1->dv = tm_mul(d1p, q2.dv);
    D2->dv = tm_mul(d2p, q2.dv);
}

static int certify_bg_origin(I c_iv, BgOrigin *out, I y_end[4]) {
    /* y_end = [f(r0), f'(r0), df/dc(r0), df'/dc(r0)] */
    double smax = S0_ORIG;
    I m2 = ipt(0.5);
    DTM z = dtm_const(ipt(0.0), ipt(0.0), smax);
    DTM s_tm;
    int it, k;
    s_tm.v = tm_s(smax);
    s_tm.dv = tm_zero(smax);

    /* 8 non-verified polynomial seed iterations */
    for (it = 0; it < 8; it++) {
        DTM u = dtm_int(z, c_iv, ipt(1.0));
        DTM u2 = dtm_mul(u, u);
        DTM q2 = dtm_mul(s_tm, u2);
        DTM S1, C0, D1, D2;
        eval_origin_trig_dual(q2, &S1, &C0, &D1, &D2);
        DTM denom = dtm_add(dtm_const(ipt(1.0), ipt(0.0), smax), dtm_mul(u2, dtm_mul(S1, S1)));
        DTM t1 = dtm_scale(dtm_mul(u2, dtm_mul(S1, dtm_sub(C0, S1))), ipt(4.0));
        t1 = dtm_mul(t1, z);
        DTM t2 = dtm_scale(dtm_mul(s_tm, dtm_mul(dtm_mul(z, z), dtm_mul(u, dtm_mul(S1, C0)))), ipt(4.0));
        DTM t3 = dtm_mul(dtm_mul(u2, u), dtm_add(D1, dtm_mul(u2, dtm_mul(S1, D2))));
        DTM t4 = dtm_scale(dtm_mul(u, S1), m2);
        DTM rhs = dtm_add(dtm_add(t1, t2), dtm_add(t3, t4));
        z = dtm_neg(dtm_avg2_div4(dtm_mul(rhs, dtm_inv(denom))));
        z.v.rem = ipt(0.0);
        z.dv.rem = ipt(0.0);
    }

    /* Inflate remainders and certify Banach contraction: T(z) subset z */
    z.v.rem = isym(1e-6);
    z.dv.rem = isym(1e-5);
    int ok = 0;
    for (it = 0; it < 16; it++) {
        DTM u = dtm_int(z, c_iv, ipt(1.0));
        DTM u2 = dtm_mul(u, u);
        DTM q2 = dtm_mul(s_tm, u2);
        DTM S1, C0, D1, D2;
        eval_origin_trig_dual(q2, &S1, &C0, &D1, &D2);
        DTM denom = dtm_add(dtm_const(ipt(1.0), ipt(0.0), smax), dtm_mul(u2, dtm_mul(S1, S1)));
        DTM t1 = dtm_scale(dtm_mul(u2, dtm_mul(S1, dtm_sub(C0, S1))), ipt(4.0));
        t1 = dtm_mul(t1, z);
        DTM t2 = dtm_scale(dtm_mul(s_tm, dtm_mul(dtm_mul(z, z), dtm_mul(u, dtm_mul(S1, C0)))), ipt(4.0));
        DTM t3 = dtm_mul(dtm_mul(u2, u), dtm_add(D1, dtm_mul(u2, dtm_mul(S1, D2))));
        DTM t4 = dtm_scale(dtm_mul(u, S1), m2);
        DTM rhs = dtm_add(dtm_add(t1, t2), dtm_add(t3, t4));
        DTM z_new = dtm_neg(dtm_avg2_div4(dtm_mul(rhs, dtm_inv(denom))));
        if (g_bad) return 0;
        int sub = 1;
        for (k = 0; k <= TM_DEG; k++) {
            if (!isubset(z_new.v.c[k], z.v.c[k])) sub = 0;
            if (!isubset(z_new.dv.c[k], z.dv.c[k])) sub = 0;
        }
        if (!isubset(z_new.v.rem, z.v.rem)) sub = 0;
        if (!isubset(z_new.dv.rem, z.dv.rem)) sub = 0;
        z = z_new;
        if (sub && it >= 4) { ok = 1; break; }
        /* slight inflation if coefficients shift slightly */
        if (it < 4) {
            for (k = 0; k <= TM_DEG; k++) {
                z.v.c[k] = iadd(z.v.c[k], isym(1e-13));
                z.dv.c[k] = iadd(z.dv.c[k], isym(1e-12));
            }
            z.v.rem = iadd(z.v.rem, isym(1e-13));
            z.dv.rem = iadd(z.dv.rem, isym(1e-12));
        }
    }
    if (!ok) return 0;

    DTM u_fin = dtm_int(z, c_iv, ipt(1.0));
    /* Rigorous Banach contraction Lipschitz constant L_orig < 1 on C^0([0, smax]) */
    {
        I s_rng = iiv(0.0, smax);
        I u_rng = tm_eval_range(&u_fin.v, s_rng);
        I z_rng = tm_eval_range(&z.v, s_rng);
        I u2_rng = isq(u_rng), u3_rng = imul(u2_rng, u_rng);
        I q2_rng = imul(s_rng, u2_rng);
        if (ihi(q2_rng) > 0.5) return 0;
        DTM q2_d = { tm_const(q2_rng, smax), tm_const(ipt(1.0), smax) };
        DTM S1_d, C0_d, D1_d, D2_d;
        eval_origin_trig_dual(q2_d, &S1_d, &C0_d, &D1_d, &D2_d);
        I S1_r = iadd(S1_d.v.c[0], S1_d.v.rem), S1p_r = iadd(S1_d.dv.c[0], S1_d.dv.rem);
        I C0_r = iadd(C0_d.v.c[0], C0_d.v.rem), C0p_r = iadd(C0_d.dv.c[0], C0_d.dv.rem);
        I D1_r = iadd(D1_d.v.c[0], D1_d.v.rem), D1p_r = iadd(D1_d.dv.c[0], D1_d.dv.rem);
        I D2_r = iadd(D2_d.v.c[0], D2_d.v.rem), D2p_r = iadd(D2_d.dv.c[0], D2_d.dv.rem);
        I sr_r = imul(u_rng, S1_r);
        I den_r = iadd(ipt(1.0), isq(sr_r));
        I su2_2 = iscale(q2_rng, 2.0);
        /* Exact chain-rule partial derivatives of rhs(s, u, z) / den(s, u) */
        I drhs_dz = iadd(iscale(imul(u2_rng, imul(S1_r, isub(C0_r, S1_r))), 4.0),
                         iscale(imul(s_rng, imul(z_rng, imul(u_rng, imul(S1_r, C0_r)))), 8.0));
        I Lip_z = idiv(ipt(imag(drhs_dz)), ipt(ilo(den_r)));

        I dt1_du = imul(iscale(z_rng, 4.0),
                        iadd(iscale(imul(u_rng, imul(S1_r, isub(C0_r, S1_r))), 2.0),
                             imul(su2_2, imul(u_rng, iadd(imul(S1p_r, isub(C0_r, S1_r)),
                                                          imul(S1_r, isub(C0p_r, S1p_r)))))));
        I dt2_du = imul(iscale(imul(s_rng, isq(z_rng)), 4.0),
                        iadd(imul(S1_r, C0_r),
                             imul(su2_2, iadd(imul(S1p_r, C0_r), imul(S1_r, C0p_r)))));
        I dt3_du = iadd(iadd(iscale(imul(u2_rng, D1_r), 3.0), imul(su2_2, imul(u2_rng, D1p_r))),
                        iadd(iscale(imul(isq(u2_rng), imul(S1_r, D2_r)), 5.0),
                             imul(su2_2, imul(isq(u2_rng), iadd(imul(S1p_r, D2_r), imul(S1_r, D2p_r))))));
        I dt4_du = iscale(C0_r, 0.5); /* d/du(0.5 * u * S1(s*u^2)) = 0.5 * C0(s*u^2) */
        I drhs_du = iadd(iadd(dt1_du, dt2_du), iadd(dt3_du, dt4_du));
        I rhs_r = iadd(iadd(iscale(imul(u2_rng, imul(S1_r, imul(isub(C0_r, S1_r), z_rng))), 4.0),
                            iscale(imul(s_rng, imul(isq(z_rng), imul(u_rng, imul(S1_r, C0_r)))), 4.0)),
                       iadd(imul(u3_rng, iadd(D1_r, imul(u2_rng, imul(S1_r, D2_r)))),
                            iscale(sr_r, 0.5)));
        I dden_du = iscale(imul(sr_r, C0_r), 2.0); /* d/du(1 + (u*S1)^2) = 2*(u*S1)*C0 */
        I Lip_u = iadd(idiv(ipt(imag(drhs_du)), ipt(ilo(den_r))),
                       idiv(ipt(imag(imul(dden_du, rhs_r))), isq(ipt(ilo(den_r)))));
        I L_orig = iscale(iadd(Lip_z, imul(ipt(smax), Lip_u)), 0.125);
        if (g_bad || ihi(L_orig) >= 0.5) return 0; /* strict contraction Lip < 0.5 < 1 for both z and dz/dc */
    }
    out->u = u_fin.v;
    out->z = z.v;
    out->uc = u_fin.dv;
    out->zc = z.dv;
    out->c_iv = c_iv;

    I s0 = ipt(smax), r0 = ipt(R0_ORIG), pi = iconst_pi();
    I u0 = tm_eval_range(&out->u, s0);
    I z0 = tm_eval_range(&out->z, s0);
    I uc0 = tm_eval_range(&out->uc, s0);
    I zc0 = tm_eval_range(&out->zc, s0);
    /* f = pi - r0*u0, f' = -(u0 + 2*s0*z0) */
    y_end[0] = isub(pi, imul(r0, u0));
    y_end[1] = ineg(iadd(u0, iscale(imul(s0, z0), 2.0)));
    y_end[2] = ineg(imul(r0, uc0));
    y_end[3] = ineg(iadd(uc0, iscale(imul(s0, zc0), 2.0)));
    return !g_bad;
}

/* ==================== Certified Asymptotic Tail on [R_EXT, inf) ==================== */

#define TAIL_N 10

typedef struct {
    I c_inf;
    double delta0; /* |delta(r)| <= delta0 for r >= R_EXT */
    double delta1; /* |delta'(r)| <= delta1 for r >= R_EXT */
    I fR, fpR;
    I dfR_dc, dfpR_dc;
    double f_env;   /* |f(r)| <= f_env * e^{-mr}/sqrt(r) for r >= R_EXT */
    double fp_env;  /* |f'(r)| <= fp_env * e^{-mr}/sqrt(r) */
    double fpp_env; /* |f''(r)| <= fpp_env * e^{-mr}/sqrt(r) */
} BgTail;

static int certify_bg_tail(I c_inf, BgTail *out) {
    I m = isqrt(ipt(0.5));
    I R = ipt(R_EXT);
    I invR = iinv(R);
    I a[TAIL_N + 1];
    int j;
    a[0] = ipt(1.0);
    for (j = 0; j < TAIL_N; j++) {
        /* a_{j+1} = -((j+1.5)*(j-0.5)) / (2*m*(j+1)) * a_j */
        I num = imul(ipt((double)j + 1.5), ipt((double)j - 0.5));
        I den = imul(iscale(m, 2.0), ipt((double)(j + 1)));
        a[j + 1] = ineg(imul(idiv(num, den), a[j]));
    }
    /* Linear residual of w0 = sum_{j=0}^N a_j r^{-j}:
     * w0'' - 2m w0' - 3/(4 r^2) w0 = ((N+1.5)*(N-0.5) * a_N) / r^{N+2} */
    I res_coeff = imul(imul(ipt((double)TAIL_N + 1.5), ipt((double)TAIL_N - 0.5)), a[TAIL_N]);
    double mag_res_c = imag(res_coeff);

    /* Evaluate w0(R) and w0'(R) */
    I w0R = ipt(0.0), w0pR = ipt(0.0);
    I rpow = ipt(1.0); /* R^{-j} */
    for (j = 0; j <= TAIL_N; j++) {
        w0R = iadd(w0R, imul(a[j], rpow));
        if (j >= 1) {
            w0pR = iadd(w0pR, imul(imul(ipt(-(double)j), a[j]), imul(rpow, invR)));
        }
        rpow = imul(rpow, invR);
    }

    /* Upper bounds on |w0(r)|, |w0'(r)|, |w0''(r)| and lower bound on w0(r) on [R_EXT, inf) in I */
    I w0_max_iv = ipt(0.0), w0p_max_iv = ipt(0.0), w0pp_max_iv = ipt(0.0), w0_abs_tail = ipt(0.0);
    I rinv_pow = ipt(1.0);
    for (j = 0; j <= TAIL_N; j++) {
        I aj_abs = ipt(imag(a[j]));
        w0_max_iv = iadd(w0_max_iv, imul(aj_abs, rinv_pow));
        if (j >= 1) {
            w0_abs_tail = iadd(w0_abs_tail, imul(aj_abs, rinv_pow));
            w0p_max_iv = iadd(w0p_max_iv, imul(ipt((double)j), imul(aj_abs, imul(rinv_pow, invR))));
            w0pp_max_iv = iadd(w0pp_max_iv, imul(ipt((double)(j * (j + 1))),
                                                imul(aj_abs, imul(rinv_pow, isq(invR)))));
        }
        rinv_pow = imul(rinv_pow, invR);
    }
    I w0_min_iv = isub(ipt(1.0), w0_abs_tail);
    if (!ipos(w0_min_iv)) return 0;

    I emR = iexp(ineg(imul(m, R)));
    I sqR = isqrt(R);
    I eps0 = idiv(emR, sqR); /* e^{-mR} / sqrt(R) */
    I cinf_mag = ipt(imag(c_inf));
    I cinf_lo = ipt(ilo(c_inf));
    if (!ipos(cinf_lo)) return 0;
    I R2 = isq(R);
    I R3 = imul(R2, R);
    I m2 = ipt(0.5);
    I m_plus = iadd(m, iscale(invR, 0.5));
    I rN1 = ipt(1.0), rN2;
    for (j = 0; j < TAIL_N + 1; j++) rN1 = imul(rN1, R);
    rN2 = imul(rN1, R);
    I res_iv = ipt(mag_res_c);

    /* Banach contraction on (delta0, delta1) in pure interval arithmetic (no f'' circularity) */
    I d0_iv = ipt(1e-8), d1_iv = ipt(1e-8);
    I nl_fin = ipt(0.0), L_tail = ipt(1.0);
    int it, ok = 0;
    for (it = 0; it < 20; it++) {
        I w_b = iadd(w0_max_iv, d0_iv);
        I wp_b = iadd(w0p_max_iv, d1_iv);
        I inv_eps_f = imul(cinf_mag, eps0);
        I f_b = imul(inv_eps_f, w_b);
        I fp_b = imul(inv_eps_f, iadd(wp_b, imul(m_plus, w_b)));
        /* Eliminate f'' via ODE (6): |f''| <= ((1/R + f_b^2/R^3)*fp_b + fp_b^2*f_b/R^2 + f_b/R^2 + 0.5*f_b) */
        I f_b2 = isq(f_b), f_b3 = imul(f_b2, f_b);
        I fpp_b = iadd(imul(iadd(invR, idiv(f_b2, R3)), fp_b),
                       iadd(idiv(imul(isq(fp_b), f_b), R2),
                            iadd(idiv(f_b, R2), iscale(f_b, 0.5))));
        /* NL/(r*eps) bound using |sin f|<=|f|, |f - sin f cos f|<=(2/3)|f|^3, |f - sin f|<=(1/6)|f|^3 */
        I t_fpp = imul(idiv(f_b2, R2), idiv(fpp_b, inv_eps_f));
        I t_fp1 = imul(idiv(f_b2, R3), idiv(fp_b, inv_eps_f));
        I t_fp2 = idiv(idiv(imul(isq(fp_b), f_b), R2), inv_eps_f);
        I t_sc  = imul(idiv(ipt(2.0), ipt(3.0)), idiv(idiv(f_b3, R2), inv_eps_f));
        I t_m2  = imul(idiv(ipt(1.0), ipt(12.0)), idiv(f_b3, inv_eps_f));
        I nl_b  = iadd(iadd(t_fpp, t_fp1), iadd(t_fp2, iadd(t_sc, t_m2)));

        I two_m = iscale(m, 2.0);
        I lin_c = idiv(ipt(0.75), two_m);
        I d1_new = iadd(idiv(res_iv, imul(two_m, rN2)),
                        iadd(idiv(imul(lin_c, d0_iv), R2),
                             idiv(nl_b, iscale(m, 4.0))));
        I d0_new = iadd(idiv(res_iv, imul(two_m, imul(ipt((double)(TAIL_N + 1)), rN1))),
                        iadd(idiv(imul(lin_c, d0_iv), R),
                             idiv(nl_b, iscale(m2, 8.0))));
        /* Contraction Lipschitz factor L_tail on weighted norm max(|d0|, |d1|*R) via exact partial derivatives */
        I df_da = inv_eps_f;
        I dfp_da = imul(inv_eps_f, iadd(invR, m_plus));
        I df_b2 = iscale(imul(f_b, df_da), 2.0);
        I dfp_b2 = iscale(imul(fp_b, dfp_da), 2.0);
        I df_b3 = iscale(imul(f_b2, df_da), 3.0);
        I dfpp_da = iadd(iadd(imul(iadd(invR, idiv(f_b2, R3)), dfp_da), imul(idiv(df_b2, R3), fp_b)),
                         iadd(idiv(iadd(imul(dfp_b2, f_b), imul(isq(fp_b), df_da)), R2),
                              iadd(idiv(df_da, R2), iscale(df_da, 0.5))));
        I dt_fpp = idiv(iadd(imul(idiv(df_b2, R2), fpp_b), imul(idiv(f_b2, R2), dfpp_da)), inv_eps_f);
        I dt_fp1 = idiv(iadd(imul(idiv(df_b2, R3), fp_b), imul(idiv(f_b2, R3), dfp_da)), inv_eps_f);
        I dt_fp2 = idiv(idiv(iadd(imul(dfp_b2, f_b), imul(isq(fp_b), df_da)), R2), inv_eps_f);
        I dt_sc  = imul(idiv(ipt(2.0), ipt(3.0)), idiv(idiv(df_b3, R2), inv_eps_f));
        I dt_m2  = imul(idiv(ipt(1.0), ipt(12.0)), idiv(df_b3, inv_eps_f));
        I dnl_da = iadd(iadd(dt_fpp, dt_fp1), iadd(dt_fp2, iadd(dt_sc, dt_m2)));
        I lip_lin = idiv(lin_c, R);
        I lip_nl0 = idiv(dnl_da, iscale(m2, 8.0));
        I lip_nl1 = idiv(imul(R, dnl_da), iscale(m, 4.0));
        I lip_nl = (ihi(lip_nl0) > ihi(lip_nl1)) ? lip_nl0 : lip_nl1;
        L_tail = iadd(lip_lin, lip_nl);
        /* Strict self-map + contraction check */
        if (ihi(d0_new) < ilo(d0_iv) && ihi(d1_new) < ilo(d1_iv) && ihi(L_tail) < 0.25 && it >= 2) {
            d0_iv = ipt(ihi(d0_new));
            d1_iv = ipt(ihi(d1_new));
            nl_fin = nl_b;
            ok = 1;
            break;
        }
        d0_iv = ipt(ihi(iadd(iscale(d0_new, 1.5), ipt(1e-15))));
        d1_iv = ipt(ihi(iadd(iscale(d1_new, 1.5), ipt(1e-15))));
    }
    if (!ok || g_bad) return 0;

    /* Check global f'(r) < 0 on [R_EXT, inf): w0'(r) + delta'(r) < (m + 1/(2r)) (w0(r) + delta(r)) */
    I fp_neg_margin = isub(imul(m, isub(w0_min_iv, d0_iv)), iadd(w0p_max_iv, d1_iv));
    if (!ipos(fp_neg_margin)) return 0;

    I eps = imul(c_inf, eps0);
    I d0_sym = isym(ihi(d0_iv));
    I d1_sym = isym(ihi(d1_iv));
    I wR = iadd(w0R, d0_sym);
    I wpR = iadd(w0pR, d1_sym);
    out->c_inf = c_inf;
    out->delta0 = ihi(d0_iv);
    out->delta1 = ihi(d1_iv);
    out->fR = imul(eps, wR);
    out->fpR = imul(eps, isub(wpR, imul(m_plus, wR)));
    /* Rigorous sensitivity bound via contraction on C_0^1([R, inf)) with weighted norm
     * ||(delta, delta')||_w = max(||delta||_inf, R ||delta'||_inf):
     *   ||(d_delta/dc_inf, d_delta'/dc_inf)||_w <= max(||dPsi_0/dc_inf||_inf, R ||dPsi_1/dc_inf||_inf) / (1 - L_tail).
     * Exact derivative of f''/eps - L w.r.t. c_inf at fixed (w = f/eps, u = f'/eps):
     *   L = -u/r + w/r^2 + w/2, S = sin(f)*cos(f), p = sin^2(f)/r^2, q = p/(1+p),
     *   H = p*u/r - fp^2*S/(r^2*eps) + (S - f)/(r^2*eps) + (sin(f) - f)/(2*eps),
     *   f''/eps = (L + H)/(1 + p),  f''/eps - L = (1 - q)*H - q*L,
     *   d_c(f''/eps - L) = (1 - q)*H_c - q_c*(L + H).
     * Using |1 - q| <= 1, |q_c| <= |p_c| <= 2*f_b^2/(c_lo*R^2), |S| <= |f|, |S'| <= 1,
     * |f*cos(2f) - S| <= (4/3)*|f|^3, and |f*cos(f) - sin(f)| <= (1/3)*|f|^3: */
    I one_m_L = isub(ipt(1.0), ipt(ihi(L_tail)));
    I w_b_fin = iadd(w0_max_iv, d0_iv);
    I uw_fin = iadd(iadd(w0p_max_iv, d1_iv), imul(m_plus, w_b_fin));
    I fb_fin = imul(imul(cinf_mag, eps0), w_b_fin);
    I fpb_fin = imul(imul(cinf_mag, eps0), uw_fin);
    I fb2_fin = isq(fb_fin), fpb2_fin = isq(fpb_fin);
    I qp_bnd = idiv(fb2_fin, R2);
    I dqp_dc = idiv(iscale(fb2_fin, 2.0), imul(cinf_lo, R2));
    I lpH_bnd = iadd(imul(iadd(ipt(1.0), qp_bnd), idiv(uw_fin, R)),
                     iadd(idiv(imul(fpb2_fin, w_b_fin), R2),
                          iadd(idiv(w_b_fin, R2), iscale(w_b_fin, 0.5))));
    I dH1_dc = imul(dqp_dc, idiv(uw_fin, R));
    I dH2_dc = idiv(iscale(imul(fpb2_fin, w_b_fin), 2.0), imul(cinf_lo, R2));
    I trig_c = idiv(imul(fb2_fin, w_b_fin), cinf_lo);
    I dH3_dc = idiv(iscale(trig_c, 4.0), iscale(R2, 3.0));
    I dH4_dc = idiv(trig_c, ipt(6.0));
    I dH_dc  = iadd(dH1_dc, iadd(dH2_dc, iadd(dH3_dc, dH4_dc)));
    I dnl_dc = iadd(imul(dqp_dc, lpH_bnd), dH_dc);
    I psi0_dc = idiv(dnl_dc, iscale(m2, 8.0));
    I psi1_dc = idiv(dnl_dc, iscale(m, 4.0));
    I R_psi1_dc = imul(R, psi1_dc);
    I max_dc = (ihi(R_psi1_dc) > ihi(psi0_dc)) ? R_psi1_dc : psi0_dc;
    I d_d0_dc = idiv(max_dc, one_m_L);
    I d_d1_dc = idiv(d_d0_dc, R);
    I d0_dc_sym = isym(ihi(d_d0_dc));
    I d1_dc_sym = isym(ihi(d_d1_dc));
    I wR_dc = iadd(wR, imul(cinf_mag, d0_dc_sym));
    I wpR_dc = iadd(wpR, imul(cinf_mag, d1_dc_sym));
    out->dfR_dc = imul(eps0, wR_dc);
    out->dfpR_dc = imul(eps0, isub(wpR_dc, imul(m_plus, wR_dc)));
    out->f_env = ihi(imul(cinf_mag, iadd(w0_max_iv, d0_iv)));
    out->fp_env = ihi(imul(cinf_mag, iadd(iadd(w0p_max_iv, d1_iv), imul(m_plus, iadd(w0_max_iv, d0_iv)))));
    /* Bound |delta''(r)| <= 2*m*delta1 + (res_coeff/R^{N+2} + 0.75/R^2*delta0 + nl_fin) from the tail ODE */
    I dpp_max_iv = iadd(imul(iscale(m, 2.0), d1_iv),
                        iadd(idiv(res_iv, rN2),
                             iadd(idiv(imul(ipt(0.75), d0_iv), R2), nl_fin)));
    out->fpp_env = ihi(imul(cinf_mag, iadd(iadd(w0pp_max_iv, dpp_max_iv),
                                           iadd(iscale(imul(m_plus, iadd(w0p_max_iv, d1_iv)), 2.0),
                                                imul(iadd(m2, iadd(idiv(m, R), idiv(ipt(0.75), R2))),
                                                     iadd(w0_max_iv, d0_iv))))));
    return !g_bad;
}

/* ==================== Order-12 AD Taylor + 2D Lohner QR Integrator ==================== */

typedef struct {
    I c[ODE_ORD + 1];
} Poly12;

static void poly12_mul(const Poly12 *a, const Poly12 *b, Poly12 *out, int deg) {
    int i, j;
    for (i = 0; i <= deg; i++) {
        I s = ipt(0.0);
        for (j = 0; j <= i; j++) s = iadd(s, imul(a->c[j], b->c[i - j]));
        out->c[i] = s;
    }
}

/* Compute Taylor jet of (f, fp, S=sin(f), C=cos(f)) up to order ODE_ORD around r_c */
static BS_NOINLINE int bg_taylor_jet(I r_c, I f0, I fp0, Poly12 *pf, Poly12 *pfp, Poly12 *pS, Poly12 *pC, int deg) {
    int k, j;
    I S0, C0;
    Poly12 pr, pr2, pS2, pSC, pA, pB1, pfp2, prhs;
    isincos(f0, &S0, &C0);
    for (k = 0; k <= ODE_ORD; k++) {
        pf->c[k] = ipt(0.0); pfp->c[k] = ipt(0.0);
        pS->c[k] = ipt(0.0); pC->c[k] = ipt(0.0);
        pr.c[k] = ipt(0.0); pr2.c[k] = ipt(0.0);
    }
    pf->c[0] = f0;
    pfp->c[0] = fp0;
    pS->c[0] = S0;
    pC->c[0] = C0;
    pr.c[0] = r_c; pr.c[1] = ipt(1.0);
    pr2.c[0] = isq(r_c); pr2.c[1] = iscale(r_c, 2.0); pr2.c[2] = ipt(1.0);

    for (k = 0; k < deg; k++) {
        /* Compute k-th Taylor coefficient of f''(t):
         * A(t) = r^2 + S^2  (multiplying ODE by r!)
         * (r^2 + S^2) f'' = -(r - S^2/r) f' - f'^2 S C + S C + 0.5 r^2 S
         * Wait: multiply by r^2 instead to avoid ANY division by r in polynomial!
         * r * (r^2 + S^2) f'' = -(r^2 - S^2) f' - r f'^2 S C + r S C + 0.5 r^3 S! */
        if (k > 0) {
            /* Update S_k, C_k from f_1..f_k and C_0..C_{k-1}, S_0..S_{k-1} */
            I sk = ipt(0.0), ck = ipt(0.0);
            for (j = 1; j <= k; j++) {
                I jf = iscale(pf->c[j], (double)j);
                sk = iadd(sk, imul(jf, pC->c[k - j]));
                ck = isub(ck, imul(jf, pS->c[k - j]));
            }
            pS->c[k] = idiv(sk, ipt((double)k));
            pC->c[k] = idiv(ck, ipt((double)k));
        }
        /* Now evaluate k-th coeff of LHS factor L(t) = r*(r^2 + S^2) and RHS R(t) */
        poly12_mul(pS, pS, &pS2, k);
        poly12_mul(pS, pC, &pSC, k);
        poly12_mul(pfp, pfp, &pfp2, k);
        /* pA = r * (r^2 + S^2) */
        Poly12 r2_pS2;
        for (j = 0; j <= k; j++) r2_pS2.c[j] = iadd(pr2.c[j], pS2.c[j]);
        poly12_mul(&pr, &r2_pS2, &pA, k);
        /* pB1 = r^2 - S^2 */
        for (j = 0; j <= k; j++) pB1.c[j] = isub(pr2.c[j], pS2.c[j]);
        /* RHS = -B1 * fp - r * fp^2 * SC + r * SC + 0.5 * r^3 * S */
        Poly12 t_b1fp, t_fp2sc, t_rfp2sc, t_rsc, t_r3, t_r3s;
        poly12_mul(&pB1, pfp, &t_b1fp, k);
        poly12_mul(&pfp2, &pSC, &t_fp2sc, k);
        poly12_mul(&pr, &t_fp2sc, &t_rfp2sc, k);
        poly12_mul(&pr, &pSC, &t_rsc, k);
        poly12_mul(&pr2, &pr, &t_r3, k);
        poly12_mul(&t_r3, pS, &t_r3s, k);
        for (j = 0; j <= k; j++) {
            prhs.c[j] = iadd(isub(t_rsc.c[j], iadd(t_b1fp.c[j], t_rfp2sc.c[j])),
                             iscale(t_r3s.c[j], 0.5));
        }
        /* Solve sum_{j=0}^k A_{k-j} * fpp_j = rhs_k */
        I acc = prhs.c[k];
        for (j = 0; j < k; j++) {
            acc = isub(acc, imul(pA.c[k - j], iscale(pfp->c[j + 1], (double)(j + 1))));
        }
        I fpp_k = idiv(acc, pA.c[0]);
        pfp->c[k + 1] = idiv(fpp_k, ipt((double)(k + 1)));
        pf->c[k + 1] = idiv(pfp->c[k], ipt((double)(k + 1)));
        if (g_bad) return 0;
    }
    if (deg > 0) {
        I sk = ipt(0.0), ck = ipt(0.0);
        for (j = 1; j <= deg; j++) {
            I jf = iscale(pf->c[j], (double)j);
            sk = iadd(sk, imul(jf, pC->c[deg - j]));
            ck = isub(ck, imul(jf, pS->c[deg - j]));
        }
        pS->c[deg] = idiv(sk, ipt((double)deg));
        pC->c[deg] = idiv(ck, ipt((double)deg));
    }
    return 1;
}

/* Evaluate variational jet for (v_f, v_fp) along the certified background jet */
static BS_NOINLINE int bg_var_jet(I r_c, const Poly12 *pf, const Poly12 *pfp, const Poly12 *pS, const Poly12 *pC,
                      I vf0, I vfp0, Poly12 *pvf, Poly12 *pvfp, int deg) {
    /* Linearization of r*(r^2 + S^2) f'' + (r^2 - S^2) f' + r f'^2 S C - r S C - 0.5 r^3 S = 0:
     * Let dS = C * vf, dC = -S * vf!
     * Then:
     *   r*(r^2 + S^2) v_f'' + [2*r*S*C*f'' - 2*S*C*f' + r*f'^2*(C^2-S^2) - r*(C^2-S^2) - 0.5*r^3*C] v_f
     *   + [(r^2 - S^2) + 2*r*f'*S*C] v_f' = 0!
     * Wait: check signs!
     * L(f) = r*(r^2+S^2) f'' + (r^2-S^2) f' + r f'^2 S C - r S C - 0.5 r^3 S = 0.
     * d/df (S^2) = 2 S C; d/df (S C) = C^2 - S^2; d/df (-0.5 r^3 S) = -0.5 r^3 C! */
    int k, j;
    if (deg < 0 || deg > ODE_ORD) return 0;
    Poly12 pr = {{{0}}}, pr2 = {{{0}}}, pr3 = {{{0}}}, pS2 = {{{0}}}, pC2 = {{{0}}}, pSC = {{{0}}};
    Poly12 pC2mS2 = {{{0}}}, pfpp = {{{0}}}, pA = {{{0}}}, pCoef_vf = {{{0}}}, pCoef_vfp = {{{0}}};
    for (k = 0; k <= deg; k++) { pr.c[k] = ipt(0.0); pr2.c[k] = ipt(0.0); }
    pr.c[0] = r_c; pr.c[1] = ipt(1.0);
    pr2.c[0] = isq(r_c); pr2.c[1] = iscale(r_c, 2.0); pr2.c[2] = ipt(1.0);
    poly12_mul(&pr2, &pr, &pr3, deg);
    poly12_mul(pS, pS, &pS2, deg);
    poly12_mul(pC, pC, &pC2, deg);
    poly12_mul(pS, pC, &pSC, deg);
    for (k = 0; k <= deg; k++) pC2mS2.c[k] = isub(pC2.c[k], pS2.c[k]);
    for (k = 0; k < deg; k++) pfpp.c[k] = iscale(pfp->c[k + 1], (double)(k + 1));
    pfpp.c[deg] = ipt(0.0);
    (void)pf;

    Poly12 r2_pS2 = {{{0}}};
    for (k = 0; k <= deg; k++) r2_pS2.c[k] = iadd(pr2.c[k], pS2.c[k]);
    poly12_mul(&pr, &r2_pS2, &pA, deg);

    /* pCoef_vfp = (r^2 - S^2) + 2 * r * fp * SC */
    Poly12 r_fp, r_fp_sc;
    poly12_mul(&pr, pfp, &r_fp, deg);
    poly12_mul(&r_fp, &pSC, &r_fp_sc, deg);
    for (k = 0; k <= deg; k++) {
        pCoef_vfp.c[k] = iadd(isub(pr2.c[k], pS2.c[k]), iscale(r_fp_sc.c[k], 2.0));
    }

    /* pCoef_vf = 2*r*SC*fpp - 2*SC*fp + r*fp^2*(C^2-S^2) - r*(C^2-S^2) - 0.5*r^3*C */
    Poly12 t1a, t1, t2, pfp2, t3a, t3, t4, t5;
    poly12_mul(&pr, &pSC, &t1a, deg);
    poly12_mul(&t1a, &pfpp, &t1, deg);
    poly12_mul(&pSC, pfp, &t2, deg);
    poly12_mul(pfp, pfp, &pfp2, deg);
    poly12_mul(&pr, &pfp2, &t3a, deg);
    poly12_mul(&t3a, &pC2mS2, &t3, deg);
    poly12_mul(&pr, &pC2mS2, &t4, deg);
    poly12_mul(&pr3, pC, &t5, deg);
    for (k = 0; k <= deg; k++) {
        pCoef_vf.c[k] = isub(iadd(iscale(t1.c[k], 2.0), t3.c[k]),
                             iadd(iscale(t2.c[k], 2.0), iadd(t4.c[k], iscale(t5.c[k], 0.5))));
    }

    pvf->c[0] = vf0;
    pvfp->c[0] = vfp0;
    for (k = 0; k < deg; k++) {
        I acc = ipt(0.0);
        for (j = 0; j <= k; j++) {
            acc = isub(acc, imul(pCoef_vf.c[k - j], pvf->c[j]));
            acc = isub(acc, imul(pCoef_vfp.c[k - j], pvfp->c[j]));
        }
        for (j = 0; j < k; j++) {
            acc = isub(acc, imul(pA.c[k - j], iscale(pvfp->c[j + 1], (double)(j + 1))));
        }
        I vfpp_k = idiv(acc, pA.c[0]);
        pvfp->c[k + 1] = idiv(vfpp_k, ipt((double)(k + 1)));
        pvf->c[k + 1] = idiv(pvfp->c[k], ipt((double)(k + 1)));
        if (g_bad) return 0;
    }
    return 1;
}

static I eval_poly12(const Poly12 *p, int deg, I h) {
    I acc = p->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) acc = iadd(p->c[k], imul(h, acc));
    return acc;
}

/* Certified ODE step using Lohner QR + a priori box enclosure */
typedef struct {
    double ra, rb;     /* ra < rb (even for backward integration, store sorted or directional) */
    Poly12 pf, pfp;    /* Taylor polynomial around r_start */
    I rem_f, rem_fp;   /* remainder enclosure on [min(ra,rb), max(ra,rb)] */
} BgStepRec;

typedef struct {
    BgStepRec steps[MAX_STEPS];
    int n_steps;
    BgOrigin orig;
    BgTail tail;
    I kraw_X[2];
    I kraw_K[2];
    I kraw_J[2][2];
    I kraw_Y[2][2];
    I kraw_norm_inf;
} BgMesh;

/* 2D Lohner QR state: y = m + Q * rbox */
typedef struct {
    double m[2];
    double Q[2][2];
    I r[2];
    /* Variational columns [v1, v2] w.r.t. initial parameter */
    I v[2];
} Lohner2;

static void lohner_to_box(const Lohner2 *L, I y[2]) {
    int i, j;
    for (i = 0; i < 2; i++) {
        I s = ipt(L->m[i]);
        for (j = 0; j < 2; j++) s = iadd(s, imul(ipt(L->Q[i][j]), L->r[j]));
        y[i] = s;
    }
}

static void lohner_from_box(Lohner2 *L, const I y[2], const I v[2]) {
    int i;
    L->Q[0][0] = 1.0; L->Q[0][1] = 0.0;
    L->Q[1][0] = 0.0; L->Q[1][1] = 1.0;
    for (i = 0; i < 2; i++) {
        L->m[i] = imid(y[i]);
        L->r[i] = isub(y[i], ipt(L->m[i]));
        L->v[i] = v[i];
    }
}

static void gram_schmidt_2x2(double M[2][2], double Q[2][2]) {
    set_round_near();
    double n0 = nsqrt_guess(M[0][0] * M[0][0] + M[1][0] * M[1][0]);
    set_round_near();
    double c00, c10;
    if (n0 > 1e-30) {
        c00 = M[0][0] / n0; c10 = M[1][0] / n0;
    } else {
        c00 = 1.0; c10 = 0.0;
    }
    double dot = c00 * M[0][1] + c10 * M[1][1];
    double u0 = M[0][1] - dot * c00;
    double u1 = M[1][1] - dot * c10;
    double n1 = nsqrt_guess(u0 * u0 + u1 * u1);
    set_round_near();
    double c01, c11;
    if (n1 > 1e-30) {
        c01 = u0 / n1; c11 = u1 / n1;
    } else {
        c01 = -c10; c11 = c00;
    }
    set_round_up();
    Q[0][0] = c00; Q[0][1] = c01;
    Q[1][0] = c10; Q[1][1] = c11;
}

static int bg_lohner_step(double r_start, double h, Lohner2 *L, BgStepRec *rec_out) {
    /* h can be positive (forward) or negative (backward) */
    I ybox[2], r_iv, y_apriori[2], h_iv;
    int it, ok = 0;
    lohner_to_box(L, ybox);
    h_iv = (h >= 0.0) ? iiv(0.0, h) : iiv(h, 0.0);
    r_iv = iadd(ipt(r_start), h_iv);

    /* 1. Compute a priori enclosure on [r_start, r_start + h] seeded from Taylor polynomial */
    Poly12 pf_seed, pfp_seed, pS_seed, pC_seed;
    if (!bg_taylor_jet(ipt(r_start), ybox[0], ybox[1], &pf_seed, &pfp_seed, &pS_seed, &pC_seed, 4)) {
        printf("FAIL seed g_bad=%d at r=%.4f y0=[%.4e,%.4e] y1=[%.4e,%.4e]\n",
               g_bad, r_start, ilo(ybox[0]), ihi(ybox[0]), ilo(ybox[1]), ihi(ybox[1]));
        return 0;
    }
    I y_pred0 = eval_poly12(&pf_seed, 4, h_iv);
    I y_pred1 = eval_poly12(&pfp_seed, 4, h_iv);
    double rad0 = 1e-4 * dabs(h) + 1e-6;
    double rad1 = 1e-4 * dabs(h) + 1e-6;
    y_apriori[0] = iadd(y_pred0, isym(rad0));
    y_apriori[1] = iadd(y_pred1, isym(rad1));
    for (it = 0; it < 30; it++) {
        I S, C;
        isincos(y_apriori[0], &S, &C);
        I r2 = isq(r_iv);
        I S2 = isq(S);
        I SC = imul(S, C);
        I A = imul(r_iv, iadd(r2, S2));
        I fp2 = isq(y_apriori[1]);
        I rhs = iadd(isub(imul(r_iv, SC), iadd(imul(isub(r2, S2), y_apriori[1]), imul(imul(r_iv, fp2), SC))),
                     iscale(imul(imul(r2, r_iv), S), 0.5));
        I fpp_ap = idiv(rhs, A);
        if (g_bad) {
            printf("FAIL ap g_bad at r=%.4f it=%d y0=[%.4e,%.4e] ap0=[%.4e,%.4e] A=[%.4e,%.4e]\n",
                   r_start, it, ilo(ybox[0]), ihi(ybox[0]), ilo(y_apriori[0]), ihi(y_apriori[0]), ilo(A), ihi(A));
            return 0;
        }
        I y_next[2];
        y_next[0] = iadd(ybox[0], imul(h_iv, y_apriori[1]));
        y_next[1] = iadd(ybox[1], imul(h_iv, fpp_ap));
        if (isubset(y_next[0], y_apriori[0]) && isubset(y_next[1], y_apriori[1])) {
            y_apriori[0] = y_next[0];
            y_apriori[1] = y_next[1];
            ok = 1;
            break;
        }
        y_apriori[0] = ihull(y_apriori[0], y_next[0]);
        y_apriori[1] = ihull(y_apriori[1], y_next[1]);
        y_apriori[0] = iadd(y_apriori[0], isym(iwid(y_apriori[0]) * 0.1 + 1e-9));
        y_apriori[1] = iadd(y_apriori[1], isym(iwid(y_apriori[1]) * 0.1 + 1e-9));
    }
    if (!ok) {
        fprintf(stderr, "APRIORI FAIL at r=%.6f h=%.6f wid0=%.3e wid1=%.3e\n",
                r_start, h, iwid(ybox[0]), iwid(ybox[1]));
        return 0;
    }

    /* 2. Compute Taylor remainder of order ODE_ORD on a priori box */
    Poly12 rem_pf, rem_pfp, rem_pS, rem_pC;
    if (!bg_taylor_jet(r_iv, y_apriori[0], y_apriori[1], &rem_pf, &rem_pfp, &rem_pS, &rem_pC, ODE_ORD)) {
        printf("FAIL rem_jet g_bad=%d at r=%.4f\n", g_bad, r_start); return 0;
    }
    I hp = ipt(1.0);
    for (it = 0; it < ODE_ORD; it++) hp = imul(hp, ipt(h));
    I rem0 = imul(rem_pf.c[ODE_ORD], hp);
    I rem1 = imul(rem_pfp.c[ODE_ORD], hp);

    /* 3. Compute point-evaluated Taylor expansion around m = (m[0], m[1]) + Jacobian S_jac */
    Poly12 pf_m, pfp_m, pS_m, pC_m;
    if (!bg_taylor_jet(ipt(r_start), ipt(L->m[0]), ipt(L->m[1]), &pf_m, &pfp_m, &pS_m, &pC_m, ODE_ORD - 1)) return 0;

    /* Compute box Taylor expansion on ybox for step record and Jacobian */
    Poly12 pf_b, pfp_b, pS_b, pC_b;
    if (!bg_taylor_jet(ipt(r_start), ybox[0], ybox[1], &pf_b, &pfp_b, &pS_b, &pC_b, ODE_ORD - 1)) return 0;

    if (rec_out) {
        rec_out->ra = r_start;
        rec_out->rb = r_start + h;
        rec_out->pf = pf_b;
        rec_out->pfp = pfp_b;
        /* Remainder over h_iv */
        I hp_iv = ipt(1.0);
        for (it = 0; it < ODE_ORD; it++) hp_iv = imul(hp_iv, h_iv);
        rec_out->rem_f = imul(rem_pf.c[ODE_ORD], hp_iv);
        rec_out->rem_fp = imul(rem_pfp.c[ODE_ORD], hp_iv);
    }

    /* Variational matrix Phi over ybox + certified order-12 Lagrange remainder via Picard-Lindelof */
    Poly12 pv0, pvp0, pv1, pvp1;
    if (!bg_var_jet(ipt(r_start), &pf_b, &pfp_b, &pS_b, &pC_b, ipt(1.0), ipt(0.0), &pv0, &pvp0, ODE_ORD - 1)) {
        printf("FAIL var0 g_bad=%d at r=%.4f\n", g_bad, r_start); return 0;
    }
    if (!bg_var_jet(ipt(r_start), &pf_b, &pfp_b, &pS_b, &pC_b, ipt(0.0), ipt(1.0), &pv1, &pvp1, ODE_ORD - 1)) {
        printf("FAIL var1 g_bad=%d at r=%.4f\n", g_bad, r_start); return 0;
    }
    /* Compute a-priori variational matrix Phi_apriori on [r_start, r_start + h] */
    I J_ap[2][2];
    {
        I S_ap, C_ap;
        isincos(y_apriori[0], &S_ap, &C_ap);
        I r2_ap = isq(r_iv), r3_ap = imul(r2_ap, r_iv);
        I S2_ap = isq(S_ap), SC_ap = imul(S_ap, C_ap), C2mS2_ap = isub(isq(C_ap), S2_ap);
        I A_ap = imul(r_iv, iadd(r2_ap, S2_ap));
        I fp_ap = y_apriori[1], fp2_ap = isq(fp_ap);
        I fpp_ap = iscale(rem_pfp.c[1], 1.0); /* rem_pfp.c[1] = f''(r_iv, y_apriori) */
        I c_vf = isub(iadd(iscale(imul(r_iv, imul(SC_ap, fpp_ap)), 2.0), imul(r_iv, imul(fp2_ap, C2mS2_ap))),
                      iadd(iscale(imul(SC_ap, fp_ap), 2.0), iadd(imul(r_iv, C2mS2_ap), iscale(imul(r3_ap, C_ap), 0.5))));
        I c_vfp = iadd(isub(r2_ap, S2_ap), iscale(imul(r_iv, imul(fp_ap, SC_ap)), 2.0));
        J_ap[0][0] = ipt(0.0);
        J_ap[0][1] = ipt(1.0);
        J_ap[1][0] = ineg(idiv(c_vf, A_ap));
        J_ap[1][1] = ineg(idiv(c_vfp, A_ap));
    }
    I Phi_ap[2][2] = {
        { iiv(0.9, 1.1), isym(0.1) },
        { isym(0.1), iiv(0.9, 1.1) }
    };
    int ok_phi = 0;
    for (int pit = 0; pit < 25; pit++) {
        I Phi_next[2][2];
        int sub_phi = 1;
        for (int r_i = 0; r_i < 2; r_i++) {
            for (int c_i = 0; c_i < 2; c_i++) {
                I prod = iadd(imul(J_ap[r_i][0], Phi_ap[0][c_i]), imul(J_ap[r_i][1], Phi_ap[1][c_i]));
                Phi_next[r_i][c_i] = iadd(ipt(r_i == c_i ? 1.0 : 0.0), imul(h_iv, prod));
                if (!isubset(Phi_next[r_i][c_i], Phi_ap[r_i][c_i])) sub_phi = 0;
            }
        }
        if (sub_phi) {
            for (int r_i = 0; r_i < 2; r_i++) for (int c_i = 0; c_i < 2; c_i++) Phi_ap[r_i][c_i] = Phi_next[r_i][c_i];
            ok_phi = 1;
            break;
        }
        for (int r_i = 0; r_i < 2; r_i++) {
            for (int c_i = 0; c_i < 2; c_i++) {
                Phi_ap[r_i][c_i] = ihull(Phi_ap[r_i][c_i], Phi_next[r_i][c_i]);
                Phi_ap[r_i][c_i] = iadd(Phi_ap[r_i][c_i], isym(iwid(Phi_ap[r_i][c_i]) * 0.1 + 1e-9));
            }
        }
    }
    if (!ok_phi || g_bad) return 0;

    Poly12 rpv0, rpvp0, rpv1, rpvp1;
    if (!bg_var_jet(r_iv, &rem_pf, &rem_pfp, &rem_pS, &rem_pC, Phi_ap[0][0], Phi_ap[1][0], &rpv0, &rpvp0, ODE_ORD)) return 0;
    if (!bg_var_jet(r_iv, &rem_pf, &rem_pfp, &rem_pS, &rem_pC, Phi_ap[0][1], Phi_ap[1][1], &rpv1, &rpvp1, ODE_ORD)) return 0;

    I Phi[2][2];
    Phi[0][0] = iadd(eval_poly12(&pv0, ODE_ORD - 1, ipt(h)), imul(rpv0.c[ODE_ORD], hp));
    Phi[1][0] = iadd(eval_poly12(&pvp0, ODE_ORD - 1, ipt(h)), imul(rpvp0.c[ODE_ORD], hp));
    Phi[0][1] = iadd(eval_poly12(&pv1, ODE_ORD - 1, ipt(h)), imul(rpv1.c[ODE_ORD], hp));
    Phi[1][1] = iadd(eval_poly12(&pvp1, ODE_ORD - 1, ipt(h)), imul(rpvp1.c[ODE_ORD], hp));

    /* Advance variational column L->v */
    I v_new[2];
    v_new[0] = iadd(imul(Phi[0][0], L->v[0]), imul(Phi[0][1], L->v[1]));
    v_new[1] = iadd(imul(Phi[1][0], L->v[0]), imul(Phi[1][1], L->v[1]));
    L->v[0] = v_new[0]; L->v[1] = v_new[1];

    /* Advance Lohner QR state: y_new = m_new + Phi * Q * r_old + rem */
    I m_new_iv[2];
    m_new_iv[0] = iadd(eval_poly12(&pf_m, ODE_ORD - 1, ipt(h)), rem0);
    m_new_iv[1] = iadd(eval_poly12(&pfp_m, ODE_ORD - 1, ipt(h)), rem1);

    double M_mid[2][2], Q_new[2][2];
    I A_mat[2][2];
    int i, j, p;
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            I s = ipt(0.0);
            for (p = 0; p < 2; p++) s = iadd(s, imul(Phi[i][p], ipt(L->Q[p][j])));
            A_mat[i][j] = s;
            M_mid[i][j] = imid(s);
        }
    }
    gram_schmidt_2x2(M_mid, Q_new);

    /* Invert Q_new (orthogonal-ish 2x2): exact inverse via det */
    I q00 = ipt(Q_new[0][0]), q01 = ipt(Q_new[0][1]);
    I q10 = ipt(Q_new[1][0]), q11 = ipt(Q_new[1][1]);
    I detQ = isub(imul(q00, q11), imul(q01, q10));
    I invQ[2][2];
    invQ[0][0] = idiv(q11, detQ); invQ[0][1] = idiv(ineg(q01), detQ);
    invQ[1][0] = idiv(ineg(q10), detQ); invQ[1][1] = idiv(q00, detQ);

    double m_next[2];
    m_next[0] = imid(m_new_iv[0]);
    m_next[1] = imid(m_new_iv[1]);
    I err_m[2];
    err_m[0] = isub(m_new_iv[0], ipt(m_next[0]));
    err_m[1] = isub(m_new_iv[1], ipt(m_next[1]));

    /* r_new = (invQ * A_mat) * r_old + invQ * err_m */
    I B_mat[2][2], r_next[2];
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            B_mat[i][j] = iadd(imul(invQ[i][0], A_mat[0][j]), imul(invQ[i][1], A_mat[1][j]));
        }
    }
    for (i = 0; i < 2; i++) {
        I term_r = iadd(imul(B_mat[i][0], L->r[0]), imul(B_mat[i][1], L->r[1]));
        I term_e = iadd(imul(invQ[i][0], err_m[0]), imul(invQ[i][1], err_m[1]));
        r_next[i] = iadd(term_r, term_e);
    }

    L->m[0] = m_next[0]; L->m[1] = m_next[1];
    L->Q[0][0] = Q_new[0][0]; L->Q[0][1] = Q_new[0][1];
    L->Q[1][0] = Q_new[1][0]; L->Q[1][1] = Q_new[1][1];
    L->r[0] = r_next[0]; L->r[1] = r_next[1];
    return !g_bad;
}

static double bg_step_at(double r) {
    if (r < 0.5) return 0.0078125; /* 1/128 */
    if (r < 1.0) return 0.015625;  /* 1/64 */
    if (r < 2.0) return 0.03125;   /* 1/32 */
    return 0.0625;                 /* 1/16 */
}

static int shoot_forward_to_match(I c_iv, I y_out[2], I v_out[2], BgStepRec *recs, int *n_recs) {
    BgOrigin orig;
    I y0[4];
    double r = R0_ORIG;
    Lohner2 L;
    int cnt = 0;
    if (!certify_bg_origin(c_iv, &orig, y0)) return 0;
    I yb[2] = { y0[0], y0[1] }, vb[2] = { y0[2], y0[3] };
    lohner_from_box(&L, yb, vb);
    while (r < R_MATCH - 1e-12) {
        double step = bg_step_at(r);
        if (r + step > R_MATCH) step = R_MATCH - r;
        if (!bg_lohner_step(r, step, &L, recs ? &recs[cnt] : NULL)) return 0;
        r += step;
        cnt++;
        if (cnt >= MAX_STEPS) return 0;
    }
    lohner_to_box(&L, y_out);
    v_out[0] = L.v[0]; v_out[1] = L.v[1];
    if (n_recs) *n_recs = cnt;
    return 1;
}

static int shoot_backward_to_match(I c_inf_iv, I y_out[2], I v_out[2], BgStepRec *recs, int *n_recs) {
    BgTail tail;
    double r = R_EXT, h = 0.0625;
    Lohner2 L;
    int cnt = 0;
    if (!certify_bg_tail(c_inf_iv, &tail)) return 0;
    I yb[2] = { tail.fR, tail.fpR }, vb[2] = { tail.dfR_dc, tail.dfpR_dc };
    lohner_from_box(&L, yb, vb);
    while (r > R_MATCH + 1e-12) {
        double step = h;
        if (r - step < R_MATCH) step = r - R_MATCH;
        if (!bg_lohner_step(r, -step, &L, recs ? &recs[cnt] : NULL)) return 0;
        r -= step;
        cnt++;
        if (cnt >= MAX_STEPS) return 0;
    }
    lohner_to_box(&L, y_out);
    v_out[0] = L.v[0]; v_out[1] = L.v[1];
    if (n_recs) *n_recs = cnt;
    return 1;
}

/* ==================== 2D Krawczyk Background Profile Certifier ==================== */

static int certify_background_profile(double c_guess, double cinf_guess, double box_rad,
                                      I *c_cert, I *cinf_cert, BgMesh *mesh) {
    I X[2];
    X[0] = iadd(ipt(c_guess), isym(box_rad));
    X[1] = iadd(ipt(cinf_guess), isym(box_rad * 100.0));
    I x0[2] = { ipt(imid(X[0])), ipt(imid(X[1])) };

    I yf0[2], vf0[2], yb0[2], vb0[2];
    if (!shoot_forward_to_match(x0[0], yf0, vf0, NULL, NULL)) return 0;
    if (!shoot_backward_to_match(x0[1], yb0, vb0, NULL, NULL)) return 0;
    I F0[2] = { isub(yf0[0], yb0[0]), isub(yf0[1], yb0[1]) };

    I yfX[2], vfX[2], ybX[2], vbX[2];
    if (!shoot_forward_to_match(X[0], yfX, vfX, NULL, NULL)) return 0;
    if (!shoot_backward_to_match(X[1], ybX, vbX, NULL, NULL)) return 0;

    /* Jacobian J = [[vfX[0], -vbX[0]], [vfX[1], -vbX[1]]] */
    I J[2][2] = {
        { vfX[0], ineg(vbX[0]) },
        { vfX[1], ineg(vbX[1]) }
    };
    double jm[2][2] = {
        { imid(J[0][0]), imid(J[0][1]) },
        { imid(J[1][0]), imid(J[1][1]) }
    };
    set_round_near();
    double det_m = jm[0][0] * jm[1][1] - jm[0][1] * jm[1][0];
    set_round_up();
    if (dabs(det_m) < 1e-15) return 0;
    I invD = iinv(ipt(det_m));
    I Y[2][2] = {
        { imul(ipt(jm[1][1]), invD), imul(ipt(-jm[0][1]), invD) },
        { imul(ipt(-jm[1][0]), invD), imul(ipt(jm[0][0]), invD) }
    };

    /* K(X) = x0 - Y*F0 + (I - Y*J)*(X - x0) */
    I dx[2] = { isub(X[0], x0[0]), isub(X[1], x0[1]) };
    I YF0[2] = {
        iadd(imul(Y[0][0], F0[0]), imul(Y[0][1], F0[1])),
        iadd(imul(Y[1][0], F0[0]), imul(Y[1][1], F0[1]))
    };
    I M_ij[2][2];
    int i, j;
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            I s = iadd(imul(Y[i][0], J[0][j]), imul(Y[i][1], J[1][j]));
            M_ij[i][j] = (i == j) ? isub(ipt(1.0), s) : ineg(s);
        }
    }
    I K[2];
    for (i = 0; i < 2; i++) {
        I rem_k = iadd(imul(M_ij[i][0], dx[0]), imul(M_ij[i][1], dx[1]));
        K[i] = iadd(isub(x0[i], YF0[i]), rem_k);
    }
    /* Verify ||I - Y*J||_inf < 1 (nonsingularity of Y and all A in J(X)) and strict interior inclusion */
    I norm_m = ipt(0.0);
    for (i = 0; i < 2; i++) {
        I row_s = iadd(ipt(imag(M_ij[i][0])), ipt(imag(M_ij[i][1])));
        if (ihi(row_s) > ihi(norm_m)) norm_m = row_s;
    }
    if (ihi(norm_m) >= 1.0) return 0;
    if (g_bad) return 0;
    if (!(ilo(K[0]) > ilo(X[0]) && ihi(K[0]) < ihi(X[0]))) return 0;
    if (!(ilo(K[1]) > ilo(X[1]) && ihi(K[1]) < ihi(X[1]))) return 0;

    *c_cert = K[0];
    *cinf_cert = K[1];

    /* Build certified BgMesh on [0, R_EXT] */
    if (mesh) {
        BgStepRec fwd[MAX_STEPS], bwd[MAX_STEPS];
        int nf = 0, nb = 0;
        I dummy_y[2], dummy_v[2], dummy_y0[4];
        mesh->kraw_X[0] = X[0]; mesh->kraw_X[1] = X[1];
        mesh->kraw_K[0] = K[0]; mesh->kraw_K[1] = K[1];
        for (i = 0; i < 2; i++) {
            for (j = 0; j < 2; j++) {
                mesh->kraw_J[i][j] = J[i][j];
                mesh->kraw_Y[i][j] = Y[i][j];
            }
        }
        mesh->kraw_norm_inf = norm_m;
        if (!certify_bg_origin(*c_cert, &mesh->orig, dummy_y0)) return 0;
        if (!certify_bg_tail(*cinf_cert, &mesh->tail)) return 0;
        if (!shoot_forward_to_match(*c_cert, dummy_y, dummy_v, fwd, &nf)) return 0;
        if (!shoot_backward_to_match(*cinf_cert, dummy_y, dummy_v, bwd, &nb)) return 0;
        if (nf + nb >= MAX_STEPS) return 0;
        for (i = 0; i < nf; i++) mesh->steps[i] = fwd[i];
        /* Reverse backward steps so steps are ordered left-to-right on [R_MATCH, R_EXT] */
        for (i = 0; i < nb; i++) mesh->steps[nf + i] = bwd[nb - 1 - i];
        mesh->n_steps = nf + nb;
    }
    return 1;
}

/* ==================== Exact Outward Binary64-to-Decimal ==================== */

static void bs_big_mul_u32(uint32_t *d, int *n, uint32_t mul) {
    uint64_t carry = 0u;
    int i;
    for (i = 0; i < *n; i++) {
        uint64_t v = (uint64_t)d[i] * (uint64_t)mul + carry;
        d[i] = (uint32_t)(v % 1000000000ULL);
        carry = v / 1000000000ULL;
    }
    while (carry > 0u) {
        d[(*n)++] = (uint32_t)(carry % 1000000000ULL);
        carry /= 1000000000ULL;
    }
}

static void bs_format_outward_dec(double x, int want_ceil, char *buf, size_t cap) {
    uint64_t bits = 0u, exp_bits, mant;
    uint32_t d[140];
    char digs[1300];
    char sig_digs[20];
    int neg, e, nlimbs, shift10, ndigs, dec_exp, mag_ceil, has_rem, len, i, pos;
    const int SIG = 17;

    if (cap < 32u) return;
    if (x == 0.0) {
        snprintf(buf, cap, "0");
        return;
    }
    memcpy(&bits, &x, sizeof(bits));
    neg = (int)(bits >> 63);
    exp_bits = (bits >> 52) & 0x7ffu;
    mant = bits & ((1ULL << 52) - 1ULL);
    if (exp_bits == 0x7ffu) {
        g_bad = 1;
        snprintf(buf, cap, "INVALID");
        return;
    }
    if (exp_bits == 0u) {
        e = 1 - 1023 - 52;
    } else {
        mant |= (1ULL << 52);
        e = (int)exp_bits - 1023 - 52;
    }

    mag_ceil = neg ? !want_ceil : want_ceil;

    d[0] = (uint32_t)(mant % 1000000000ULL);
    d[1] = (uint32_t)(mant / 1000000000ULL);
    nlimbs = (d[1] > 0u) ? 2 : 1;

    if (e >= 0) {
        int rem = e;
        while (rem >= 30) { bs_big_mul_u32(d, &nlimbs, 1073741824u); rem -= 30; }
        if (rem > 0) bs_big_mul_u32(d, &nlimbs, 1u << rem);
        shift10 = 0;
    } else {
        int rem = -e;
        while (rem >= 13) { bs_big_mul_u32(d, &nlimbs, 1220703125u); rem -= 13; }
        while (rem > 0) { bs_big_mul_u32(d, &nlimbs, 5u); rem--; }
        shift10 = e;
    }

    ndigs = 0;
    {
        char top[16];
        int k = snprintf(top, sizeof(top), "%u", d[nlimbs - 1]);
        for (i = 0; i < k; i++) digs[ndigs++] = top[i];
        for (i = nlimbs - 2; i >= 0; i--) {
            uint32_t v = d[i];
            int j;
            for (j = 8; j >= 0; j--) {
                digs[ndigs + j] = (char)('0' + (v % 10u));
                v /= 10u;
            }
            ndigs += 9;
        }
    }
    digs[ndigs] = '\0';
    dec_exp = ndigs - 1 + shift10;

    for (i = 0; i < SIG; i++) {
        sig_digs[i] = (i < ndigs) ? digs[i] : '0';
    }
    sig_digs[SIG] = '\0';

    has_rem = 0;
    for (i = SIG; i < ndigs; i++) {
        if (digs[i] != '0') { has_rem = 1; break; }
    }

    if (mag_ceil && has_rem) {
        int carry = 1;
        for (i = SIG - 1; i >= 0; i--) {
            int val = (sig_digs[i] - '0') + carry;
            if (val >= 10) {
                sig_digs[i] = (char)('0' + (val - 10));
                carry = 1;
            } else {
                sig_digs[i] = (char)('0' + val);
                carry = 0;
                break;
            }
        }
        if (carry) {
            sig_digs[0] = '1';
            for (i = 1; i < SIG; i++) sig_digs[i] = '0';
            dec_exp++;
        }
    }

    len = SIG;
    while (len > 1 && sig_digs[len - 1] == '0') len--;
    sig_digs[len] = '\0';

    pos = 0;
    if (neg && pos + 1 < (int)cap) buf[pos++] = '-';

    if (dec_exp >= -4 && dec_exp < SIG) {
        if (dec_exp < 0) {
            pos += snprintf(buf + pos, cap - (size_t)pos, "0.");
            for (i = 0; i < -dec_exp - 1 && pos + 1 < (int)cap; i++) buf[pos++] = '0';
            snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs);
        } else {
            for (i = 0; i <= dec_exp && pos + 1 < (int)cap; i++) {
                buf[pos++] = (i < len) ? sig_digs[i] : '0';
            }
            if (len > dec_exp + 1) {
                buf[pos++] = '.';
                snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + dec_exp + 1);
            } else {
                buf[pos] = '\0';
            }
        }
    } else {
        buf[pos++] = sig_digs[0];
        if (len > 1) {
            buf[pos++] = '.';
            pos += snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + 1);
        }
        snprintf(buf + pos, cap - (size_t)pos, "e%+03d", dec_exp);
    }
}

#endif /* BABY_SKYRMION_COMMON_H */
