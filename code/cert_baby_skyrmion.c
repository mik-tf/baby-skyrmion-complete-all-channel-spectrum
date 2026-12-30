#include "baby_skyrmion_coupled.h"

static void print_iv(const char *label, I iv) {
    char slo[64], shi[64];
    double lo = ilo(iv), hi = ihi(iv);
    double rad;
    set_round_up();
    rad = 0.5 * (hi - lo);
    bs_format_outward_dec(lo, 0, slo, sizeof(slo));
    bs_format_outward_dec(hi, 1, shi, sizeof(shi));
    printf("  %-18s = [%s, %s] ([%a, %a], rad=%a)\n",
           label, slo, shi, lo, hi, rad);
}

static void print_diag_iv(const char *label, I iv) {
    char slo[64], shi[64];
    double lo = ilo(iv), hi = ihi(iv);
    bs_format_outward_dec(lo, 0, slo, sizeof(slo));
    bs_format_outward_dec(hi, 1, shi, sizeof(shi));
    printf("  %s: [%s, %s] ([%a, %a])\n", label, slo, shi, lo, hi);
}

static int run_all_certifications(BgMesh *mesh) {
    I c_cert, cinf_cert;
    double min_k3_lb = 0.0;
    I r_0p_L2 = ipt(0.0), r_0p_D = ipt(0.0), r_0m_neg = ipt(0.0), r_0m_L2 = ipt(0.0), r_0m_D = ipt(0.0);
    I min_k2 = ipt(0.0), min_k3 = ipt(0.0);
    I mabs_m = ipt(0.0), mabs_p = ipt(0.0), mabs_l2 = ipt(0.0);
    I mabs_dm = ipt(0.0), mabs_dp = ipt(0.0), mabs_em = ipt(0.0), mabs_ep = ipt(0.0), mabs_d5 = ipt(0.0);
    I ev_m[4], ev_p[4], ev_l2[4], ev_dm[4], ev_dp[4], ev_em[4], ev_ep[4], ev_d5[4];
    double e_lo_pt = 0.49934625;
    double e_hi_pt = 0.49934635;
    I e_lo_iv = ipt(e_lo_pt);
    I e_hi_iv = ipt(e_hi_pt);
    I bind_lb_iv = isub(ipt(0.5), e_hi_iv);

    printf("BABY SKYRMION RIGOROUS ZERO-LIBM CERTIFICATE: START\n");

    if (!certify_background_profile(1.4144982633719054, 3.6620366184040285, 1e-7,
                                    &c_cert, &cinf_cert, mesh)) {
        printf("BG FAIL\n");
        return 1;
    }
    if (!certify_bg_mono_pos(mesh)) {
        printf("MONO FAIL\n");
        return 1;
    }
    if (!certify_large_k_cutoff(mesh, 3, &min_k3_lb)) {
        printf("CUTOFF k=3 FAIL\n");
        return 1;
    }
    if (!certify_scalar_channel(mesh, 1, 0.5, 0, 0, &r_0p_L2))   { printf("0+ L2 FAIL\n"); return 1; }
    if (!certify_scalar_channel(mesh, 1, 0.5, 1, 0, &r_0p_D))    { printf("0+ DYN FAIL\n"); return 1; }
    if (!certify_scalar_channel(mesh, 0, -0.01, 0, 0, &r_0m_neg)) { printf("0- -0.01 FAIL\n"); return 1; }
    if (!certify_scalar_channel(mesh, 0, 0.5, 0, 1, &r_0m_L2))   { printf("0- L2 FAIL\n"); return 1; }
    if (!certify_scalar_channel(mesh, 0, 0.5, 1, 1, &r_0m_D))    { printf("0- DYN FAIL\n"); return 1; }

    if (!certify_coupled_high_k(mesh, 2, &min_k2)) { printf("k=2 DYN FAIL\n"); return 1; }
    if (!certify_coupled_high_k(mesh, 3, &min_k3)) { printf("k=3 DYN FAIL\n"); return 1; }

    if (!certify_coupled_k1(mesh, -1e-4,   0, 0, 0, &mabs_m,  ev_m))  { printf("k=1 L2 -1e-4 FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh, +1e-4,   0, 0, 1, &mabs_p,  ev_p))  { printf("k=1 L2 +1e-4 FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh,  0.5,    0, 0, 1, &mabs_l2, ev_l2)) { printf("k=1 L2 0.5 FAIL\n");   return 1; }
    if (!certify_coupled_k1(mesh, -1e-4,   1, 0, 0, &mabs_dm, ev_dm)) { printf("k=1 DYN -1e-4 FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh, +1e-4,   1, 0, 1, &mabs_dp, ev_dp)) { printf("k=1 DYN +1e-4 FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh, e_lo_pt, 1, 0, 1, &mabs_em, ev_em)) { printf("k=1 DYN E- FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh, e_hi_pt, 1, 1, 2, &mabs_ep, ev_ep)) { printf("k=1 DYN E+ FAIL\n"); return 1; }
    if (!certify_coupled_k1(mesh,  0.5,    1, 0, 2, &mabs_d5, ev_d5)) { printf("k=1 DYN 0.5 FAIL\n"); return 1; }

    if (g_bad != 0) {
        printf("ERROR: g_bad=%d after certification\n", g_bad);
        return 1;
    }

    print_iv("c_*", c_cert);
    print_iv("c_inf", cinf_cert);
    print_iv("kraw_norm_inf", mesh->kraw_norm_inf);
    print_iv("min_k3_lb", ipt(min_k3_lb));
    print_iv("R_0p_L2", r_0p_L2);
    print_iv("R_0p_dyn", r_0p_D);
    print_iv("R_0m_neg", r_0m_neg);
    print_iv("R_0m_L2", r_0m_L2);
    print_iv("R_0m_dyn", r_0m_D);
    print_iv("min_eig_k2", min_k2);
    print_iv("min_eig_k3", min_k3);
    print_iv("k1_L2_m1e4_ev", mabs_m);
    print_iv("k1_L2_p1e4_ev", mabs_p);
    print_iv("k1_L2_half_ev", mabs_l2);
    print_iv("k1_dyn_m1e4_ev", mabs_dm);
    print_iv("k1_dyn_p1e4_ev", mabs_dp);
    print_iv("E_lo_dipole", e_lo_iv);
    print_iv("k1_dyn_Elo_ev", mabs_em);
    print_iv("E_hi_dipole", e_hi_iv);
    print_iv("k1_dyn_Ehi_ev", mabs_ep);
    print_iv("k1_dyn_half_ev", mabs_d5);
    print_iv("binding_lb", bind_lb_iv);
    print_diag_iv("KRAW_J00", mesh->kraw_J[0][0]);
    print_diag_iv("KRAW_J01", mesh->kraw_J[0][1]);
    print_diag_iv("KRAW_J10", mesh->kraw_J[1][0]);
    print_diag_iv("KRAW_J11", mesh->kraw_J[1][1]);
    print_diag_iv("KRAW_Y00", mesh->kraw_Y[0][0]);
    print_diag_iv("KRAW_Y01", mesh->kraw_Y[0][1]);
    print_diag_iv("KRAW_Y10", mesh->kraw_Y[1][0]);
    print_diag_iv("KRAW_Y11", mesh->kraw_Y[1][1]);

    printf("[0]  BG PASS (f(0)=pi, 0 < f(r) < pi & f'(r) < 0 on (0, inf); ||I - Y*J||_inf < 1, K(X) subset int(X))\n");
    printf("[1]  CUTOFF |k|>=3 PASS (min_r lmin(B(r;3)) > 0 on [0, inf))\n");
    printf("[2]  SCALAR PASS: 0+ (N=0), 0- (N_{-0.01}=0, N_{0.5}=1)\n");
    printf("[3]  COUPLED k=2,3 PASS (min eig(W+Dext) > 0 at E=0.5)\n");
    printf("[4]  COUPLED k=1 PASS: L2 n_neg=(0 at -1e-4, 1 at +1e-4, 1 at 0.5); DYN n_neg=(0 at -1e-4, 1 at +1e-4, 1 at E_-, 2 at E_+, 2 at 0.5)\n");
    printf("CONCLUSION: ALL-CHANNEL SPECTRUM (MORSE=0, KER=3, UNIQUE DIPOLE DOUBLET) CERTIFIED (g_bad=%d)\n", g_bad);
    return 0;
}

static int run_sabotage_suite(const BgMesh *mesh) {
    int ok = 1;
    double tmp_d = 0.0;
    I tmp_iv = ipt(0.0);
    int fail_mask = 0;
    BgMesh *bad_mesh = (BgMesh *)calloc(1, sizeof(BgMesh));
    if (!bad_mesh) return 1;

    /* Control check on intact mesh (matches Check 1 cutoff at k=3) */
    if (!certify_large_k_cutoff(mesh, 3, &tmp_d)) {
        printf("CTRL FAIL\n");
        free(bad_mesh);
        return 1;
    }

    /* 1. Perturb c_* (same box_rad = 1e-7 as nominal cert) */
    I cc, ci;
    g_bad = 0;
    if (!certify_background_profile(1.4144982633719054, 3.6620366184040285, 1e-7, &cc, &ci, bad_mesh) || g_bad) {
        printf("CTRL 1 FAIL\n"); ok = 0;
    } else if (certify_background_profile(1.41450, 3.6620366184040285, 1e-7, &cc, &ci, bad_mesh)) {
        printf("SAB 1 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 0);
        printf("[S1] CTRL=PASS SAB=REJECTED (c_* perturbed, box_rad=1e-7)\n");
    }
    /* 2. Perturb c_inf (same box_rad = 1e-7 as nominal cert) */
    g_bad = 0;
    if (!certify_background_profile(1.4144982633719054, 3.6620366184040285, 1e-7, &cc, &ci, bad_mesh) || g_bad) {
        printf("CTRL 2 FAIL\n"); ok = 0;
    } else if (certify_background_profile(1.4144982633719054, 3.6621, 1e-7, &cc, &ci, bad_mesh)) {
        printf("SAB 2 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 1);
        printf("[S2] CTRL=PASS SAB=REJECTED (c_inf perturbed, box_rad=1e-7)\n");
    }
    free(bad_mesh);
    /* 3. Cutoff at k = 2 (genuinely fails pointwise cutoff near r = 0) */
    g_bad = 0;
    if (!certify_large_k_cutoff(mesh, 3, &tmp_d) || g_bad) {
        printf("CTRL 3 FAIL\n"); ok = 0;
    } else if (certify_large_k_cutoff(mesh, 2, &tmp_d)) {
        printf("SAB 3 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 2);
        printf("[S3] CTRL=PASS SAB=REJECTED (k=2 pointwise cutoff)\n");
    }
    /* 4. 0+ claiming 1 zero at E = 0.5 (paired: 0 zeros PASS, 1 zero REJECTED) */
    g_bad = 0;
    if (!certify_scalar_channel(mesh, 1, 0.5, 0, 0, &tmp_iv) || g_bad ||
        certify_scalar_channel(mesh, 1, 0.5, 0, 1, &tmp_iv)) {
        printf("SAB 4 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 3);
        printf("[S4] CTRL=PASS SAB=REJECTED (0+ wrong zero count 1)\n");
    }
    /* 5. 0- claiming 0 zeros at E = 0.5 (paired: 1 zero PASS, 0 zeros REJECTED) */
    g_bad = 0;
    if (!certify_scalar_channel(mesh, 0, 0.5, 0, 1, &tmp_iv) || g_bad ||
        certify_scalar_channel(mesh, 0, 0.5, 0, 0, &tmp_iv)) {
        printf("SAB 5 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 4);
        printf("[S5] CTRL=PASS SAB=REJECTED (0- wrong zero count 0)\n");
    }
    /* 6. k=1 dyn claiming E_- = 0.49934625 already has n_neg = 2 (paired: n_neg=1 PASS, n_neg=2 REJECTED) */
    g_bad = 0;
    if (!certify_coupled_k1(mesh, 0.49934625, 1, 0, 1, &tmp_iv, NULL) || g_bad ||
        certify_coupled_k1(mesh, 0.49934625, 1, 0, 2, &tmp_iv, NULL)) {
        printf("SAB 6 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 5);
        printf("[S6] CTRL=PASS SAB=REJECTED (k=1 dyn E- claiming n_neg=2)\n");
    }
    /* 7. k=1 dyn claiming E_+ = 0.49934635 still has n_neg = 1 (paired: n_neg=2 PASS, n_neg=1 REJECTED) */
    g_bad = 0;
    if (!certify_coupled_k1(mesh, 0.49934635, 1, 1, 2, &tmp_iv, NULL) || g_bad ||
        certify_coupled_k1(mesh, 0.49934635, 1, 1, 1, &tmp_iv, NULL)) {
        printf("SAB 7 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 6);
        printf("[S7] CTRL=PASS SAB=REJECTED (k=1 dyn E+ claiming n_neg=1)\n");
    }
    /* 8. k=1 L^2 claiming n_neg = 2 below E = 0.5 (paired: n_neg=1 PASS, n_neg=2 REJECTED) */
    g_bad = 0;
    if (!certify_coupled_k1(mesh, 0.5, 0, 0, 1, &tmp_iv, NULL) || g_bad ||
        certify_coupled_k1(mesh, 0.5, 0, 0, 2, &tmp_iv, NULL)) {
        printf("SAB 8 FAIL\n"); ok = 0;
    } else {
        fail_mask |= (1 << 7);
        printf("[S8] CTRL=PASS SAB=REJECTED (k=1 L2 claiming n_neg=2)\n");
    }
    g_bad = 0;
    if (ok && fail_mask == 0xff) {
        printf("SABOTAGE SUITE PASS: 8/8 single-target rejections (mask=0xff)\n");
        return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    int only_cert = (argc > 1 && strcmp(argv[1], "--cert") == 0);
    int only_sab = (argc > 1 && (strcmp(argv[1], "--only-sabotage") == 0 || strcmp(argv[1], "--sabotage") == 0));
    BgMesh *mesh = (BgMesh *)calloc(1, sizeof(BgMesh));
    set_round_up();
    if (!mesh) return 1;
    if (only_sab) {
        I cc, ci;
        if (!certify_background_profile(1.4144982633719054, 3.6620366184040285, 1e-7, &cc, &ci, mesh)) {
            free(mesh);
            return 1;
        }
        int r = run_sabotage_suite(mesh);
        free(mesh);
        return r;
    }
    int rc = run_all_certifications(mesh);
    if (rc == 0 && !only_cert) {
        rc = run_sabotage_suite(mesh);
    }
    free(mesh);
    return rc;
}
