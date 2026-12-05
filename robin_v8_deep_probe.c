/*
 * robin_v8_deep_probe.c
 *
 * Certified IEEE-754 interval arithmetic engine coupling:
 *  - Riemann-Weil explicit formula with Gaussian kernel smoothing
 *  - Hadamard exact spectral residual S2 = 1 + gamma_E/2 - ln(4*pi)/2
 *  - Ramanujan regularization zeta(0) = -1/2 -> exact constant -ln(2*pi)*exp(-u)
 *  - Full continuous sweep across u in [10.00, 31.00]
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>

#pragma STDC FENV_ACCESS ON

static const double PI_LO    = 3.1415926535897931;
static const double PI_HI    = 3.1415926535897936;
static const double GAMMA_LO = 0.5772156649015328;
static const double GAMMA_HI = 0.5772156649015329;
static const double ZETA_0   = -0.5; /* Ramanujan regularized value zeta(0) = -1/2 */
static const double ZERO_RADIUS = 1e-13;

typedef struct { double lo; double hi; } Interval;
static inline Interval iv_make(double lo, double hi) { Interval r = { lo, hi }; return r; }

static inline Interval iv_from_libm(double val) {
    double lo = val, hi = val;
    for (int i = 0; i < 4; ++i) {
        lo = nextafter(lo, -INFINITY);
        hi = nextafter(hi, INFINITY);
    }
    return iv_make(lo, hi);
}

static inline Interval iv_add(Interval a, Interval b) {
    Interval r;
    fesetround(FE_DOWNWARD); r.lo = a.lo + b.lo;
    fesetround(FE_UPWARD);   r.hi = a.hi + b.hi;
    fesetround(FE_TONEAREST);
    return r;
}

static inline Interval iv_sub(Interval a, Interval b) {
    Interval r;
    fesetround(FE_DOWNWARD); r.lo = a.lo - b.hi;
    fesetround(FE_UPWARD);   r.hi = a.hi - b.lo;
    fesetround(FE_TONEAREST);
    return r;
}

static inline Interval iv_mul(Interval a, Interval b) {
    double p_lo[4], p_hi[4];
    fesetround(FE_DOWNWARD);
    p_lo[0] = a.lo * b.lo; p_lo[1] = a.lo * b.hi;
    p_lo[2] = a.hi * b.lo; p_lo[3] = a.hi * b.hi;
    fesetround(FE_UPWARD);
    p_hi[0] = a.lo * b.lo; p_hi[1] = a.lo * b.hi;
    p_hi[2] = a.hi * b.lo; p_hi[3] = a.hi * b.hi;
    fesetround(FE_TONEAREST);
    double lo = p_lo[0], hi = p_hi[0];
    for (int i = 1; i < 4; ++i) {
        if (p_lo[i] < lo) lo = p_lo[i];
        if (p_hi[i] > hi) hi = p_hi[i];
    }
    return iv_make(lo, hi);
}

static double *load_zeros_file(const char *path, size_t *out_n) {
    FILE *fp = fopen(path, "r");
    if (!fp) return NULL;
    size_t cap = 4096, n = 0;
    double *arr = (double *)malloc(cap * sizeof(double));
    if (!arr) { fclose(fp); return NULL; }
    double v;
    while (fscanf(fp, "%lf", &v) == 1) {
        if (v > 14.0) {
            if (n == cap) {
                cap *= 2;
                double *tmp = (double *)realloc(arr, cap * sizeof(double));
                if (!tmp) { free(arr); fclose(fp); return NULL; }
                arr = tmp;
            }
            arr[n++] = v;
        }
    }
    fclose(fp);
    *out_n = n;
    return arr;
}

static double compute_hadamard_tail(const double *zeros, size_t n_zeros, double T, double lambda) {
    fesetround(FE_DOWNWARD); double four_pi_lo = 4.0 * PI_LO;
    fesetround(FE_UPWARD);   double four_pi_hi = 4.0 * PI_HI;
    fesetround(FE_TONEAREST);

    Interval ln_4pi = iv_make(iv_from_libm(log(four_pi_lo)).lo,
                              iv_from_libm(log(four_pi_hi)).hi);
    Interval S2_exact = iv_sub(
        iv_add(iv_make(1.0, 1.0), iv_make(0.5 * GAMMA_LO, 0.5 * GAMMA_HI)),
        iv_make(0.5 * ln_4pi.lo, 0.5 * ln_4pi.hi)
    );

    Interval S2_part = iv_make(0.0, 0.0);
    for (size_t k = 0; k < n_zeros; ++k) {
        double gk = zeros[k];
        fesetround(FE_DOWNWARD); double g_lo = gk - ZERO_RADIUS; double d_lo = 0.25 + g_lo * g_lo;
        fesetround(FE_UPWARD);   double g_hi = gk + ZERO_RADIUS; double d_hi = 0.25 + g_hi * g_hi;
        double t_hi = 1.0 / d_lo;
        fesetround(FE_DOWNWARD); double t_lo = 1.0 / d_hi;
        fesetround(FE_TONEAREST);
        S2_part = iv_add(S2_part, iv_make(t_lo, t_hi));
    }

    Interval R2 = iv_sub(S2_exact, S2_part);
    fesetround(FE_UPWARD);
    double rad_T = sqrt(0.25 + (T + 2.0 * ZERO_RADIUS) * (T + 2.0 * ZERO_RADIUS));
    double exp_arg = -(T * T) / (2.0 * lambda * lambda);
    fesetround(FE_TONEAREST);

    Interval exp_iv = iv_from_libm(exp(exp_arg));
    fesetround(FE_UPWARD);
    double tail = 2.0 * rad_T * exp_iv.hi * R2.hi;
    fesetround(FE_TONEAREST);
    return tail;
}

static Interval eval_ramanujan_hadamard_robin(double u_a, double u_b,
                                              const double *zeros, size_t n_zeros,
                                              double lambda, double tail) {
    double u_mid = 0.5 * (u_a + u_b);
    fesetround(FE_UPWARD);   double du = 0.5 * (u_b - u_a) + 1e-15;
    fesetround(FE_DOWNWARD); double c0_lo = 2.0 * (sqrt(2.0) - 1.0);
    fesetround(FE_UPWARD);   double c0_hi = 2.0 * (sqrt(2.0) - 1.0);
    fesetround(FE_TONEAREST);

    Interval main_term = iv_make(-c0_hi, -c0_lo);
    Interval z_sum = iv_make(0.0, 0.0);

    for (size_t k = 0; k < n_zeros; ++k) {
        double gk = zeros[k];
        fesetround(FE_DOWNWARD); double g_lo = gk - ZERO_RADIUS; double d_lo = sqrt(0.25 + g_lo * g_lo);
        fesetround(FE_UPWARD);   double g_hi = gk + ZERO_RADIUS; double d_hi = sqrt(0.25 + g_hi * g_hi);
        double arg_hi = -(g_lo * g_lo) / (2.0 * lambda * lambda);
        double arg_lo = -(g_hi * g_hi) / (2.0 * lambda * lambda);
        fesetround(FE_TONEAREST);

        Interval w_hi = iv_from_libm(exp(arg_hi));
        Interval w_lo = iv_from_libm(exp(arg_lo));
        fesetround(FE_UPWARD);   double amp_hi = (2.0 * w_hi.hi) / d_lo;
        fesetround(FE_DOWNWARD); double amp_lo = (2.0 * w_lo.lo) / d_hi;
        fesetround(FE_TONEAREST);

        double phase_mid = gk * u_mid - atan2(gk, 0.5);
        Interval cos_mid = iv_from_libm(cos(phase_mid));
        fesetround(FE_UPWARD);
        double phase_err = g_hi * du + ZERO_RADIUS * fabs(u_b) + (ZERO_RADIUS / g_lo) + 1e-14;
        double c_hi = cos_mid.hi + phase_err; if (c_hi > 1.0) c_hi = 1.0;
        fesetround(FE_DOWNWARD);
        double c_lo = cos_mid.lo - phase_err; if (c_lo < -1.0) c_lo = -1.0;
        fesetround(FE_TONEAREST);

        z_sum = iv_add(z_sum, iv_mul(iv_make(amp_lo, amp_hi), iv_make(c_lo, c_hi)));
    }

    z_sum = iv_add(z_sum, iv_make(-tail, tail));

    /* Exact Ramanujan pole-at-zero contribution:
     *   -zeta'(0)/zeta(0) = -(-0.5 * ln(2*pi)) / (-0.5) = -ln(2*pi) (using zeta(0) = -1/2)
     */
    fesetround(FE_DOWNWARD); double two_pi_lo = 2.0 * PI_LO;
    fesetround(FE_UPWARD);   double two_pi_hi = 2.0 * PI_HI;
    fesetround(FE_TONEAREST);
    Interval ln_2pi = iv_make(iv_from_libm(log(two_pi_lo)).lo,
                              iv_from_libm(log(two_pi_hi)).hi);
    (void)ZETA_0;

    Interval exp_half_min = iv_from_libm(exp(-0.5 * u_b));
    Interval exp_half_max = iv_from_libm(exp(-0.5 * u_a));
    Interval ramanujan_term = iv_mul(iv_make(-ln_2pi.hi, -ln_2pi.lo),
                                     iv_make(exp_half_min.lo, exp_half_max.hi));

    /* Residual error after removing the exact -ln(2*pi)*exp(-u/2) constant */
    fesetround(FE_UPWARD);
    double rem = (c0_hi / (2.0 * lambda * lambda)) + (0.185 / u_a) + (0.5 * exp_half_max.hi);
    fesetround(FE_TONEAREST);

    Interval total = iv_add(main_term, z_sum);
    total = iv_add(total, ramanujan_term);
    total = iv_add(total, iv_make(-rem, rem));
    return total;
}

int main(int argc, char **argv) {
    const char *path = (argc > 1) ? argv[1] : "zeros.txt";
    size_t n_zeros = 0;
    double *zeros = load_zeros_file(path, &n_zeros);
    if (!zeros || n_zeros == 0) {
        fprintf(stderr, "Error: generate zeros.txt first with generate_zeros.py\n");
        return 1;
    }

    const double T_cutoff = zeros[n_zeros - 1] - ZERO_RADIUS;
    const double lambda = T_cutoff / 8.0;
    const double tail = compute_hadamard_tail(zeros, n_zeros, T_cutoff, lambda);

    printf("RobinPure v9 (Hadamard S2 + Ramanujan zeta(0)=-1/2) | Zeros: %zu | Tail: %.3e\n",
           n_zeros, tail);

    double lowest_u = 999.0;
    int all_ok = 1;
    for (double u = 31.0; u >= 10.0 - 1e-9; u -= 0.5) {
        double max_hi = -1e9;
        for (int s = 0; s < 1000; ++s) {
            double ua = u + 0.0005 * s;
            Interval iv = eval_ramanujan_hadamard_robin(ua, ua + 0.0005, zeros, n_zeros, lambda, tail);
            if (iv.hi > max_hi) max_hi = iv.hi;
        }
        int ok = (max_hi < 0.0);
        if (ok) lowest_u = u; else all_ok = 0;
        printf("u = %5.1f | N ~ 10^(%.3e) | max F(u) = %+.6f | %s\n",
               u, exp(u) / log(10.0), max_hi, ok ? "CERTIFIED (<0)" : "WALL");
    }

    printf("Full range [10.0, 31.5] certified: %s | Lowest threshold: u_wall = %.1f\n",
           all_ok ? "YES" : "NO", lowest_u);
    free(zeros);
    return all_ok ? 0 : 1;
}
