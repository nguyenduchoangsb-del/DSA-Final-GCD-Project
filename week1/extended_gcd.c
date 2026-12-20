/*
 * week1/extended_gcd.c
 *
 * Extended Euclidean Algorithm & Number-Theoretic Applications
 * - Implements both Iterative and Recursive 64-bit Extended GCD finding
 *   (gcd, x, y) satisfying Bezout's identity: a*x + b*y = gcd(a, b).
 * - Cross-verifies iterative vs recursive implementations and Bezout identities
 *   using 128-bit arithmetic (overflow-safe for 64-bit inputs).
 * - Application 1: Modular Multiplicative Inverse (a^{-1} mod m)
 * - Application 2: Linear Diophantine Equation Solver (a*x + b*y = c),
 *   including particular solution (x0, y0), general solution family
 *   x(t) = x0 + (b/g)*t, y(t) = y0 - (a/g)*t, and non-negative solution count.
 * - Exports 3 CSV files:
 *     1) extended_gcd_bezout.csv
 *     2) extended_gcd_modinv.csv
 *     3) extended_gcd_diophantine.csv
 *
 * Compile: gcc -O2 -Wall -o extended_gcd extended_gcd.c
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef __SIZEOF_INT128__
typedef __int128 i128_t;
#else
typedef long long i128_t;
#endif

#define STRESS_TESTS 1000

/* Deterministic 64-bit PRNG (SplitMix64) */
static uint64_t rng_state = 0x20260003E876CD01ULL;

static uint64_t splitmix64_next(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* ==================== CORE EXTENDED EUCLIDEAN ALGORITHMS ==================== */

/* Iterative Extended GCD: handles positive, negative, and zero int64_t inputs.
 * Returns g = gcd(|a|, |b|) >= 0 and sets *x, *y such that a*(*x) + b*(*y) = g. */
static int64_t extended_gcd_iter(int64_t a, int64_t b, int64_t *x, int64_t *y, int *steps_out) {
    int sign_a = (a < 0) ? -1 : 1;
    int sign_b = (b < 0) ? -1 : 1;
    int64_t old_r = (a < 0) ? -a : a;
    int64_t r     = (b < 0) ? -b : b;

    int64_t old_s = 1, s = 0;
    int64_t old_t = 0, t = 1;
    int steps = 0;

    while (r != 0) {
        int64_t q = old_r / r;
        int64_t tmp;

        tmp = old_r - q * r; old_r = r; r = tmp;
        tmp = old_s - q * s; old_s = s; s = tmp;
        tmp = old_t - q * t; old_t = t; t = tmp;
        steps++;
    }

    *x = old_s * sign_a;
    *y = old_t * sign_b;
    if (steps_out) *steps_out = steps;
    return old_r;
}

/* Recursive Extended GCD (on non-negative values, wrapped to handle signs) */
static int64_t extended_gcd_rec_nonneg(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (b == 0) {
        *x = 1;
        *y = 0;
        return a;
    }
    int64_t x1 = 0, y1 = 0;
    int64_t g = extended_gcd_rec_nonneg(b, a % b, &x1, &y1);
    *x = y1;
    *y = x1 - (a / b) * y1;
    return g;
}

static int64_t extended_gcd_rec(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    int sign_a = (a < 0) ? -1 : 1;
    int sign_b = (b < 0) ? -1 : 1;
    int64_t ua = (a < 0) ? -a : a;
    int64_t ub = (b < 0) ? -b : b;
    int64_t g = extended_gcd_rec_nonneg(ua, ub, x, y);
    *x *= sign_a;
    *y *= sign_b;
    return g;
}

static int verify_bezout(int64_t a, int64_t b, int64_t g, int64_t x, int64_t y) {
    i128_t lhs = (i128_t)a * (i128_t)x + (i128_t)b * (i128_t)y;
    return (lhs == (i128_t)g);
}

/* ==================== APPLICATION 1: MODULAR INVERSE ==================== */

/* Computes a^{-1} mod m in [0, m - 1].
 * Returns 1 if inverse exists (gcd(a, m) == 1), 0 otherwise. */
static int mod_inverse(int64_t a, int64_t m, int64_t *inv_out, int64_t *gcd_out, int *steps_out) {
    if (m <= 1) {
        if (gcd_out) *gcd_out = 0;
        if (inv_out) *inv_out = 0;
        if (steps_out) *steps_out = 0;
        return 0;
    }

    int64_t a_norm = a % m;
    if (a_norm < 0) a_norm += m;

    int64_t x = 0, y = 0;
    int64_t g = extended_gcd_iter(a_norm, m, &x, &y, steps_out);
    if (gcd_out) *gcd_out = g;

    if (g != 1) {
        if (inv_out) *inv_out = 0;
        return 0;
    }

    int64_t inv = x % m;
    if (inv < 0) inv += m;
    if (inv_out) *inv_out = inv;
    return 1;
}

static int verify_mod_inverse(int64_t a, int64_t m, int64_t inv) {
    if (m <= 1 || inv < 0 || inv >= m) return 0;
    i128_t a_norm = (i128_t)(a % m);
    if (a_norm < 0) a_norm += m;
    i128_t prod = (a_norm * (i128_t)inv) % (i128_t)m;
    return (prod == 1);
}

/* ==================== APPLICATION 2: LINEAR DIOPHANTINE EQUATION ==================== */

typedef struct {
    int solvable;
    int infinite_trivial; /* 1 when a == 0 && b == 0 && c == 0 */
    int64_t g;
    int64_t x0;
    int64_t y0;
    int64_t dx; /* b / g */
    int64_t dy; /* -a / g */
    int has_nonneg_count;
    int64_t nonneg_count;
    int steps;
} DiophantineResult;

/* Integer floor division floor(num / den) for den > 0 */
static i128_t floor_div_pos(i128_t num, i128_t den) {
    i128_t q = num / den;
    i128_t r = num % den;
    if (r < 0) q -= 1;
    return q;
}

/* Integer ceiling division ceil(num / den) for den > 0 */
static i128_t ceil_div_pos(i128_t num, i128_t den) {
    i128_t q = num / den;
    i128_t r = num % den;
    if (r > 0) q += 1;
    return q;
}

static DiophantineResult solve_diophantine(int64_t a, int64_t b, int64_t c) {
    DiophantineResult res;
    res.solvable = 0;
    res.infinite_trivial = 0;
    res.g = 0;
    res.x0 = 0;
    res.y0 = 0;
    res.dx = 0;
    res.dy = 0;
    res.has_nonneg_count = 0;
    res.nonneg_count = 0;
    res.steps = 0;

    if (a == 0 && b == 0) {
        if (c == 0) {
            res.solvable = 1;
            res.infinite_trivial = 1;
        }
        return res;
    }

    int64_t xg = 0, yg = 0;
    int64_t g = extended_gcd_iter(a, b, &xg, &yg, &res.steps);
    res.g = g;

    if (c % g != 0) {
        res.solvable = 0;
        return res;
    }

    res.solvable = 1;
    i128_t k = (i128_t)(c / g);
    i128_t x0 = (i128_t)xg * k;
    i128_t y0 = (i128_t)yg * k;
    i128_t dx = (i128_t)(b / g);
    i128_t dy = (i128_t)(-(a / g));

    /* Shift particular solution so x0 is normalized in [0, |dx| - 1] when dx != 0 */
    if (dx != 0) {
        i128_t step = (dx < 0) ? -dx : dx;
        i128_t rem = x0 % step;
        if (rem < 0) rem += step;
        i128_t t_shift = (rem - x0) / dx;
        x0 += dx * t_shift;
        y0 += dy * t_shift;
    } else if (dy != 0) {
        /* b == 0, a != 0: x is fixed, set y0 = 0 */
        y0 = 0;
    }

    res.x0 = (int64_t)x0;
    res.y0 = (int64_t)y0;
    res.dx = (int64_t)dx;
    res.dy = (int64_t)dy;

    /* Count non-negative solutions (x >= 0, y >= 0) when a > 0 and b > 0 */
    if (a > 0 && b > 0) {
        res.has_nonneg_count = 1;
        if (c < 0) {
            res.nonneg_count = 0;
        } else {
            /* x(t) = x0 + dx*t >= 0  (dx > 0) => t >= ceil(-x0 / dx)
             * y(t) = y0 - |dy|*t >= 0 (-dy > 0) => t <= floor(y0 / (-dy)) */
            i128_t t_min = ceil_div_pos(-x0, dx);
            i128_t t_max = floor_div_pos(y0, -dy);
            res.nonneg_count = (t_max >= t_min) ? (int64_t)(t_max - t_min + 1) : 0;
        }
    }

    return res;
}

static int verify_diophantine_family(int64_t a, int64_t b, int64_t c, const DiophantineResult *res) {
    if (!res->solvable) return 1;
    if (res->infinite_trivial) return (a == 0 && b == 0 && c == 0);
    for (int t = -2; t <= 2; t++) {
        i128_t xt = (i128_t)res->x0 + (i128_t)res->dx * (i128_t)t;
        i128_t yt = (i128_t)res->y0 + (i128_t)res->dy * (i128_t)t;
        i128_t lhs = (i128_t)a * xt + (i128_t)b * yt;
        if (lhs != (i128_t)c) return 0;
    }
    return 1;
}

/* ==================== TEST SUITES & REPORTING ==================== */

static void run_bezout_suite(FILE *csv) {
    typedef struct {
        const char *label;
        int64_t a;
        int64_t b;
    } BezoutCase;

    const BezoutCase cases[] = {
        {"Classic_Small",       240,                  46},
        {"Classic_GCD_3",       99,                   78},
        {"Classic_Coprime",     99,                   70},
        {"Classic_Negative_A", -30,                   18},
        {"Classic_Negative_B",  35,                  -15},
        {"Classic_Both_Neg",   -48,                  -18},
        {"Edge_Zero_B",         42,                    0},
        {"Edge_Zero_A",          0,                  -27},
        {"Fib_10_9",            55,                   34},
        {"Fib_30_29",       832040,               514229},
        {"Fib_46_45_32b", 1836311903LL,       1134903170LL},
        {"Fib_60_59_64b", 1548008755920LL,  956722026041LL},
        {"Fib_92_91_64b", 7540113804746346429LL, 4660046610375530309LL},
        {"Large_64bit_Coprime", 1000000000039LL, 999999999989LL}
    };
    size_t n_cases = sizeof(cases) / sizeof(cases[0]);

    printf("=========================================================================================================================\n");
    printf(" [1] EXTENDED EUCLIDEAN ALGORITHM - BEZOUT IDENTITY: a*x + b*y = gcd(a, b)\n");
    printf("=========================================================================================================================\n");
    printf(" %-20s | %20s | %20s | %8s | %20s | %20s | %4s | %s\n",
           "Case", "a", "b", "gcd", "x", "y", "Step", "Chk");
    printf("----------------------+----------------------+----------------------+----------+----------------------+----------------------+------+-----\n");

    int passed = 0;
    for (size_t i = 0; i < n_cases; i++) {
        int64_t x_it = 0, y_it = 0, x_rc = 0, y_rc = 0;
        int steps = 0;
        int64_t g_it = extended_gcd_iter(cases[i].a, cases[i].b, &x_it, &y_it, &steps);
        int64_t g_rc = extended_gcd_rec(cases[i].a, cases[i].b, &x_rc, &y_rc);

        int ok = (g_it == g_rc) &&
                 verify_bezout(cases[i].a, cases[i].b, g_it, x_it, y_it) &&
                 verify_bezout(cases[i].a, cases[i].b, g_rc, x_rc, y_rc);
        if (ok) passed++;

        printf(" %-20s | %20" PRId64 " | %20" PRId64 " | %8" PRId64 " | %20" PRId64 " | %20" PRId64 " | %4d | %s\n",
               cases[i].label, cases[i].a, cases[i].b, g_it, x_it, y_it, steps, ok ? "PASS" : "FAIL");

        fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",%d,%d\n",
                cases[i].label, cases[i].a, cases[i].b, g_it, x_it, y_it, steps, ok);
    }

    /* Randomized 64-bit stress verification */
    int stress_ok = 0;
    for (int i = 0; i < STRESS_TESTS; i++) {
        int64_t a = (int64_t)(splitmix64_next() >> 2); /* positive up to 2^62 - 1 */
        int64_t b = (int64_t)(splitmix64_next() >> 2);
        if (splitmix64_next() & 1ULL) a = -a;
        if (splitmix64_next() & 1ULL) b = -b;
        int64_t x = 0, y = 0, xr = 0, yr = 0;
        int steps = 0;
        int64_t g = extended_gcd_iter(a, b, &x, &y, &steps);
        int64_t gr = extended_gcd_rec(a, b, &xr, &yr);
        if (g == gr && verify_bezout(a, b, g, x, y) && verify_bezout(a, b, gr, xr, yr)) {
            stress_ok++;
        }
    }

    printf("----------------------+----------------------+----------------------+----------+----------------------+----------------------+------+-----\n");
    printf(" Bezout Summary: Curated cases = %d/%zu PASS | Random 64-bit stress test = %d/%d PASS\n\n",
           passed, n_cases, stress_ok, STRESS_TESTS);
}

static void run_modinv_suite(FILE *csv) {
    typedef struct {
        const char *label;
        int64_t a;
        int64_t m;
    } ModInvCase;

    const ModInvCase cases[] = {
        {"Small_Coprime_1",        3,                       11},
        {"Small_Coprime_2",       17,                       43},
        {"Small_Coprime_3",       10,                       17},
        {"Negative_Input",        -5,                       13},
        {"Not_Coprime_1",          6,                        9},
        {"Not_Coprime_2",         14,                       21},
        {"Prime_1e9_plus_7",   123456789LL,         1000000007LL},
        {"Mersenne_2_31_m1",   987654321LL,         2147483647LL},
        {"RSA_Toy_e_phi",      65537LL,         3120LL * 1000003LL},
        {"RSA_64bit_Example",  65537LL,  1000000006LL * 1000000008LL + 1LL},
        {"Mersenne_2_61_m1",  314159265358979323LL, 2305843009213693951LL},
        {"Large_Not_Coprime", 1000000000000LL,  2500000000000LL}
    };
    size_t n_cases = sizeof(cases) / sizeof(cases[0]);

    printf("=================================================================================================================\n");
    printf(" [2] APPLICATION 1 - MODULAR MULTIPLICATIVE INVERSE: a^(-1) mod m\n");
    printf("=================================================================================================================\n");
    printf(" %-20s | %20s | %20s | %10s | %20s | %4s | %s\n",
           "Case", "a", "m", "gcd(a,m)", "a^(-1) mod m", "Step", "Status");
    printf("----------------------+----------------------+----------------------+------------+----------------------+------+---------\n");

    int passed = 0;
    for (size_t i = 0; i < n_cases; i++) {
        int64_t inv = 0, g = 0;
        int steps = 0;
        int exists = mod_inverse(cases[i].a, cases[i].m, &inv, &g, &steps);
        int ok = exists ? verify_mod_inverse(cases[i].a, cases[i].m, inv) : (g != 1);
        if (ok) passed++;

        if (exists) {
            printf(" %-20s | %20" PRId64 " | %20" PRId64 " | %10" PRId64 " | %20" PRId64 " | %4d | %s\n",
                   cases[i].label, cases[i].a, cases[i].m, g, inv, steps, ok ? "PASS" : "FAIL");
            fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",1,%" PRId64 ",%d,%d\n",
                    cases[i].label, cases[i].a, cases[i].m, g, inv, steps, ok);
        } else {
            printf(" %-20s | %20" PRId64 " | %20" PRId64 " | %10" PRId64 " | %20s | %4d | %s\n",
                   cases[i].label, cases[i].a, cases[i].m, g, "NONE (gcd != 1)", steps, ok ? "PASS" : "FAIL");
            fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",0,,%d,%d\n",
                    cases[i].label, cases[i].a, cases[i].m, g, steps, ok);
        }
    }

    /* Randomized modular inverse stress test */
    int stress_ok = 0;
    for (int i = 0; i < STRESS_TESTS; i++) {
        int64_t m = (int64_t)((splitmix64_next() >> 3) + 2ULL);
        int64_t a = (int64_t)(splitmix64_next() >> 3);
        int64_t inv = 0, g = 0;
        int steps = 0;
        int exists = mod_inverse(a, m, &inv, &g, &steps);
        if (exists ? verify_mod_inverse(a, m, inv) : (g != 1)) {
            stress_ok++;
        }
    }

    printf("----------------------+----------------------+----------------------+------------+----------------------+------+---------\n");
    printf(" Modular Inverse Summary: Curated cases = %d/%zu PASS | Random 64-bit stress test = %d/%d PASS\n\n",
           passed, n_cases, stress_ok, STRESS_TESTS);
}

static void run_diophantine_suite(FILE *csv) {
    typedef struct {
        const char *label;
        int64_t a;
        int64_t b;
        int64_t c;
    } DiophCase;

    const DiophCase cases[] = {
        {"Classic_Solvable_1",    258,        147,       369},
        {"Coin_Change_15_25",      15,         25,       100},
        {"Coin_Change_7_11",        7,         11,       100},
        {"Small_Solvable",         12,         18,        30},
        {"Unsolvable_1",            6,          9,        20},
        {"Unsolvable_2",           14,         21,        10},
        {"Negative_Coeff_A",      -18,         42,        12},
        {"Negative_Coeff_B",       35,        -15,        25},
        {"Both_Negative",         -24,        -36,       -60},
        {"Zero_Coeff_B",           12,          0,        48},
        {"Zero_Coeff_A_Unsolv",     0,         15,        22},
        {"Fib_45_44_Dioph",  1134903170LL, 701408733LL, 1000LL},
        {"Large_64bit_Dioph", 1000000007LL, 998244353LL, 1234567890123LL}
    };
    size_t n_cases = sizeof(cases) / sizeof(cases[0]);

    printf("====================================================================================================================================\n");
    printf(" [3] APPLICATION 2 - LINEAR DIOPHANTINE EQUATION: a*x + b*y = c\n");
    printf("     General solution: x(t) = x0 + dx*t,  y(t) = y0 + dy*t  (dx = b/g, dy = -a/g, t in Z)\n");
    printf("====================================================================================================================================\n");
    printf(" %-20s | %12s | %12s | %14s | %6s | %13s | %15s | %11s | %11s | %6s | %s\n",
           "Case", "a", "b", "c", "g", "x0", "y0", "dx=b/g", "dy=-a/g", "NonNeg", "Chk");
    printf("----------------------+--------------+--------------+----------------+--------+---------------+-----------------+-------------+-------------+--------+-----\n");

    int passed = 0;
    for (size_t i = 0; i < n_cases; i++) {
        DiophantineResult r = solve_diophantine(cases[i].a, cases[i].b, cases[i].c);
        int ok = verify_diophantine_family(cases[i].a, cases[i].b, cases[i].c, &r);
        if (ok) passed++;

        if (r.solvable) {
            if (r.has_nonneg_count) {
                printf(" %-20s | %12" PRId64 " | %12" PRId64 " | %14" PRId64 " | %6" PRId64 " | %13" PRId64 " | %15" PRId64 " | %11" PRId64 " | %11" PRId64 " | %6" PRId64 " | %s\n",
                       cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g,
                       r.x0, r.y0, r.dx, r.dy, r.nonneg_count, ok ? "PASS" : "FAIL");
                fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",1,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",%d,%d\n",
                        cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g,
                        r.x0, r.y0, r.dx, r.dy, r.nonneg_count, r.steps, ok);
            } else {
                printf(" %-20s | %12" PRId64 " | %12" PRId64 " | %14" PRId64 " | %6" PRId64 " | %13" PRId64 " | %15" PRId64 " | %11" PRId64 " | %11" PRId64 " | %6s | %s\n",
                       cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g,
                       r.x0, r.y0, r.dx, r.dy, "N/A", ok ? "PASS" : "FAIL");
                fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",1,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",,%d,%d\n",
                        cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g,
                        r.x0, r.y0, r.dx, r.dy, r.steps, ok);
            }
        } else {
            printf(" %-20s | %12" PRId64 " | %12" PRId64 " | %14" PRId64 " | %6" PRId64 " | %13s | %15s | %11s | %11s | %6s | %s\n",
                   cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g,
                   "NO SOLUTION", "(g !| c)", "-", "-", "0", ok ? "PASS" : "FAIL");
            fprintf(csv, "%s,%" PRId64 ",%" PRId64 ",%" PRId64 ",%" PRId64 ",0,,,,,,%d,%d\n",
                    cases[i].label, cases[i].a, cases[i].b, cases[i].c, r.g, r.steps, ok);
        }
    }

    /* Randomized Diophantine stress test */
    int stress_ok = 0;
    for (int i = 0; i < STRESS_TESTS; i++) {
        int64_t a = (int64_t)((splitmix64_next() % 1000000000ULL) + 1ULL);
        int64_t b = (int64_t)((splitmix64_next() % 1000000000ULL) + 1ULL);
        int64_t c = (int64_t)(splitmix64_next() % 1000000000000ULL);
        if (splitmix64_next() & 1ULL) a = -a;
        if (splitmix64_next() & 1ULL) b = -b;
        if (splitmix64_next() & 1ULL) c = -c;

        DiophantineResult r = solve_diophantine(a, b, c);
        int expected_solvable = (c % r.g == 0);
        if (r.solvable == expected_solvable && verify_diophantine_family(a, b, c, &r)) {
            stress_ok++;
        }
    }

    printf("----------------------+--------------+--------------+----------------+--------+---------------+-----------------+-------------+-------------+--------+-----\n");
    printf(" Diophantine Summary: Curated cases = %d/%zu PASS | Random stress test = %d/%d PASS\n\n",
           passed, n_cases, stress_ok, STRESS_TESTS);
}

int main(int argc, char *argv[]) {
    const char *bezout_path = (argc > 1) ? argv[1] : "extended_gcd_bezout.csv";
    const char *modinv_path = (argc > 2) ? argv[2] : "extended_gcd_modinv.csv";
    const char *dioph_path  = (argc > 3) ? argv[3] : "extended_gcd_diophantine.csv";

    FILE *csv_bezout = fopen(bezout_path, "w");
    FILE *csv_modinv = fopen(modinv_path, "w");
    FILE *csv_dioph  = fopen(dioph_path,  "w");

    if (!csv_bezout || !csv_modinv || !csv_dioph) {
        fprintf(stderr, "Error: cannot open CSV output files.\n");
        if (csv_bezout) fclose(csv_bezout);
        if (csv_modinv) fclose(csv_modinv);
        if (csv_dioph)  fclose(csv_dioph);
        return 1;
    }

    fprintf(csv_bezout, "case_name,a,b,gcd,x,y,steps,verified\n");
    fprintf(csv_modinv, "case_name,a,m,gcd,exists,inverse,steps,verified\n");
    fprintf(csv_dioph,  "case_name,a,b,c,gcd,solvable,x0,y0,dx,dy,nonneg_solutions,steps,verified\n");

    run_bezout_suite(csv_bezout);
    run_modinv_suite(csv_modinv);
    run_diophantine_suite(csv_dioph);

    fclose(csv_bezout);
    fclose(csv_modinv);
    fclose(csv_dioph);

    printf("CSV exported successfully to:\n  - %s\n  - %s\n  - %s\n",
           bezout_path, modinv_path, dioph_path);
    return 0;
}
