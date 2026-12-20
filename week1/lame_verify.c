/*
 * week1/lame_verify.c
 *
 * Lamé's Theorem Verification for the Euclidean Algorithm
 * - Verifies worst-case division step counts on consecutive Fibonacci pairs
 *   (F_{n+1}, F_n) for both unsigned 32-bit (uint32_t) and unsigned 64-bit (uint64_t).
 * - Compares empirical step counts against:
 *     1) Classic Lamé decimal bound:   steps <= 5 * d,  where d = digits_10(b)
 *     2) Tight golden-ratio bound:     steps <= floor(log_phi(b)) + 1
 *     3) Bit-length bound:             steps <= floor(log_phi(2) * bits(b)) + 1
 * - Exhaustively verifies on 1 <= b <= a <= 2000 that Fibonacci pairs achieve
 *   the minimum inputs for each step count k.
 * - Compares worst-case Fibonacci behavior against random 32-bit and 64-bit pairs.
 * - Exports full results to CSV (default: lame_verify.csv).
 *
 * Compile: gcc -O2 -Wall -o lame_verify lame_verify.c -lm
 */

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define PHI 1.618033988749894848204586834365638118L
#define RANDOM_SAMPLES 100000
#define EXHAUSTIVE_LIMIT 2000

/* Deterministic 64-bit PRNG (SplitMix64) for reproducible benchmarks */
static uint64_t rng_state = 0x20260001DCAFEBABULL;

static uint64_t splitmix64_next(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static uint32_t euclid_gcd_steps_u32(uint32_t a, uint32_t b, int *steps) {
    int count = 0;
    while (b != 0U) {
        uint32_t r = a % b;
        a = b;
        b = r;
        count++;
    }
    *steps = count;
    return a;
}

static uint64_t euclid_gcd_steps_u64(uint64_t a, uint64_t b, int *steps) {
    int count = 0;
    while (b != 0ULL) {
        uint64_t r = a % b;
        a = b;
        b = r;
        count++;
    }
    *steps = count;
    return a;
}

static int count_decimal_digits_u64(uint64_t n) {
    if (n == 0ULL) return 1;
    int digits = 0;
    while (n > 0ULL) {
        digits++;
        n /= 10ULL;
    }
    return digits;
}

static int count_bits_u64(uint64_t n) {
    if (n == 0ULL) return 1;
    int bits = 0;
    while (n > 0ULL) {
        bits++;
        n >>= 1;
    }
    return bits;
}

/* Tight golden-ratio upper bound: floor(log_phi(b)) + 1 */
static int lame_phi_bound(uint64_t b) {
    if (b <= 1ULL) return 1;
    long double val = logl((long double)b) / logl(PHI);
    return (int)floorl(val) + 1;
}

/* Bit-length bound: floor(log_phi(2) * bits(b)) + 1 */
static int lame_bit_bound(int bits) {
    long double log_phi_2 = logl(2.0L) / logl(PHI);
    return (int)floorl(log_phi_2 * (long double)bits) + 1;
}

static void run_fibonacci_verification_32(FILE *csv) {
    uint32_t f_prev = 1U; /* F_1 */
    uint32_t f_curr = 1U; /* F_2 */
    int n = 2;            /* Pair is (F_{n+1}, F_n) starting at n=2: (F_3, F_2) = (2, 1) */

    int total_pairs = 0;
    int pass_5d = 0;
    int pass_phi = 0;
    int pass_exact_n_minus_1 = 0;
    int max_steps = 0;
    int max_n = 0;
    uint32_t max_a = 0, max_b = 0;

    printf("====================================================================================================\n");
    printf(" [1] LAME VERIFICATION - 32-BIT UNSIGNED (uint32_t) CONSECUTIVE FIBONACCI PAIRS (F_{n+1}, F_n)\n");
    printf("====================================================================================================\n");
    printf(" %-4s | %-12s | %-12s | %-3s | %-5s | %-4s | %-6s | %-6s | %-5s | %-6s | %-6s\n",
           "n", "F_{n+1}", "F_n", "GCD", "Steps", "Dig", "5*d", "PhiBnd", "Bits", "BitBnd", "Status");
    printf("------+--------------+--------------+-----+-------+------+--------+--------+-------+--------+--------\n");

    /* Generate F_{n+1} = f_curr + f_prev while it fits in uint32_t */
    while (f_curr <= UINT32_MAX - f_prev) {
        uint32_t f_next = f_curr + f_prev; /* F_{n+1} */
        uint32_t a = f_next;
        uint32_t b = f_curr;

        int steps = 0;
        uint32_t g = euclid_gcd_steps_u32(a, b, &steps);
        int digits = count_decimal_digits_u64((uint64_t)b);
        int bits = count_bits_u64((uint64_t)b);
        int bound_5d = 5 * digits;
        int bound_phi = lame_phi_bound((uint64_t)b);
        int bound_bit = lame_bit_bound(bits);

        int ok_5d = (steps <= bound_5d);
        int ok_phi = (steps <= bound_phi);
        int ok_exact = (steps == n - 1);

        total_pairs++;
        if (ok_5d) pass_5d++;
        if (ok_phi) pass_phi++;
        if (ok_exact) pass_exact_n_minus_1++;

        if (steps >= max_steps) {
            max_steps = steps;
            max_n = n;
            max_a = a;
            max_b = b;
        }

        /* Print first 10, every 5th, and last 5 rows to keep terminal concise, write ALL to CSV */
        if (n <= 11 || n % 5 == 0 || f_next > UINT32_MAX - f_curr || n >= 43) {
            printf(" %-4d | %12" PRIu32 " | %12" PRIu32 " | %-3" PRIu32 " | %5d | %4d | %6d | %6d | %5d | %6d | %-6s\n",
                   n, a, b, g, steps, digits, bound_5d, bound_phi, bits, bound_bit,
                   (ok_5d && ok_phi && g == 1U) ? "PASS" : "FAIL");
        }

        fprintf(csv, "32,%d,%" PRIu32 ",%" PRIu32 ",%" PRIu32 ",%d,%d,%d,%d,%d,%d,%d,%d,%.6f\n",
                n, a, b, g, steps, digits, bound_5d, bound_phi, bits, bound_bit,
                ok_5d, ok_phi, (double)steps / (double)bound_5d);

        f_prev = f_curr;
        f_curr = f_next;
        n++;
    }

    printf("------+--------------+--------------+-----+-------+------+--------+--------+-------+--------+--------\n");
    printf(" 32-bit Summary: %d pairs tested (n = 2..%d)\n", total_pairs, max_n);
    printf("   Max 32-bit pair : (F_%d, F_%d) = (%" PRIu32 ", %" PRIu32 ") -> %d steps (5*d = %d, phi_bound = %d)\n",
           max_n + 1, max_n, max_a, max_b, max_steps,
           5 * count_decimal_digits_u64((uint64_t)max_b), lame_phi_bound((uint64_t)max_b));
    printf("   Checks passed   : Lame 5d = %d/%d | Phi bound = %d/%d | Exact (steps == n-1) = %d/%d\n\n",
           pass_5d, total_pairs, pass_phi, total_pairs, pass_exact_n_minus_1, total_pairs);
}

static void run_fibonacci_verification_64(FILE *csv) {
    uint64_t f_prev = 1ULL; /* F_1 */
    uint64_t f_curr = 1ULL; /* F_2 */
    int n = 2;

    int total_pairs = 0;
    int pass_5d = 0;
    int pass_phi = 0;
    int pass_exact_n_minus_1 = 0;
    int max_steps = 0;
    int max_n = 0;
    uint64_t max_a = 0, max_b = 0;

    printf("================================================================================================================\n");
    printf(" [2] LAME VERIFICATION - 64-BIT UNSIGNED (uint64_t) CONSECUTIVE FIBONACCI PAIRS (F_{n+1}, F_n)\n");
    printf("================================================================================================================\n");
    printf(" %-4s | %-20s | %-20s | %-3s | %-5s | %-4s | %-6s | %-6s | %-5s | %-6s | %-6s\n",
           "n", "F_{n+1}", "F_n", "GCD", "Steps", "Dig", "5*d", "PhiBnd", "Bits", "BitBnd", "Status");
    printf("------+----------------------+----------------------+-----+-------+------+--------+--------+-------+--------+--------\n");

    while (f_curr <= UINT64_MAX - f_prev) {
        uint64_t f_next = f_curr + f_prev; /* F_{n+1} */
        uint64_t a = f_next;
        uint64_t b = f_curr;

        int steps = 0;
        uint64_t g = euclid_gcd_steps_u64(a, b, &steps);
        int digits = count_decimal_digits_u64(b);
        int bits = count_bits_u64(b);
        int bound_5d = 5 * digits;
        int bound_phi = lame_phi_bound(b);
        int bound_bit = lame_bit_bound(bits);

        int ok_5d = (steps <= bound_5d);
        int ok_phi = (steps <= bound_phi);
        int ok_exact = (steps == n - 1);

        total_pairs++;
        if (ok_5d) pass_5d++;
        if (ok_phi) pass_phi++;
        if (ok_exact) pass_exact_n_minus_1++;

        if (steps >= max_steps) {
            max_steps = steps;
            max_n = n;
            max_a = a;
            max_b = b;
        }

        /* Print key milestones to terminal, write ALL 91 rows to CSV */
        if (n <= 10 || n == 46 || n == 47 || n % 10 == 0 || n >= 88) {
            printf(" %-4d | %20" PRIu64 " | %20" PRIu64 " | %-3" PRIu64 " | %5d | %4d | %6d | %6d | %5d | %6d | %-6s\n",
                   n, a, b, g, steps, digits, bound_5d, bound_phi, bits, bound_bit,
                   (ok_5d && ok_phi && g == 1ULL) ? "PASS" : "FAIL");
        }

        fprintf(csv, "64,%d,%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%d,%d,%d,%d,%d,%d,%d,%d,%.6f\n",
                n, a, b, g, steps, digits, bound_5d, bound_phi, bits, bound_bit,
                ok_5d, ok_phi, (double)steps / (double)bound_5d);

        f_prev = f_curr;
        f_curr = f_next;
        n++;
    }

    printf("------+----------------------+----------------------+-----+-------+------+--------+--------+-------+--------+--------\n");
    printf(" 64-bit Summary: %d pairs tested (n = 2..%d)\n", total_pairs, max_n);
    printf("   Max 64-bit pair : (F_%d, F_%d) = (%" PRIu64 ", %" PRIu64 ") -> %d steps (5*d = %d, phi_bound = %d)\n",
           max_n + 1, max_n, max_a, max_b, max_steps,
           5 * count_decimal_digits_u64(max_b), lame_phi_bound(max_b));
    printf("   Checks passed   : Lame 5d = %d/%d | Phi bound = %d/%d | Exact (steps == n-1) = %d/%d\n\n",
           pass_5d, total_pairs, pass_phi, total_pairs, pass_exact_n_minus_1, total_pairs);
}

/* Exhaustively find minimal (a, b) with 1 <= b <= a <= EXHAUSTIVE_LIMIT requiring k steps */
static void run_exhaustive_minimality_check(void) {
    int min_a[32], min_b[32];
    int found[32] = {0};
    int max_k = 0;

    for (int a = 1; a <= EXHAUSTIVE_LIMIT; a++) {
        for (int b = 1; b <= a; b++) {
            int steps = 0;
            euclid_gcd_steps_u32((uint32_t)a, (uint32_t)b, &steps);
            if (steps < 32) {
                if (!found[steps] || b < min_b[steps] || (b == min_b[steps] && a < min_a[steps])) {
                    found[steps] = 1;
                    min_a[steps] = a;
                    min_b[steps] = b;
                }
                if (steps > max_k) max_k = steps;
            }
        }
    }

    printf("====================================================================================================\n");
    printf(" [3] EXHAUSTIVE MINIMALITY CHECK (1 <= b <= a <= %d): SMALLEST PAIR FOR EACH STEP COUNT k\n",
           EXHAUSTIVE_LIMIT);
    printf("====================================================================================================\n");
    printf(" %-7s | %-18s | %-26s | %-10s\n", "Steps k", "Smallest (a, b)", "Expected (F_{k+2},F_{k+1})", "Matches?");
    printf("---------+--------------------+----------------------------+------------\n");

    uint64_t fib[32];
    fib[0] = 0; fib[1] = 1;
    for (int i = 2; i < 32; i++) fib[i] = fib[i - 1] + fib[i - 2];

    int all_match = 1;
    for (int k = 1; k <= max_k; k++) {
        /* For k=1, smallest (a,b) with b<=a is (1,1)=(F_2,F_1); for k>=2, smallest is (F_{k+2}, F_{k+1}) */
        uint64_t exp_a = (k == 1) ? 1 : fib[k + 2];
        uint64_t exp_b = (k == 1) ? 1 : fib[k + 1];
        int match = ((uint64_t)min_a[k] == exp_a && (uint64_t)min_b[k] == exp_b);
        if (!match) all_match = 0;
        printf(" %-7d | (%6d, %6d)   | (%10" PRIu64 ", %10" PRIu64 ")   | %-10s\n",
               k, min_a[k], min_b[k], exp_a, exp_b, match ? "EXACT" : "DIFF");
    }
    printf("---------+--------------------+----------------------------+------------\n");
    printf(" Result: %s (confirms Fibonacci pairs are the exact minimal worst-case inputs).\n\n",
           all_match ? "ALL EXACT MATCH" : "MISMATCH DETECTED");
}

/* Random 32-bit and 64-bit comparison against worst-case Lamé bound and Porter/Knuth average */
static void run_random_comparison(void) {
    uint64_t sum32 = 0, sum64 = 0;
    int max32 = 0, max64 = 0;
    int violations32 = 0, violations64 = 0;

    for (int i = 0; i < RANDOM_SAMPLES; i++) {
        uint32_t a32 = (uint32_t)(splitmix64_next() & 0xFFFFFFFFULL);
        uint32_t b32 = (uint32_t)(splitmix64_next() & 0xFFFFFFFFULL);
        if (a32 == 0U) a32 = 1U;
        if (b32 == 0U) b32 = 1U;
        if (a32 < b32) { uint32_t t = a32; a32 = b32; b32 = t; }

        int s32 = 0;
        euclid_gcd_steps_u32(a32, b32, &s32);
        sum32 += (uint64_t)s32;
        if (s32 > max32) max32 = s32;
        if (s32 > lame_phi_bound((uint64_t)b32)) violations32++;

        uint64_t a64 = splitmix64_next();
        uint64_t b64 = splitmix64_next();
        if (a64 == 0ULL) a64 = 1ULL;
        if (b64 == 0ULL) b64 = 1ULL;
        if (a64 < b64) { uint64_t t = a64; a64 = b64; b64 = t; }

        int s64 = 0;
        euclid_gcd_steps_u64(a64, b64, &s64);
        sum64 += (uint64_t)s64;
        if (s64 > max64) max64 = s64;
        if (s64 > lame_phi_bound(b64)) violations64++;
    }

    /* Theoretical average (Knuth / Heilbronn): (12 * ln(2) / pi^2) * ln(N) + 1.47 */
    const double knuth_const = (12.0 * log(2.0)) / (3.14159265358979323846 * 3.14159265358979323846);
    double theo_avg_32 = knuth_const * (32.0 * log(2.0)) + 1.47;
    double theo_avg_64 = knuth_const * (64.0 * log(2.0)) + 1.47;

    printf("====================================================================================================\n");
    printf(" [4] RANDOM vs WORST-CASE (FIBONACCI) COMPARISON (%d random pairs per bit-width)\n", RANDOM_SAMPLES);
    printf("====================================================================================================\n");
    printf(" %-10s | %-12s | %-14s | %-12s | %-14s | %-10s\n",
           "Bit-Width", "Random Avg", "Knuth Theory", "Random Max", "Fib Worst-Case", "Violations");
    printf("------------+--------------+----------------+--------------+----------------+------------\n");
    printf(" %-10s | %12.3f | %14.3f | %12d | %14d | %10d\n",
           "32-bit", (double)sum32 / RANDOM_SAMPLES, theo_avg_32, max32, 45, violations32);
    printf(" %-10s | %12.3f | %14.3f | %12d | %14d | %10d\n",
           "64-bit", (double)sum64 / RANDOM_SAMPLES, theo_avg_64, max64, 91, violations64);
    printf("------------+--------------+----------------+--------------+----------------+------------\n\n");
}

int main(int argc, char *argv[]) {
    const char *csv_path = (argc > 1) ? argv[1] : "lame_verify.csv";
    FILE *csv = fopen(csv_path, "w");
    if (!csv) {
        fprintf(stderr, "Error: cannot open CSV output file '%s'\n", csv_path);
        return 1;
    }

    fprintf(csv, "bit_width,n,F_n_plus_1,F_n,gcd,actual_steps,decimal_digits,lame_5d_bound,phi_bound,bit_length,bit_bound,holds_5d,holds_phi,ratio_steps_to_5d\n");

    run_fibonacci_verification_32(csv);
    run_fibonacci_verification_64(csv);
    run_exhaustive_minimality_check();
    run_random_comparison();

    fclose(csv);
    printf("CSV exported successfully to: %s\n", csv_path);
    return 0;
}
