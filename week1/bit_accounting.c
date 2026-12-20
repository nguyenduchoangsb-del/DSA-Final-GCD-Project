/*
 * week1/bit_accounting.c
 *
 * Bit-Level Operation Accounting: Euclidean Algorithm vs Binary GCD (Stein's Algorithm)
 * - Counts and compares exact operation breakdowns:
 *     * Euclid     : modulo/division (%), comparisons (!= 0)
 *     * Binary GCD : right shifts (>> 1), left shifts (<<), subtractions (-),
 *                    comparisons (== 0, != 0, >), bitwise AND (& 1), swaps
 * - Benchmarks uninstrumented execution time (ns/call) on the exact same datasets.
 * - Evaluates 4 datasets:
 *     1) 32-bit Random    (10,000 pairs in [1, UINT32_MAX])
 *     2) 32-bit Fibonacci (45 consecutive pairs F_{n+1}, F_n; n = 2..46)
 *     3) 64-bit Random    (10,000 pairs in [1, UINT64_MAX])
 *     4) 64-bit Fibonacci (91 consecutive pairs F_{n+1}, F_n; n = 2..92)
 * - Exports:
 *     * bit_accounting_summary.csv (dataset-level summary metrics)
 *     * bit_accounting_detail.csv  (per-pair operation breakdown)
 *
 * Compile: gcc -O2 -Wall -o bit_accounting bit_accounting.c
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <time.h>
#endif

#define N_RANDOM 10000
#define DETAIL_RANDOM_LIMIT 200
#define TIMING_REPEATS_RANDOM 20
#define TIMING_REPEATS_FIB 5000

typedef struct {
    uint64_t mod_ops;
    uint64_t cmp_ops;
    uint64_t total_ops;
} EuclidOps;

typedef struct {
    uint64_t rshift_ops;  /* individual >> 1 operations */
    uint64_t lshift_ops;  /* final << shift operation (0 or 1) */
    uint64_t sub_ops;     /* b -= a operations */
    uint64_t cmp_ops;     /* == 0, != 0, a > b comparisons */
    uint64_t bitand_ops;  /* (x & 1) parity checks */
    uint64_t swap_ops;    /* swaps when a > b */
    uint64_t total_ops;   /* sum of all accounted operations */
} BinaryOps;

typedef struct {
    uint64_t a;
    uint64_t b;
} Pair64;

/* Deterministic 64-bit PRNG (SplitMix64) */
static uint64_t rng_state = 0x20260002B17ACC01ULL;

static uint64_t splitmix64_next(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double now_seconds(void) {
#ifdef _WIN32
    static LARGE_INTEGER freq;
    static int initialized = 0;
    if (!initialized) {
        QueryPerformanceFrequency(&freq);
        initialized = 1;
    }
    LARGE_INTEGER counter;
    QueryPerformanceCounter(&counter);
    return (double)counter.QuadPart / (double)freq.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#endif
}

/* ==================== UNINSTRUMENTED KERNELS (FOR TIMING) ==================== */

static uint32_t euclid_u32_fast(uint32_t a, uint32_t b) {
    while (b != 0U) {
        uint32_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static uint64_t euclid_u64_fast(uint64_t a, uint64_t b) {
    while (b != 0ULL) {
        uint64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static uint32_t binary_u32_fast(uint32_t a, uint32_t b) {
    if (a == 0U) return b;
    if (b == 0U) return a;
    int shift = 0;
    while ((a & 1U) == 0U && (b & 1U) == 0U) {
        a >>= 1;
        b >>= 1;
        shift++;
    }
    while ((a & 1U) == 0U) {
        a >>= 1;
    }
    while (b != 0U) {
        while ((b & 1U) == 0U) {
            b >>= 1;
        }
        if (a > b) {
            uint32_t tmp = a;
            a = b;
            b = tmp;
        }
        b -= a;
    }
    return a << shift;
}

static uint64_t binary_u64_fast(uint64_t a, uint64_t b) {
    if (a == 0ULL) return b;
    if (b == 0ULL) return a;
    int shift = 0;
    while ((a & 1ULL) == 0ULL && (b & 1ULL) == 0ULL) {
        a >>= 1;
        b >>= 1;
        shift++;
    }
    while ((a & 1ULL) == 0ULL) {
        a >>= 1;
    }
    while (b != 0ULL) {
        while ((b & 1ULL) == 0ULL) {
            b >>= 1;
        }
        if (a > b) {
            uint64_t tmp = a;
            a = b;
            b = tmp;
        }
        b -= a;
    }
    return a << shift;
}

/* ==================== INSTRUMENTED KERNELS (OPERATION ACCOUNTING) ==================== */

static uint32_t euclid_u32_counted(uint32_t a, uint32_t b, EuclidOps *ops) {
    memset(ops, 0, sizeof(*ops));
    while (1) {
        ops->cmp_ops++; /* check b != 0 */
        if (b == 0U) break;
        uint32_t r = a % b;
        ops->mod_ops++;
        a = b;
        b = r;
    }
    ops->total_ops = ops->mod_ops + ops->cmp_ops;
    return a;
}

static uint64_t euclid_u64_counted(uint64_t a, uint64_t b, EuclidOps *ops) {
    memset(ops, 0, sizeof(*ops));
    while (1) {
        ops->cmp_ops++; /* check b != 0 */
        if (b == 0ULL) break;
        uint64_t r = a % b;
        ops->mod_ops++;
        a = b;
        b = r;
    }
    ops->total_ops = ops->mod_ops + ops->cmp_ops;
    return a;
}

static uint32_t binary_u32_counted(uint32_t a, uint32_t b, BinaryOps *ops) {
    memset(ops, 0, sizeof(*ops));

    ops->cmp_ops++;
    if (a == 0U) {
        ops->total_ops = ops->cmp_ops;
        return b;
    }
    ops->cmp_ops++;
    if (b == 0U) {
        ops->total_ops = ops->cmp_ops;
        return a;
    }

    int shift = 0;
    /* Factor out common powers of 2 */
    while (1) {
        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((a & 1U) != 0U) break;

        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((b & 1U) != 0U) break;

        a >>= 1;
        b >>= 1;
        ops->rshift_ops += 2;
        shift++;
    }

    /* Make a odd */
    while (1) {
        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((a & 1U) != 0U) break;
        a >>= 1;
        ops->rshift_ops++;
    }

    /* Main Stein loop */
    while (1) {
        ops->cmp_ops++; /* b != 0 */
        if (b == 0U) break;

        while (1) {
            ops->bitand_ops++;
            ops->cmp_ops++;
            if ((b & 1U) != 0U) break;
            b >>= 1;
            ops->rshift_ops++;
        }

        ops->cmp_ops++; /* a > b */
        if (a > b) {
            uint32_t tmp = a;
            a = b;
            b = tmp;
            ops->swap_ops++;
        }

        b -= a;
        ops->sub_ops++;
    }

    if (shift > 0) {
        ops->lshift_ops = 1;
    }
    ops->total_ops = ops->rshift_ops + ops->lshift_ops + ops->sub_ops +
                     ops->cmp_ops + ops->bitand_ops + ops->swap_ops;
    return a << shift;
}

static uint64_t binary_u64_counted(uint64_t a, uint64_t b, BinaryOps *ops) {
    memset(ops, 0, sizeof(*ops));

    ops->cmp_ops++;
    if (a == 0ULL) {
        ops->total_ops = ops->cmp_ops;
        return b;
    }
    ops->cmp_ops++;
    if (b == 0ULL) {
        ops->total_ops = ops->cmp_ops;
        return a;
    }

    int shift = 0;
    while (1) {
        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((a & 1ULL) != 0ULL) break;

        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((b & 1ULL) != 0ULL) break;

        a >>= 1;
        b >>= 1;
        ops->rshift_ops += 2;
        shift++;
    }

    while (1) {
        ops->bitand_ops++;
        ops->cmp_ops++;
        if ((a & 1ULL) != 0ULL) break;
        a >>= 1;
        ops->rshift_ops++;
    }

    while (1) {
        ops->cmp_ops++; /* b != 0 */
        if (b == 0ULL) break;

        while (1) {
            ops->bitand_ops++;
            ops->cmp_ops++;
            if ((b & 1ULL) != 0ULL) break;
            b >>= 1;
            ops->rshift_ops++;
        }

        ops->cmp_ops++; /* a > b */
        if (a > b) {
            uint64_t tmp = a;
            a = b;
            b = tmp;
            ops->swap_ops++;
        }

        b -= a;
        ops->sub_ops++;
    }

    if (shift > 0) {
        ops->lshift_ops = 1;
    }
    ops->total_ops = ops->rshift_ops + ops->lshift_ops + ops->sub_ops +
                     ops->cmp_ops + ops->bitand_ops + ops->swap_ops;
    return a << shift;
}

/* ==================== DATASET EVALUATION ==================== */

static volatile uint64_t bench_sink = 0;

static void evaluate_dataset(
    const char *dataset_name,
    int bit_width,
    const Pair64 *pairs,
    size_t count,
    int is_fibonacci,
    int timing_repeats,
    FILE *csv_summary,
    FILE *csv_detail
) {
    uint64_t sum_e_mod = 0, max_e_mod = 0;
    uint64_t sum_e_cmp = 0;
    uint64_t sum_e_tot = 0;

    uint64_t sum_b_rshift = 0, max_b_rshift = 0;
    uint64_t sum_b_lshift = 0;
    uint64_t sum_b_sub = 0, max_b_sub = 0;
    uint64_t sum_b_cmp = 0;
    uint64_t sum_b_and = 0;
    uint64_t sum_b_swap = 0;
    uint64_t sum_b_tot = 0, max_b_tot = 0;

    size_t mismatches = 0;

    for (size_t i = 0; i < count; i++) {
        EuclidOps eops;
        BinaryOps bops;
        uint64_t g_e, g_b;

        if (bit_width == 32) {
            uint32_t a32 = (uint32_t)pairs[i].a;
            uint32_t b32 = (uint32_t)pairs[i].b;
            g_e = (uint64_t)euclid_u32_counted(a32, b32, &eops);
            g_b = (uint64_t)binary_u32_counted(a32, b32, &bops);
        } else {
            g_e = euclid_u64_counted(pairs[i].a, pairs[i].b, &eops);
            g_b = binary_u64_counted(pairs[i].a, pairs[i].b, &bops);
        }

        if (g_e != g_b) mismatches++;

        sum_e_mod += eops.mod_ops;
        if (eops.mod_ops > max_e_mod) max_e_mod = eops.mod_ops;
        sum_e_cmp += eops.cmp_ops;
        sum_e_tot += eops.total_ops;

        sum_b_rshift += bops.rshift_ops;
        if (bops.rshift_ops > max_b_rshift) max_b_rshift = bops.rshift_ops;
        sum_b_lshift += bops.lshift_ops;
        sum_b_sub += bops.sub_ops;
        if (bops.sub_ops > max_b_sub) max_b_sub = bops.sub_ops;
        sum_b_cmp += bops.cmp_ops;
        sum_b_and += bops.bitand_ops;
        sum_b_swap += bops.swap_ops;
        sum_b_tot += bops.total_ops;
        if (bops.total_ops > max_b_tot) max_b_tot = bops.total_ops;

        if (is_fibonacci || i < DETAIL_RANDOM_LIMIT) {
            fprintf(csv_detail,
                    "%s,%d,%zu,%" PRIu64 ",%" PRIu64 ",%" PRIu64 ","
                    "%" PRIu64 ",%" PRIu64 ",%" PRIu64 ","
                    "%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",
                    dataset_name, bit_width, i + 1, pairs[i].a, pairs[i].b, g_e,
                    eops.mod_ops, eops.cmp_ops, eops.total_ops,
                    bops.rshift_ops, bops.lshift_ops, bops.sub_ops,
                    bops.cmp_ops, bops.bitand_ops, bops.swap_ops, bops.total_ops);
        }
    }

    /* Timing benchmark (uninstrumented kernels) */
    uint64_t acc_e = 0, acc_b = 0;
    double t0 = now_seconds();
    if (bit_width == 32) {
        for (int r = 0; r < timing_repeats; r++) {
            for (size_t i = 0; i < count; i++) {
                acc_e += euclid_u32_fast((uint32_t)pairs[i].a, (uint32_t)pairs[i].b);
            }
        }
    } else {
        for (int r = 0; r < timing_repeats; r++) {
            for (size_t i = 0; i < count; i++) {
                acc_e += euclid_u64_fast(pairs[i].a, pairs[i].b);
            }
        }
    }
    double t1 = now_seconds();
    if (bit_width == 32) {
        for (int r = 0; r < timing_repeats; r++) {
            for (size_t i = 0; i < count; i++) {
                acc_b += binary_u32_fast((uint32_t)pairs[i].a, (uint32_t)pairs[i].b);
            }
        }
    } else {
        for (int r = 0; r < timing_repeats; r++) {
            for (size_t i = 0; i < count; i++) {
                acc_b += binary_u64_fast(pairs[i].a, pairs[i].b);
            }
        }
    }
    double t2 = now_seconds();
    bench_sink ^= (acc_e ^ acc_b);

    double total_calls = (double)count * (double)timing_repeats;
    double euclid_ns = ((t1 - t0) * 1e9) / total_calls;
    double binary_ns = ((t2 - t1) * 1e9) / total_calls;

    double avg_e_mod = (double)sum_e_mod / (double)count;
    double avg_e_cmp = (double)sum_e_cmp / (double)count;
    double avg_e_tot = (double)sum_e_tot / (double)count;

    double avg_b_rshift = (double)sum_b_rshift / (double)count;
    double avg_b_lshift = (double)sum_b_lshift / (double)count;
    double avg_b_sub = (double)sum_b_sub / (double)count;
    double avg_b_cmp = (double)sum_b_cmp / (double)count;
    double avg_b_and = (double)sum_b_and / (double)count;
    double avg_b_swap = (double)sum_b_swap / (double)count;
    double avg_b_tot = (double)sum_b_tot / (double)count;

    double ops_ratio = (avg_e_mod > 0.0) ? (avg_b_tot / avg_e_mod) : 0.0;
    double rshift_plus_sub_per_mod = (avg_e_mod > 0.0) ? ((avg_b_rshift + avg_b_sub) / avg_e_mod) : 0.0;
    double time_ratio_e_over_b = (binary_ns > 0.0) ? (euclid_ns / binary_ns) : 0.0;

    printf(" %-16s | %6zu | %7.2f | %7.2f | %8.2f | %7.2f | %7.2f | %7.2f | %7.2f | %8.2f | %6.1f | %6.1f | %s\n",
           dataset_name, count,
           avg_e_mod, avg_e_cmp,
           avg_b_rshift, avg_b_sub, avg_b_cmp, avg_b_and, avg_b_swap, avg_b_tot,
           euclid_ns, binary_ns,
           (mismatches == 0) ? "OK" : "ERR");

    fprintf(csv_summary,
            "%s,%d,%zu,%" PRIu64 ","
            "%.4f,%" PRIu64 ",%.4f,%.4f,"
            "%.4f,%" PRIu64 ",%.4f,%.4f,%" PRIu64 ",%.4f,%.4f,%.4f,%.4f,%" PRIu64 ","
            "%.4f,%.4f,%.4f,%.4f,%.4f\n",
            dataset_name, bit_width, count, (uint64_t)mismatches,
            avg_e_mod, max_e_mod, avg_e_cmp, avg_e_tot,
            avg_b_rshift, max_b_rshift, avg_b_lshift, avg_b_sub, max_b_sub,
            avg_b_cmp, avg_b_and, avg_b_swap, avg_b_tot, max_b_tot,
            rshift_plus_sub_per_mod, ops_ratio, euclid_ns, binary_ns, time_ratio_e_over_b);
}

static size_t generate_fib_u32(Pair64 *out, size_t max_len) {
    uint32_t f_prev = 1U, f_curr = 1U;
    size_t idx = 0;
    while (f_curr <= UINT32_MAX - f_prev && idx < max_len) {
        uint32_t f_next = f_curr + f_prev;
        out[idx].a = (uint64_t)f_next;
        out[idx].b = (uint64_t)f_curr;
        idx++;
        f_prev = f_curr;
        f_curr = f_next;
    }
    return idx;
}

static size_t generate_fib_u64(Pair64 *out, size_t max_len) {
    uint64_t f_prev = 1ULL, f_curr = 1ULL;
    size_t idx = 0;
    while (f_curr <= UINT64_MAX - f_prev && idx < max_len) {
        uint64_t f_next = f_curr + f_prev;
        out[idx].a = f_next;
        out[idx].b = f_curr;
        idx++;
        f_prev = f_curr;
        f_curr = f_next;
    }
    return idx;
}

int main(int argc, char *argv[]) {
    const char *summary_path = (argc > 1) ? argv[1] : "bit_accounting_summary.csv";
    const char *detail_path  = (argc > 2) ? argv[2] : "bit_accounting_detail.csv";

    FILE *csv_summary = fopen(summary_path, "w");
    FILE *csv_detail  = fopen(detail_path, "w");
    if (!csv_summary || !csv_detail) {
        fprintf(stderr, "Error: cannot open CSV output files.\n");
        if (csv_summary) fclose(csv_summary);
        if (csv_detail) fclose(csv_detail);
        return 1;
    }

    fprintf(csv_summary,
            "dataset,bit_width,pairs,mismatches,"
            "euclid_avg_mod,euclid_max_mod,euclid_avg_cmp,euclid_avg_total,"
            "binary_avg_rshift,binary_max_rshift,binary_avg_lshift,binary_avg_sub,binary_max_sub,"
            "binary_avg_cmp,binary_avg_bitand,binary_avg_swap,binary_avg_total,binary_max_total,"
            "ratio_rshift_sub_per_mod,ratio_binary_total_per_mod,"
            "euclid_avg_ns,binary_avg_ns,time_ratio_euclid_over_binary\n");

    fprintf(csv_detail,
            "dataset,bit_width,index,a,b,gcd,"
            "euclid_mod,euclid_cmp,euclid_total,"
            "binary_rshift,binary_lshift,binary_sub,binary_cmp,binary_bitand,binary_swap,binary_total\n");

    Pair64 *rand32 = (Pair64 *)malloc(N_RANDOM * sizeof(Pair64));
    Pair64 *rand64 = (Pair64 *)malloc(N_RANDOM * sizeof(Pair64));
    Pair64 fib32[64];
    Pair64 fib64[128];

    if (!rand32 || !rand64) {
        fprintf(stderr, "Error: memory allocation failed.\n");
        free(rand32);
        free(rand64);
        fclose(csv_summary);
        fclose(csv_detail);
        return 1;
    }

    for (size_t i = 0; i < N_RANDOM; i++) {
        uint32_t a32 = (uint32_t)(splitmix64_next() & 0xFFFFFFFFULL);
        uint32_t b32 = (uint32_t)(splitmix64_next() & 0xFFFFFFFFULL);
        rand32[i].a = (a32 == 0U) ? 1ULL : (uint64_t)a32;
        rand32[i].b = (b32 == 0U) ? 1ULL : (uint64_t)b32;

        uint64_t a64 = splitmix64_next();
        uint64_t b64 = splitmix64_next();
        rand64[i].a = (a64 == 0ULL) ? 1ULL : a64;
        rand64[i].b = (b64 == 0ULL) ? 1ULL : b64;
    }

    size_t n_fib32 = generate_fib_u32(fib32, 64);
    size_t n_fib64 = generate_fib_u64(fib64, 128);

    printf("========================================================================================================================================\n");
    printf(" BIT-LEVEL OPERATION ACCOUNTING: EUCLIDEAN ALGORITHM vs BINARY GCD (STEIN'S ALGORITHM)\n");
    printf("========================================================================================================================================\n");
    printf(" %-16s | %-6s | %-7s | %-7s | %-8s | %-7s | %-7s | %-7s | %-7s | %-8s | %-6s | %-6s | %s\n",
           "Dataset", "Pairs",
           "Euc(%)", "EucCmp",
           "Bin(>>)", "Bin(-)", "BinCmp", "Bin(&1)", "BinSwp", "BinTot",
           "Euc ns", "Bin ns", "Chk");
    printf("------------------+--------+---------+---------+----------+---------+---------+---------+---------+----------+--------+--------+-----\n");

    evaluate_dataset("Random_32bit",    32, rand32, N_RANDOM, 0, TIMING_REPEATS_RANDOM, csv_summary, csv_detail);
    evaluate_dataset("Fibonacci_32bit", 32, fib32,  n_fib32,  1, TIMING_REPEATS_FIB,    csv_summary, csv_detail);
    evaluate_dataset("Random_64bit",    64, rand64, N_RANDOM, 0, TIMING_REPEATS_RANDOM, csv_summary, csv_detail);
    evaluate_dataset("Fibonacci_64bit", 64, fib64,  n_fib64,  1, TIMING_REPEATS_FIB,    csv_summary, csv_detail);

    printf("------------------+--------+---------+---------+----------+---------+---------+---------+---------+----------+--------+--------+-----\n");
    printf(" Notes:\n");
    printf("   - Euc(%%)  : Average number of integer modulo/division operations (%%).\n");
    printf("   - Bin(>>) : Average number of individual 1-bit right shifts (>> 1).\n");
    printf("   - Bin(-)  : Average number of subtractions (b -= a).\n");
    printf("   - BinCmp  : Average number of comparisons (== 0, != 0, a > b).\n");
    printf("   - Bin(&1) : Average number of bit-parity checks (& 1).\n");
    printf("   - BinSwp  : Average number of swaps when a > b.\n");
    printf("   - Euc/Bin ns : Average wall-clock time per GCD call (uninstrumented -O2 kernels).\n\n");

    /* Highlight peak 32-bit and 64-bit Fibonacci cases */
    EuclidOps e32, e64;
    BinaryOps b32, b64;
    euclid_u32_counted((uint32_t)fib32[n_fib32 - 1].a, (uint32_t)fib32[n_fib32 - 1].b, &e32);
    binary_u32_counted((uint32_t)fib32[n_fib32 - 1].a, (uint32_t)fib32[n_fib32 - 1].b, &b32);
    euclid_u64_counted(fib64[n_fib64 - 1].a, fib64[n_fib64 - 1].b, &e64);
    binary_u64_counted(fib64[n_fib64 - 1].a, fib64[n_fib64 - 1].b, &b64);

    printf(" Peak Worst-Case Fibonacci Pair Breakdown:\n");
    printf("   32-bit (F_47, F_46) = (%" PRIu64 ", %" PRIu64 "):\n", fib32[n_fib32 - 1].a, fib32[n_fib32 - 1].b);
    printf("     Euclid     : mod(%%) = %" PRIu64 ", cmp = %" PRIu64 ", total = %" PRIu64 "\n",
           e32.mod_ops, e32.cmp_ops, e32.total_ops);
    printf("     Binary GCD : rshift(>>) = %" PRIu64 ", sub(-) = %" PRIu64 ", cmp = %" PRIu64 ", bitand(&1) = %" PRIu64 ", swap = %" PRIu64 ", total = %" PRIu64 "\n",
           b32.rshift_ops, b32.sub_ops, b32.cmp_ops, b32.bitand_ops, b32.swap_ops, b32.total_ops);
    printf("   64-bit (F_93, F_92) = (%" PRIu64 ", %" PRIu64 "):\n", fib64[n_fib64 - 1].a, fib64[n_fib64 - 1].b);
    printf("     Euclid     : mod(%%) = %" PRIu64 ", cmp = %" PRIu64 ", total = %" PRIu64 "\n",
           e64.mod_ops, e64.cmp_ops, e64.total_ops);
    printf("     Binary GCD : rshift(>>) = %" PRIu64 ", sub(-) = %" PRIu64 ", cmp = %" PRIu64 ", bitand(&1) = %" PRIu64 ", swap = %" PRIu64 ", total = %" PRIu64 "\n\n",
           b64.rshift_ops, b64.sub_ops, b64.cmp_ops, b64.bitand_ops, b64.swap_ops, b64.total_ops);

    free(rand32);
    free(rand64);
    fclose(csv_summary);
    fclose(csv_detail);

    printf("CSV exported successfully to:\n  - %s\n  - %s\n", summary_path, detail_path);
    return 0;
}
