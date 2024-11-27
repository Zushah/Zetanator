/*
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#ifndef _DEFAULT_SOURCE
#define _DEFAULT_SOURCE
#endif
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <signal.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if !defined(_WIN32)
#include <pthread.h>
#include <unistd.h>
#endif

#define PI 3.141592653589793238462643383279502884
#define TWO_PI (2.0 * PI)
#define ROOT_TOL 2.0e-8
#ifndef ROOT_BATCH_CAPACITY
#define ROOT_BATCH_CAPACITY 32768
#endif
#ifndef GRAM_BATCH_CAPACITY
#define GRAM_BATCH_CAPACITY 131072
#endif
#ifndef ROOT_WORK_CHUNK
#define ROOT_WORK_CHUNK 64
#endif
#ifndef MAX_WORKERS
#define MAX_WORKERS 32
#endif
#define BRACKET_REFINEMENT_PASSES 10
#define DEEP_BRACKET_REFINEMENT_PASSES 40
#ifndef DEEP_BRACKET_MIN_CELL
#define DEEP_BRACKET_MIN_CELL 1.0e-6
#endif
#ifndef ACCURATE_POOL_PIECES
#define ACCURATE_POOL_PIECES 64
#endif
#ifndef WORKER_ACCURATE_PIECES
#define WORKER_ACCURATE_PIECES 256
#endif
#ifndef MAX_GRAM_BLOCK_SPAN
#define MAX_GRAM_BLOCK_SPAN 256
#endif
#ifndef GRAM_LOOKBACK_BLOCKS
#define GRAM_LOOKBACK_BLOCKS 4
#endif
#define GRAM_BOUNDARY_SLOTS 8
#if GRAM_LOOKBACK_BLOCKS < 1 || GRAM_LOOKBACK_BLOCKS >= GRAM_BOUNDARY_SLOTS
#error "GRAM_LOOKBACK_BLOCKS must be from 1 to GRAM_BOUNDARY_SLOTS - 1"
#endif
#ifndef GRAM_LOOKAHEAD
#define GRAM_LOOKAHEAD 16
#endif
#if GRAM_LOOKAHEAD < 1
#error "GRAM_LOOKAHEAD must be at least 1"
#endif
#define ROSSER_TABLE_LIMIT INT64_C(500000000)
#ifndef FAST_COS_LIMIT
#define FAST_COS_LIMIT 1.0e300
#endif
#ifndef PRECISE_PHASE_HEIGHT
#define PRECISE_PHASE_HEIGHT 0.0
#endif
#ifndef PRECISE_ROUNDING_GUARD
#define PRECISE_ROUNDING_GUARD 0.015625
#endif
#ifndef EXTENDED_PHASE_HEIGHT
#define EXTENDED_PHASE_HEIGHT 1.0e8
#endif
#ifndef GRAM_SIGN_GUARD
#define GRAM_SIGN_GUARD 1.0e-4
#endif
#ifndef ACCURATE_SIGN_GUARD
#define ACCURATE_SIGN_GUARD 1.0e-2
#endif
#ifndef SLOPE_PHASE_HEIGHT
#define SLOPE_PHASE_HEIGHT 4.0e7
#endif

typedef struct {
    double lo;
    double hi;
    double zlo;
    double zhi;
    int accurate;
    int accurate_values;
} Bracket;

typedef struct {
    Bracket *brackets;
    double *roots;
    size_t count;
    size_t allocated;
} RootBatch;

typedef struct {
    RootBatch batches[2];
    size_t active;
    size_t capacity;
    uint64_t submitted;
    uint64_t emitted;
    uint64_t next_root_index;
    uint64_t first_output_index;
    uint64_t last_output_index;
    uint64_t released;
    uint64_t dispatch_at;
    double check_height;
    uint64_t below_check;
#if !defined(_WIN32)
    size_t running;
    int has_running;
#endif
} RootPipeline;

typedef struct {
    double point;
    double value;
    int64_t index;
} GramSample;

static void die(const char *message);

static double *log_terms;
static double *log_term_tails;
static double *inv_sqrt_terms;
static double *accurate_log_tails;
static size_t terms_length;
static size_t accurate_log_tails_length;
static int terms_locked;
#if !defined(_WIN32)
static size_t logical_processors = 1;
static size_t pool_worker_limit = MAX_WORKERS;

typedef void (*PoolFunction)(void *, size_t, size_t);

typedef struct {
    pthread_t threads[MAX_WORKERS];
    pthread_mutex_t mutex;
    pthread_cond_t work_ready;
    pthread_cond_t work_done;
    size_t count;
    size_t active;
    size_t next;
    size_t end;
    size_t chunk;
    unsigned generation;
    int initialized;
    int stopping;
    PoolFunction function;
    void *context;
} WorkerPool;

static WorkerPool worker_pool;

static void *worker_pool_main(void *unused) {
    (void)unused;
    unsigned observed_generation = 0;
    pthread_mutex_lock(&worker_pool.mutex);
    for (;;) {
        while (!worker_pool.stopping && observed_generation == worker_pool.generation) {
            pthread_cond_wait(&worker_pool.work_ready, &worker_pool.mutex);
        }
        if (worker_pool.stopping) {
            pthread_mutex_unlock(&worker_pool.mutex);
            return NULL;
        }
        observed_generation = worker_pool.generation;
        PoolFunction function = worker_pool.function;
        void *context = worker_pool.context;
        const size_t end = worker_pool.end;
        const size_t chunk = worker_pool.chunk;
        pthread_mutex_unlock(&worker_pool.mutex);
        for (;;) {
            const size_t begin = __atomic_fetch_add(&worker_pool.next, chunk, __ATOMIC_RELAXED);
            if (begin >= end) {
                break;
            }
            const size_t finish = begin + chunk < end ? begin + chunk : end;
            function(context, begin, finish);
        }

        pthread_mutex_lock(&worker_pool.mutex);
        if (--worker_pool.active == 0) {
            pthread_cond_signal(&worker_pool.work_done);
        }
    }
}

static void initialize_worker_pool(void) {
    if (worker_pool.initialized) {
        return;
    }
    if (pthread_mutex_init(&worker_pool.mutex, NULL) != 0 || pthread_cond_init(&worker_pool.work_ready, NULL) != 0 || pthread_cond_init(&worker_pool.work_done, NULL) != 0) {
        die("could not initialize the worker pool");
    }
    worker_pool.initialized = 1;
    size_t wanted = logical_processors;
    if (wanted > pool_worker_limit) {
        wanted = pool_worker_limit;
    }
    if (wanted > MAX_WORKERS) {
        wanted = MAX_WORKERS;
    }
    for (size_t n = 0; n < wanted; ++n) {
        if (pthread_create(&worker_pool.threads[worker_pool.count], NULL, worker_pool_main, NULL) != 0) {
            break;
        }
        ++worker_pool.count;
    }
    if (worker_pool.count == 0) {
        die("could not start the worker pool");
    }
}

static void wait_worker_pool(void) {
    pthread_mutex_lock(&worker_pool.mutex);
    while (worker_pool.active != 0) {
        pthread_cond_wait(&worker_pool.work_done, &worker_pool.mutex);
    }
    pthread_mutex_unlock(&worker_pool.mutex);
}

static void start_worker_pool(PoolFunction function, void *context, size_t count, size_t chunk) {
    initialize_worker_pool();
    wait_worker_pool();
    pthread_mutex_lock(&worker_pool.mutex);
    worker_pool.function = function;
    worker_pool.context = context;
    worker_pool.next = 0;
    worker_pool.end = count;
    worker_pool.chunk = chunk;
    worker_pool.active = worker_pool.count;
    ++worker_pool.generation;
    pthread_cond_broadcast(&worker_pool.work_ready);
    pthread_mutex_unlock(&worker_pool.mutex);
}

static void destroy_worker_pool(void) {
    if (!worker_pool.initialized) {
        return;
    }
    wait_worker_pool();
    pthread_mutex_lock(&worker_pool.mutex);
    worker_pool.stopping = 1;
    pthread_cond_broadcast(&worker_pool.work_ready);
    pthread_mutex_unlock(&worker_pool.mutex);
    for (size_t n = 0; n < worker_pool.count; ++n) {
        pthread_join(worker_pool.threads[n], NULL);
    }
    pthread_cond_destroy(&worker_pool.work_done);
    pthread_cond_destroy(&worker_pool.work_ready);
    pthread_mutex_destroy(&worker_pool.mutex);
}
#endif

static char output_buffer[1 << 20];
static size_t output_length;

static const double correction_coefficients[9][12] = {
    {
        6.4266728623976838e-1,  2.7197299999785507e-1,
        1.0738605819340284e-2, -1.3743815296336614e-3,
       -1.2468221880320677e-4, -5.7645997067830480e-7,
        2.7280674295804522e-7,  8.0779530595004706e-9,
       -2.0884608068869654e-10,-1.3115561854739527e-11,
       -1.4207987228087185e-14, 1.0271701357931162e-14
    },
    {
        1.0697913921003001e-2,  1.7170651243377884e-2,
        2.7932111497884711e-3, -3.6375653719275042e-5,
       -2.7108955231150887e-5, -1.0483749866752773e-6,
        5.8864671665275718e-8,  4.3229672685027791e-9,
       -1.1369591588273712e-11,-6.6998339103553275e-12,
       -1.0079997652808475e-13, 5.1524880092221163e-15
    },
    {
        3.1461158539889123e-3, -2.3087838845307501e-3,
        5.7698207666898440e-5,  3.5238862023665901e-4,
        2.5246667458684434e-5, -3.4428211971931359e-6,
       -3.5350745566224589e-7,  3.7308301837926254e-9,
        1.2776951864116635e-9,  2.1874616204147058e-11,
       -1.9141410964610370e-12,-6.5628831021685227e-14
    },
    {
        7.1232562212038732e-5,  2.3234305298164808e-4,
       -1.2929912045472475e-4,  1.8074496413671439e-5,
        6.5261851872204395e-6, -1.1696365378521986e-7,
       -7.3494761265181259e-8, -1.7750910077907071e-9,
        2.5555529613265251e-10, 1.1376636600537299e-11,
       -3.3498638985302769e-13,-2.5537379354163892e-14
    },
    {
        1.6765745246696860e-4, -2.2728768943416726e-4,
        6.4773871884456960e-5, -8.4922005001254091e-6,
       -2.6161407245219077e-6,  8.3367649687332145e-7,
        6.3247040375448326e-8, -1.0059949403001072e-8,
       -7.8226772041303331e-10, 3.1676582853498603e-11,
        3.5006944702052895e-12,-1.4314814511443750e-14
    },
    {
        8.8288452348089015e-5, -1.5628684969328387e-5,
       -1.8342447697160084e-7,  2.1097267874937542e-6,
       -6.6570161740963875e-7,  2.7714741205068430e-8,
        1.8111249375764875e-8, -5.7658908117159773e-10,
       -1.8675033426083152e-10,-1.1051608917093022e-13,
        7.8706433680568237e-13, 1.4458350995655121e-14
    },
    {
        1.2189742141068971e-5, -1.3829760140503787e-5,
        5.1109673049982600e-6, -2.0458136450386076e-6,
        4.9381366448320118e-7, -3.6187528349622814e-8,
       -1.2876905098079861e-8,  2.5744121111448662e-9,
        1.3641457070791684e-10,-3.0324395740843821e-11,
       -1.3216671239902537e-12, 1.3031652130009345e-13
    },
    {
        1.2768657797438219e-5, -3.8629338346415994e-6,
        1.3693830936467879e-6, -2.7647041682793492e-7,
        1.0283436823345210e-8,  1.1755066568169088e-8,
       -3.0550489158469951e-9,  1.1430441899346973e-10,
        5.1308186753601974e-11,-2.8355099102514512e-12,
       -4.2666541616499321e-13, 1.2763573008514362e-14
    },
    {
        1.2285585088091079e-6, -1.1940986396077243e-6,
       -6.0999996539195175e-8, -8.8440639138859542e-9,
        3.1698163171944020e-8, -1.4200472095883398e-8,
        3.1614105915471479e-9, -2.4436315262116083e-10,
       -4.3226312365634377e-11, 9.0176819077394959e-12,
        1.4698907920008919e-13,-8.7033053824710237e-14
    }
};

static void die(const char *message) {
    fprintf(stderr, "zetanate: %s\n", message);
    free(accurate_log_tails);
    free(inv_sqrt_terms);
    free(log_term_tails);
    free(log_terms);
    exit(EXIT_FAILURE);
}

static void flush_output(void) {
    if (output_length != 0
        && fwrite(output_buffer, 1, output_length, stdout) != output_length) {
        die("could not write the zero list");
    }
    output_length = 0;
}

static char *write_unsigned(char *destination, uint64_t value) {
    char reverse[20];
    size_t length = 0;
    do {
        reverse[length++] = (char)('0' + value % 10);
        value /= 10;
    } while (value != 0);
    while (length != 0) {
        *destination++ = reverse[--length];
    }
    return destination;
}

static void split_height(double root, uint64_t *whole, uint32_t *fraction) {
    *whole = (uint64_t)root;
    *fraction = (uint32_t)((root - (double)*whole) * 1.0e6 + 0.5);
    if (*fraction == 1000000U) {
        ++*whole;
        *fraction = 0;
    }
}

static void print_root(uint64_t index, double root) {
    char line[64];
    char *end = write_unsigned(line, index);
    *end++ = '\t';
    uint64_t whole;
    uint32_t fraction;
    split_height(root, &whole, &fraction);
    end = write_unsigned(end, whole);
    *end++ = '.';
    uint32_t divisor = 100000U;
    while (divisor != 0) {
        *end++ = (char)('0' + fraction / divisor);
        fraction %= divisor;
        divisor /= 10;
    }
    *end++ = '\n';
    const size_t length = (size_t)(end - line);
    if (output_length + length > sizeof(output_buffer)) {
        flush_output();
    }
    memcpy(output_buffer + output_length, line, length);
    output_length += length;
}

static void ensure_terms(size_t needed) {
    if (needed <= terms_length) {
        return;
    }
    if (terms_locked) {
        die("requested height exceeded its working estimate");
    }
    size_t new_length = terms_length ? terms_length : 16;
    while (new_length < needed) {
        if (new_length > SIZE_MAX / 2) {
            die("requested height is too large for this computer");
        }
        new_length *= 2;
    }
    const size_t bytes = new_length * sizeof(*log_terms);
#if defined(_WIN32)
    double *new_logs = malloc(bytes);
#else
    double *new_logs = aligned_alloc(64, bytes);
#endif
    if (!new_logs) {
        die("not enough memory");
    }
#if defined(_WIN32)
    double *new_weights = malloc(bytes);
#else
    double *new_weights = aligned_alloc(64, bytes);
#endif
    if (!new_weights) {
        free(new_logs);
        die("not enough memory");
    }
#if defined(_WIN32)
    double *new_log_tails = malloc(bytes);
#else
    double *new_log_tails = aligned_alloc(64, bytes);
#endif
    if (!new_log_tails) {
        free(new_weights);
        free(new_logs);
        die("not enough memory");
    }
    if (terms_length != 0) {
        memcpy(new_logs, log_terms, terms_length * sizeof(*new_logs));
        memcpy(new_log_tails, log_term_tails, terms_length * sizeof(*new_log_tails));
        memcpy(new_weights, inv_sqrt_terms, terms_length * sizeof(*new_weights));
    }
    free(log_terms);
    free(log_term_tails);
    free(inv_sqrt_terms);
    log_terms = new_logs;
    log_term_tails = new_log_tails;
    inv_sqrt_terms = new_weights;
    for (size_t n = terms_length; n < new_length; ++n) {
        const double value = (double)(n + 1);
        const long double extended_log = logl((long double)(n + 1));
        log_terms[n] = (double)extended_log;
        log_term_tails[n] = (double)(extended_log - (long double)log_terms[n]);
        inv_sqrt_terms[n] = 1.0 / sqrt(value);
    }
    terms_length = new_length;
}

static double fast_cos(double x) {
    const double multiple = nearbyint(x * 0.15915494309189533577);
    double reduced = fma(-multiple, 6.283185307179586232, x);
    reduced = fma(-multiple, 2.4492935982947064e-16, reduced);
    const double absolute = fabs(reduced);
    const double sign = copysign(1.0, 1.570796326794896558 - absolute);
    reduced = fmin(absolute, 3.141592653589793116 - absolute);
    const double squared = reduced * reduced;
    double polynomial = 1.0 / 20922789888000.0;
    polynomial = -1.0 / 87178291200.0 + squared * polynomial;
    polynomial = 1.0 / 479001600.0 + squared * polynomial;
    polynomial = -1.0 / 3628800.0 + squared * polynomial;
    polynomial = 1.0 / 40320.0 + squared * polynomial;
    polynomial = -1.0 / 720.0 + squared * polynomial;
    polynomial = 1.0 / 24.0 + squared * polynomial;
    polynomial = -0.5 + squared * polynomial;
    return sign * (1.0 + squared * polynomial);
}

static inline double fast_cos_split(double high, double low) {
    const double multiple = nearbyint(high * 0.15915494309189533577);
    double reduced = fma(-multiple, 6.283185307179586232, high);
    reduced = fma(-multiple, 2.4492935982947064e-16, reduced);
    reduced += low;
    const double absolute = fabs(reduced);
    const double sign = copysign(1.0, 1.570796326794896558 - absolute);
    reduced = fmin(absolute, 3.141592653589793116 - absolute);
    const double squared = reduced * reduced;
    double polynomial = 1.0 / 20922789888000.0;
    polynomial = -1.0 / 87178291200.0 + squared * polynomial;
    polynomial = 1.0 / 479001600.0 + squared * polynomial;
    polynomial = -1.0 / 3628800.0 + squared * polynomial;
    polynomial = 1.0 / 40320.0 + squared * polynomial;
    polynomial = -1.0 / 720.0 + squared * polynomial;
    polynomial = 1.0 / 24.0 + squared * polynomial;
    polynomial = -0.5 + squared * polynomial;
    return sign * (1.0 + squared * polynomial);
}

static double theta(double t) {
    const double inverse = 1.0 / t;
    const double inverse2 = inverse * inverse;
    double tail = 1414477.0 / 267386880.0;
    tail = 511.0 / 1216512.0 + inverse2 * tail;
    tail = 127.0 / 430080.0 + inverse2 * tail;
    tail = 31.0 / 80640.0 + inverse2 * tail;
    tail = 7.0 / 5760.0 + inverse2 * tail;
    tail = 1.0 / 48.0 + inverse2 * tail;
    return 0.5 * t * log(t / TWO_PI) - 0.5 * t - PI / 8.0 + inverse * tail;
}

static void theta_split(double t, double *high, double *low) {
    const long double extended_t = (long double)t;
    const long double inverse = 1.0L / extended_t;
    const long double inverse2 = inverse * inverse;
    long double tail = 1414477.0L / 267386880.0L;
    tail = 511.0L / 1216512.0L + inverse2 * tail;
    tail = 127.0L / 430080.0L + inverse2 * tail;
    tail = 31.0L / 80640.0L + inverse2 * tail;
    tail = 7.0L / 5760.0L + inverse2 * tail;
    tail = 1.0L / 48.0L + inverse2 * tail;
    const long double extended_pi = acosl(-1.0L);
    const long double value = 0.5L * extended_t * logl(extended_t / (2.0L * extended_pi)) - 0.5L * extended_t - extended_pi / 8.0L + inverse * tail;
    *high = (double)value;
    *low = (double)(value - (long double)*high);
}

static double theta_and_derivative(double t, double *derivative) {
    const double inverse = 1.0 / t;
    const double inverse2 = 1.0 / (t * t);
    const double log_ratio = log(t / TWO_PI);
    double tail = 1414477.0 / 267386880.0;
    tail = 511.0 / 1216512.0 + inverse2 * tail;
    tail = 127.0 / 430080.0 + inverse2 * tail;
    tail = 31.0 / 80640.0 + inverse2 * tail;
    tail = 7.0 / 5760.0 + inverse2 * tail;
    tail = 1.0 / 48.0 + inverse2 * tail;
    *derivative = 0.5 * log_ratio - inverse2 / 48.0 - 21.0 * inverse2 * inverse2 / 5760.0;
    return 0.5 * t * log_ratio - 0.5 * t - PI / 8.0 + inverse * tail;
}

static double correction(double fractional_part, double tau) {
    const double x = 2.0 * fractional_part - 1.0;
    double chebyshev[24];
    chebyshev[0] = 1.0;
    chebyshev[1] = x;
    for (size_t n = 2; n < 24; ++n) {
        chebyshev[n] = 2.0 * x * chebyshev[n - 1] - chebyshev[n - 2];
    }
    double scale = 1.0;
    const double inverse_sqrt_tau = 1.0 / sqrt(tau);
    const size_t rows = tau > 10000.0 ? 4 : (tau > 256.0 ? 6 : 9);
    double sum = 0.0;
    for (size_t row = 0; row < rows; ++row) {
        double coefficient = 0.0;
        const size_t parity = row & 1U;
        for (size_t column = 0; column < 12; ++column) {
            coefficient += correction_coefficients[row][column] * chebyshev[2 * column + parity];
        }
        sum += scale * coefficient;
        scale *= inverse_sqrt_tau;
    }
    return sum;
}

static double hardy_z_with_angle(double t, double angle) {
    const double tau = t / TWO_PI;
    const double alpha = sqrt(tau);
    const size_t count = (size_t)alpha;
    ensure_terms(count);
    double sum = 0.0;
    if (t < FAST_COS_LIMIT) {
        for (size_t n = 0; n < count; ++n) {
            sum += fast_cos(angle - t * log_terms[n]) * inv_sqrt_terms[n];
        }
    } else {
        for (size_t n = 0; n < count; ++n) {
            sum += cos(angle - t * log_terms[n]) * inv_sqrt_terms[n];
        }
    }
    const double remainder = (1.0 / sqrt(alpha)) * correction(alpha - (double)count, tau);
    return 2.0 * sum + ((count & 1U) ? remainder : -remainder);
}

static double hardy_z(double t) {
    return hardy_z_with_angle(t, theta(t));
}

static double hardy_z_precise(double t, double *derivative) {
    double angle;
    double angle_tail;
    theta_split(t, &angle, &angle_tail);
    const double tau = t / TWO_PI;
    const double alpha = sqrt(tau);
    const size_t count = (size_t)alpha;
    ensure_terms(count);
    double sum = 0.0;
    double derivative_sum = 0.0;
    const double theta_derivative = 0.5 * log(t / TWO_PI) - 1.0 / (48.0 * t * t);
    for (size_t n = 0; n < count; ++n) {
        const double product = t * log_terms[n];
        const double product_tail = fma(t, log_terms[n], -product) + t * log_term_tails[n];
        const double phase = angle - product;
        const double phase_tail = ((angle - phase) - product) + angle_tail - product_tail;
        const double weight = inv_sqrt_terms[n];
        sum += fast_cos_split(phase, phase_tail) * weight;
        if (derivative) {
            derivative_sum -= fast_cos_split(phase - 0.5 * PI, phase_tail) * (theta_derivative - log_terms[n]) * weight;
        }
    }
    const double remainder = (1.0 / sqrt(alpha)) * correction(alpha - (double)count, tau);
    if (derivative) {
        *derivative = 2.0 * derivative_sum;
    }
    return 2.0 * sum + ((count & 1U) ? remainder : -remainder);
}

#if defined(__GNUC__) && !defined(__clang__)
#define EXACT_ARITHMETIC __attribute__((optimize("no-fast-math")))
#else
#define EXACT_ARITHMETIC
#endif
#if defined(__clang__)
#pragma float_control(precise, on, push)
#endif

typedef struct {
    double hi;
    double lo;
} DoubleDouble;

EXACT_ARITHMETIC static DoubleDouble two_sum(double a, double b) {
    DoubleDouble result;
    result.hi = a + b;
    const double b_part = result.hi - a;
    result.lo = (a - (result.hi - b_part)) + (b - b_part);
    return result;
}

EXACT_ARITHMETIC static DoubleDouble quick_two_sum(double a, double b) {
    DoubleDouble result;
    result.hi = a + b;
    result.lo = b - (result.hi - a);
    return result;
}

#if defined(FP_FAST_FMA) || defined(__FP_FAST_FMA) || defined(__FMA__) || defined(__ARM_FEATURE_FMA)
EXACT_ARITHMETIC static inline double product_error(double a, double b, double product) {
    return fma(a, b, -product);
}
#else
EXACT_ARITHMETIC static inline double product_error(double a, double b, double product) {
    const double a_scaled = 134217729.0 * a;
    const double a_high = a_scaled - (a_scaled - a);
    const double a_low = a - a_high;
    const double b_scaled = 134217729.0 * b;
    const double b_high = b_scaled - (b_scaled - b);
    const double b_low = b - b_high;
    return ((a_high * b_high - product) + a_high * b_low + a_low * b_high) + a_low * b_low;
}
#endif

EXACT_ARITHMETIC static DoubleDouble two_product(double a, double b) {
    DoubleDouble result;
    result.hi = a * b;
    result.lo = product_error(a, b, result.hi);
    return result;
}

EXACT_ARITHMETIC static DoubleDouble dd_add(DoubleDouble a, DoubleDouble b) {
    DoubleDouble sum = two_sum(a.hi, b.hi);
    const DoubleDouble tails = two_sum(a.lo, b.lo);
    sum.lo += tails.hi;
    sum = quick_two_sum(sum.hi, sum.lo);
    sum.lo += tails.lo;
    return quick_two_sum(sum.hi, sum.lo);
}

EXACT_ARITHMETIC static DoubleDouble dd_add_double(DoubleDouble a, double b) {
    DoubleDouble sum = two_sum(a.hi, b);
    sum.lo += a.lo;
    return quick_two_sum(sum.hi, sum.lo);
}

EXACT_ARITHMETIC static DoubleDouble dd_multiply(DoubleDouble a, DoubleDouble b) {
    DoubleDouble product = two_product(a.hi, b.hi);
    product.lo += a.hi * b.lo + a.lo * b.hi;
    return quick_two_sum(product.hi, product.lo);
}

EXACT_ARITHMETIC static DoubleDouble dd_multiply_double(DoubleDouble a, double b) {
    DoubleDouble product = two_product(a.hi, b);
    product.lo += a.lo * b;
    return quick_two_sum(product.hi, product.lo);
}

EXACT_ARITHMETIC static DoubleDouble log_double_double(double x) {
    int exponent;
    double mantissa = frexp(x, &exponent);
    if (mantissa < 0.70710678118654752) {
        mantissa *= 2.0;
        --exponent;
    }
    const double numerator = mantissa - 1.0;
    const DoubleDouble denominator = two_sum(mantissa, 1.0);
    const double quotient = numerator / denominator.hi;
    const double scaled = quotient * denominator.hi;
    const double residual = ((numerator - scaled) - product_error(quotient, denominator.hi, scaled)) - quotient * denominator.lo;
    const DoubleDouble ratio = quick_two_sum(quotient, residual / denominator.hi);
    const DoubleDouble squared = dd_multiply(ratio, ratio);
    DoubleDouble series = {1.0 / 45.0, 0.0};
    for (int power = 21; power >= 0; --power) {
        const double odd = (double)(2 * power + 1);
        const double reciprocal = 1.0 / odd;
        const double unit = reciprocal * odd;
        const DoubleDouble term = {reciprocal, ((1.0 - unit) - product_error(reciprocal, odd, unit)) / odd};
        series = dd_add(dd_multiply(series, squared), term);
    }
    const DoubleDouble log_two = {6.9314718055994529e-01, 2.3190468138462996e-17};
    return dd_add(dd_multiply(dd_multiply_double(ratio, 2.0), series), dd_multiply_double(log_two, (double)exponent));
}

EXACT_ARITHMETIC static DoubleDouble theta_double_double(double t) {
    const DoubleDouble minus_log_two_pi = {-1.8378770664093456, 7.756588316134483e-17};
    const DoubleDouble minus_pi_over_8 = {-0.39269908169872414, -1.5308084989341915e-17};
    const double half = 0.5 * t;
    DoubleDouble log_ratio = log_double_double(t);
    log_ratio = dd_add(log_ratio, minus_log_two_pi);
    DoubleDouble value = dd_multiply_double(log_ratio, half);
    value = dd_add_double(value, -half);
    value = dd_add(value, minus_pi_over_8);
    const double inverse = 1.0 / t;
    const double inverse2 = inverse * inverse;
    double tail = 1414477.0 / 267386880.0;
    tail = 511.0 / 1216512.0 + inverse2 * tail;
    tail = 127.0 / 430080.0 + inverse2 * tail;
    tail = 31.0 / 80640.0 + inverse2 * tail;
    tail = 7.0 / 5760.0 + inverse2 * tail;
    tail = 1.0 / 48.0 + inverse2 * tail;
    return dd_add_double(value, inverse * tail);
}

EXACT_ARITHMETIC static void build_accurate_log_tails(void) {
    const size_t length = terms_length;
#if defined(_WIN32)
    double *tails = malloc(length * sizeof(*tails));
#else
    double *tails = aligned_alloc(64, length * sizeof(*tails));
#endif
    DoubleDouble *logs = malloc((length + 1) * sizeof(*logs));
    size_t *factors = calloc(length + 1, sizeof(*factors));
    if (!tails || !logs || !factors) {
        die("not enough memory");
    }
    logs[1].hi = 0.0;
    logs[1].lo = 0.0;
    for (size_t value = 2; value <= length; ++value) {
        if (factors[value] == 0) {
            logs[value] = log_double_double((double)value);
            if (value <= length / value) {
                for (size_t multiple = value * value; multiple <= length; multiple += value) {
                    if (factors[multiple] == 0) {
                        factors[multiple] = value;
                    }
                }
            }
        } else {
            logs[value] = dd_add(logs[factors[value]], logs[value / factors[value]]);
        }
    }
    for (size_t n = 0; n < length; ++n) {
        tails[n] = dd_add_double(logs[n + 1], -log_terms[n]).hi;
    }
    free(factors);
    free(logs);
    accurate_log_tails = tails;
    accurate_log_tails_length = length;
}

#if !defined(_WIN32)
static pthread_once_t accurate_log_tails_once = PTHREAD_ONCE_INIT;
#endif

static void ensure_accurate_log_tails(size_t needed) {
    if (!terms_locked) {
        die("accurate evaluation needs the term tables to be final");
    }
#if !defined(_WIN32)
    pthread_once(&accurate_log_tails_once, build_accurate_log_tails);
#else
    if (!accurate_log_tails) {
        build_accurate_log_tails();
    }
#endif
    if (needed > accurate_log_tails_length) {
        die("requested height exceeded its working estimate");
    }
}

#define ACCURATE_TERM_BLOCK 256

EXACT_ARITHMETIC static double hardy_z_accurate(double t) {
    const DoubleDouble angle = theta_double_double(t);
    const double tau = t / TWO_PI;
    const double alpha = sqrt(tau);
    const size_t count = (size_t)alpha;
    ensure_terms(count);
    ensure_accurate_log_tails(count);
    const double *heads = log_terms;
    const double *tails = accurate_log_tails;
    const double *weights = inv_sqrt_terms;
    double terms[ACCURATE_TERM_BLOCK];
    double sums[4] = {0.0, 0.0, 0.0, 0.0};
    for (size_t block = 0; block < count; block += ACCURATE_TERM_BLOCK) {
        const size_t length = count - block < ACCURATE_TERM_BLOCK ? count - block : ACCURATE_TERM_BLOCK;
        for (size_t k = 0; k < length; ++k) {
            const size_t n = block + k;
            const double product = t * heads[n];
            const double product_tail = product_error(t, heads[n], product) + t * tails[n];
            const double phase = angle.hi - product;
            const double product_part = angle.hi - phase;
            const double phase_tail = ((angle.hi - (phase + product_part)) + (product_part - product)) + angle.lo - product_tail;
            const double multiple = nearbyint(phase * 0.15915494309189535);
            const double turns = multiple * 6.283185307179586;
            const double turns_tail = product_error(multiple, 6.283185307179586, turns);
            const double reduced = (phase - turns) + ((phase_tail - turns_tail) - multiple * 2.4492935982947064e-16);
            const double absolute = fabs(reduced);
            const double reflected = (3.141592653589793 - absolute) + 1.2246467991473532e-16;
            const double folded = reflected < absolute ? reflected : absolute;
            const double squared = folded * folded;
            double polynomial = -1.0 / 1124000727777607680000.0;
            polynomial = 1.0 / 2432902008176640000.0 + squared * polynomial;
            polynomial = -1.0 / 6402373705728000.0 + squared * polynomial;
            polynomial = 1.0 / 20922789888000.0 + squared * polynomial;
            polynomial = -1.0 / 87178291200.0 + squared * polynomial;
            polynomial = 1.0 / 479001600.0 + squared * polynomial;
            polynomial = -1.0 / 3628800.0 + squared * polynomial;
            polynomial = 1.0 / 40320.0 + squared * polynomial;
            polynomial = -1.0 / 720.0 + squared * polynomial;
            polynomial = 1.0 / 24.0 + squared * polynomial;
            polynomial = -0.5 + squared * polynomial;
            const double cosine = 1.0 + squared * polynomial;
            terms[k] = (reflected < absolute ? -cosine : cosine) * weights[n];
        }
        size_t k = 0;
        for (; k + 4 <= length; k += 4) {
            sums[0] += terms[k];
            sums[1] += terms[k + 1];
            sums[2] += terms[k + 2];
            sums[3] += terms[k + 3];
        }
        for (; k < length; ++k) {
            sums[0] += terms[k];
        }
    }
    const double sum = (sums[0] + sums[1]) + (sums[2] + sums[3]);
    const double remainder = correction(alpha - (double)count, tau) / sqrt(alpha);
    return 2.0 * sum + ((count & 1U) ? remainder : -remainder);
}

#if defined(__clang__)
#pragma float_control(pop)
#endif

static double gram_point(int64_t index, double guess, double *derivative) {
    const double target = (double)index * PI;
    double t = guess;
    for (int iteration = 0; iteration < 6; ++iteration) {
        const double value = theta_and_derivative(t, derivative);
        const double step = (value - target) / *derivative;
        const double next = t - step;
        if (fabs(next - t)
            <= 2.0 * 2.2204460492503131e-16 * fabs(t)) {
            t = next;
            break;
        }
        t = next;
    }
    (void)theta_and_derivative(t, derivative);
    return t;
}

static double gram_value(double point, int64_t index) {
    const double value = hardy_z_with_angle(point, (double)index * PI);
    if (point >= EXTENDED_PHASE_HEIGHT && fabs(value) < GRAM_SIGN_GUARD) {
        const double accurate = hardy_z_accurate(point);
        if ((value < 0.0 && accurate >= 0.0) || (value > 0.0 && accurate <= 0.0)) {
            return 0.0;
        }
    }
    return value;
}

#if !defined(_WIN32)
static void evaluate_gram_work(void *argument, size_t begin, size_t end) {
    GramSample *samples = argument;
    for (size_t n = begin; n < end; ++n) {
        GramSample *sample = &samples[n];
        sample->value = gram_value(sample->point, sample->index);
    }
}
#endif

static void evaluate_gram_batch(GramSample *samples, size_t count) {
#if !defined(_WIN32)
    if (count >= 128 && logical_processors > 1) {
        start_worker_pool(evaluate_gram_work, samples, count, 64);
        wait_worker_pool();
        return;
    }
#endif
    for (size_t n = 0; n < count; ++n) {
        samples[n].value = gram_value(samples[n].point, samples[n].index);
    }
}

static double refine_root_with_mode(double left, double right, double left_z, double right_z, int accurate, int known_accurate, double *slope) {
    double a = left;
    double b = right;
    double c = right;
    double fa = accurate && !known_accurate ? hardy_z_accurate(left) : left_z;
    double fb = accurate && !known_accurate ? hardy_z_accurate(right) : right_z;
    double fc = fb;
    double d = b - a;
    double e = d;
    for (int iteration = 0; iteration < 64; ++iteration) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if (fabs(fc) < fabs(fb)) {
            const double old_b = b;
            const double old_fb = fb;
            a = b;
            fa = fb;
            b = c;
            fb = fc;
            c = old_b;
            fc = old_fb;
        }
        const double tolerance = ROOT_TOL + 2.0 * 2.2204460492503131e-16 * fabs(b);
        const double midpoint = 0.5 * (c - b);
        if (fabs(midpoint) <= tolerance || fb == 0.0) {
            const double distance = c - b;
            *slope = distance != 0.0 ? (fc - fb) / distance : 0.0;
            return b;
        }
        if (fabs(e) >= tolerance && fabs(fa) > fabs(fb)) {
            double p;
            double q;
            const double s = fb / fa;
            if (a == c) {
                p = 2.0 * midpoint * s;
                q = 1.0 - s;
            } else {
                q = fa / fc;
                const double r = fb / fc;
                p = s * (2.0 * midpoint * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) {
                q = -q;
            } else {
                p = -p;
            }
            const double limit1 = 3.0 * midpoint * q - fabs(tolerance * q);
            const double limit2 = fabs(e * q);
            if (2.0 * p < fmin(fabs(limit1), limit2)) {
                e = d;
                d = p / q;
            } else {
                d = midpoint;
                e = d;
            }
        } else {
            d = midpoint;
            e = d;
        }
        a = b;
        fa = fb;
        b += fabs(d) > tolerance ? d : copysign(tolerance, midpoint);
        fb = accurate ? hardy_z_accurate(b) : hardy_z(b);
    }
    *slope = 0.0;
    return b;
}

static double refine_root(double left, double right, double left_z, double right_z, int accurate, int known_accurate) {
    double slope;
    if (accurate || (left >= EXTENDED_PHASE_HEIGHT && right - left < 0.08)) {
        return refine_root_with_mode(left, right, left_z, right_z, 1, known_accurate, &slope);
    }
    const double root = refine_root_with_mode(left, right, left_z, right_z, 0, 0, &slope);
    (void)slope;
    const double scaled = root * 1.0e6;
    const double rounding_distance = fabs((scaled - floor(scaled)) - 0.5);
    if (root >= PRECISE_PHASE_HEIGHT && (root >= SLOPE_PHASE_HEIGHT || rounding_distance < PRECISE_ROUNDING_GUARD)) {
        double precise_slope;
        double *precise_slope_pointer = root >= SLOPE_PHASE_HEIGHT ? &precise_slope : NULL;
        const double precise_z = hardy_z_precise(root, precise_slope_pointer);
        const double corrected = root - precise_z / (precise_slope_pointer ? precise_slope : slope);
        if (corrected >= left && corrected <= right && fabs(corrected - root) < 0.01) {
            return corrected;
        }
    }
    return root;
}

#if !defined(_WIN32)
static void refine_root_work(void *argument, size_t begin, size_t end) {
    RootBatch *batch = argument;
    for (size_t n = begin; n < end; ++n) {
        const Bracket *bracket = &batch->brackets[n];
        const double root = refine_root(bracket->lo, bracket->hi, bracket->zlo, bracket->zhi, bracket->accurate, bracket->accurate_values);
        if (!(root >= bracket->lo && root <= bracket->hi) || !isfinite(root)) {
            die("root refinement escaped its bracket");
        }
        batch->roots[n] = root;
    }
}
#endif

static void refine_root_batch(RootBatch *batch, size_t reserved_processors) {
#if !defined(_WIN32)
    (void)reserved_processors;
    if (batch->count >= 128 && logical_processors > 1) {
        start_worker_pool(refine_root_work, batch, batch->count, ROOT_WORK_CHUNK);
        wait_worker_pool();
        return;
    }
#else
    (void)reserved_processors;
#endif
    for (size_t n = 0; n < batch->count; ++n) {
        const Bracket *bracket = &batch->brackets[n];
        const double root = refine_root(bracket->lo, bracket->hi, bracket->zlo, bracket->zhi, bracket->accurate, bracket->accurate_values);
        if (!(root >= bracket->lo && root <= bracket->hi) || !isfinite(root)) {
            die("root refinement escaped its bracket");
        }
        batch->roots[n] = root;
    }
}

static void emit_root_batch(RootPipeline *pipeline, size_t index) {
    RootBatch *batch = &pipeline->batches[index];
    for (size_t n = 0; n < batch->count; ++n) {
        const uint64_t root_index = ++pipeline->next_root_index;
        if (batch->roots[n] < pipeline->check_height) {
            ++pipeline->below_check;
        }
        if (root_index >= pipeline->first_output_index && root_index <= pipeline->last_output_index) {
            print_root(root_index, batch->roots[n]);
            ++pipeline->emitted;
        }
    }
    batch->count = 0;
}

static void complete_root_batch(RootPipeline *pipeline) {
#if !defined(_WIN32)
    if (pipeline->has_running) {
        wait_worker_pool();
        emit_root_batch(pipeline, pipeline->running);
        pipeline->has_running = 0;
    }
#else
    (void)pipeline;
#endif
}

static void grow_root_batch(RootBatch *batch, size_t needed) {
    if (needed <= batch->allocated) {
        return;
    }
    const size_t allocated = needed > 2 * batch->allocated ? needed : 2 * batch->allocated;
    Bracket *brackets = realloc(batch->brackets, allocated * sizeof(*brackets));
    if (!brackets) {
        die("not enough memory");
    }
    batch->brackets = brackets;
    double *roots = realloc(batch->roots, allocated * sizeof(*roots));
    if (!roots) {
        die("not enough memory");
    }
    batch->roots = roots;
    batch->allocated = allocated;
}

static void dispatch_root_batch(RootPipeline *pipeline) {
    RootBatch *batch = &pipeline->batches[pipeline->active];
    const size_t held = (size_t)(pipeline->submitted - pipeline->released);
    const size_t ready = batch->count - held;
#if !defined(_WIN32)
    if (ready >= 128 && logical_processors > 1) {
        complete_root_batch(pipeline);
        const size_t index = pipeline->active;
        RootBatch *next = &pipeline->batches[index ^ 1U];
        grow_root_batch(next, held);
        memcpy(next->brackets, batch->brackets + ready, held * sizeof(*batch->brackets));
        next->count = held;
        batch->count = ready;
        start_worker_pool(refine_root_work, batch, batch->count, ROOT_WORK_CHUNK);
        pipeline->running = index;
        pipeline->has_running = 1;
        pipeline->active ^= 1U;
        pipeline->dispatch_at = pipeline->released + pipeline->capacity;
        return;
    }
#endif
    complete_root_batch(pipeline);
    batch->count = ready;
    refine_root_batch(batch, 0);
    emit_root_batch(pipeline, pipeline->active);
    memmove(batch->brackets, batch->brackets + ready, held * sizeof(*batch->brackets));
    batch->count = held;
    pipeline->dispatch_at = pipeline->released + pipeline->capacity;
}

static void finish_root_pipeline(RootPipeline *pipeline) {
    complete_root_batch(pipeline);
    RootBatch *batch = &pipeline->batches[pipeline->active];
    if (batch->count != 0) {
        refine_root_batch(batch, 0);
        emit_root_batch(pipeline, pipeline->active);
    }
}

static void queue_root(RootPipeline *pipeline, double lo, double hi, double zlo, double zhi, int accurate, int accurate_values) {
    RootBatch *batch = &pipeline->batches[pipeline->active];
    if (batch->count == batch->allocated) {
        grow_root_batch(batch, batch->count + 1);
    }
    Bracket *root = &batch->brackets[batch->count++];
    root->lo = lo;
    root->hi = hi;
    root->zlo = zlo;
    root->zhi = zhi;
    root->accurate = accurate;
    root->accurate_values = accurate_values;
    ++pipeline->submitted;
}

static void release_roots(RootPipeline *pipeline, uint64_t released) {
    pipeline->released = released;
    if (released >= pipeline->dispatch_at) {
        dispatch_root_batch(pipeline);
    }
}

typedef struct {
    double left;
    double right;
    size_t pieces;
    double *points;
    double *values;
    unsigned char *exact;
    const double *previous_points;
    const double *previous_values;
    const unsigned char *previous_exact;
    const double *fast_points;
    const double *fast_values;
} AccurateBracketPass;

static void evaluate_accurate_bracket_work(void *argument, size_t begin, size_t end) {
    AccurateBracketPass *pass = argument;
    for (size_t piece = begin; piece < end; ++piece) {
        const double t = pass->left + (pass->right - pass->left) * (double)piece / (double)pass->pieces;
        pass->points[piece] = t;
        const int even = (piece & 1U) == 0;
        if (pass->previous_points && even && t == pass->previous_points[piece / 2]) {
            pass->values[piece] = pass->previous_values[piece / 2];
            pass->exact[piece] = pass->previous_exact[piece / 2];
            continue;
        }
        double fast;
        if (pass->fast_points && even && piece != 0 && piece != pass->pieces && t == pass->fast_points[piece / 2]) {
            fast = pass->fast_values[piece / 2];
        } else {
            fast = hardy_z(t);
        }
        if (fabs(fast) > ACCURATE_SIGN_GUARD) {
            pass->values[piece] = fast;
            pass->exact[piece] = 0;
        } else {
            pass->values[piece] = hardy_z_accurate(t);
            pass->exact[piece] = 1;
        }
    }
}

static void evaluate_accurate_bracket_pass(AccurateBracketPass *pass, int use_pool) {
#if !defined(_WIN32)
    if (use_pool && pass->pieces >= ACCURATE_POOL_PIECES && logical_processors > 1) {
        start_worker_pool(evaluate_accurate_bracket_work, pass, pass->pieces + 1, 1);
        wait_worker_pool();
        return;
    }
#else
    (void)use_pool;
#endif
    evaluate_accurate_bracket_work(pass, 0, pass->pieces + 1);
}

static size_t find_brackets(double left, double right, double left_z, double right_z, size_t required, int *confirmed, Bracket **brackets, size_t *capacity, size_t max_passes, double min_cell_width, int use_pool) {
    *confirmed = 0;
    if (required == 0) {
        return 0;
    }
    size_t pieces;
    if (required == 1) {
        pieces = 8;
    } else {
        if (required > SIZE_MAX / 2) {
            die("Gram block is too large");
        }
        pieces = required * 2;
        if (pieces < 4) {
            pieces = 4;
        }
    }
    size_t qualifying_found = SIZE_MAX;
    size_t consecutive_matches = 0;
    size_t result = 0;
    double *previous_points = NULL;
    double *previous_values = NULL;
    unsigned char *previous_exact = NULL;
    size_t *previous_bracket_pieces = NULL;
    size_t previous_pieces = 0;
    int previous_accurate = 0;
    for (size_t pass = 0; pass < max_passes; ++pass) {
        const double cell_width = (right - left) / (double)pieces;
        const int accurate = right >= EXTENDED_PHASE_HEIGHT && cell_width < 0.08;
        if (accurate && !use_pool && pieces > WORKER_ACCURATE_PIECES) {
            result = SIZE_MAX;
            break;
        }
        if (*capacity < pieces) {
            Bracket *new_brackets = realloc(*brackets, pieces * sizeof(**brackets));
            if (!new_brackets) {
                die("not enough memory");
            }
            *brackets = new_brackets;
            *capacity = pieces;
        }
        double *points = malloc((pieces + 1) * sizeof(*points));
        double *values = malloc((pieces + 1) * sizeof(*values));
        unsigned char *exact = calloc(pieces + 1, sizeof(*exact));
        size_t *bracket_pieces = malloc(pieces * sizeof(*bracket_pieces));
        if (!points || !values || !exact || !bracket_pieces) {
            die("not enough memory");
        }
        const int reuse = previous_points != NULL && previous_accurate == accurate && previous_pieces * 2 == pieces;
        if (accurate) {
            const int fast_reuse = previous_points != NULL && !previous_accurate && previous_pieces * 2 == pieces;
            AccurateBracketPass accurate_pass = {left, right, pieces, points, values, exact, reuse ? previous_points : NULL, reuse ? previous_values : NULL, reuse ? previous_exact : NULL, fast_reuse ? previous_points : NULL, fast_reuse ? previous_values : NULL};
            evaluate_accurate_bracket_pass(&accurate_pass, use_pool);
        } else {
            points[0] = left;
            values[0] = left_z;
        }
        size_t found = 0;
        double previous_t = left;
        double previous_z = values[0];
        int previous_known = accurate && points[0] == left;
        for (size_t piece = 1; piece <= pieces; ++piece) {
            const double t = left + (right - left) * (double)piece / (double)pieces;
            double z;
            int known = 0;
            if (accurate) {
                z = values[piece];
                known = points[piece] == t;
            } else {
                if (piece == pieces) {
                    z = right_z;
                } else if (reuse && (piece & 1U) == 0 && t == previous_points[piece / 2]) {
                    z = previous_values[piece / 2];
                } else {
                    z = hardy_z(t);
                }
                points[piece] = t;
                values[piece] = z;
            }
            if ((previous_z < 0.0 && z > 0.0) || (previous_z > 0.0 && z < 0.0)) {
                (*brackets)[found].lo = previous_t;
                (*brackets)[found].hi = t;
                (*brackets)[found].zlo = previous_z;
                (*brackets)[found].zhi = z;
                (*brackets)[found].accurate_values = previous_known && known;
                bracket_pieces[found] = piece;
                ++found;
            }
            previous_t = t;
            previous_z = z;
            previous_known = known;
        }
        free(previous_points);
        free(previous_values);
        free(previous_exact);
        free(previous_bracket_pieces);
        previous_points = points;
        previous_values = values;
        previous_exact = exact;
        previous_bracket_pieces = bracket_pieces;
        previous_pieces = pieces;
        previous_accurate = accurate;
        if (found >= required) {
            if (found == qualifying_found) {
                ++consecutive_matches;
            } else {
                qualifying_found = found;
                consecutive_matches = 1;
            }
            if (consecutive_matches == 3) {
                *confirmed = 1;
                result = found;
                break;
            }
        } else {
            qualifying_found = SIZE_MAX;
            consecutive_matches = 0;
        }
        if (pass + 1 == max_passes || cell_width <= min_cell_width) {
            result = found;
            break;
        }
        if (pieces > SIZE_MAX / 2) {
            die("bracket subdivision overflow");
        }
        pieces *= 2;
    }
    if (result != SIZE_MAX && previous_accurate) {
        for (size_t n = 0; n < result; ++n) {
            const size_t piece = previous_bracket_pieces[n];
            for (size_t end = piece - 1; end <= piece; ++end) {
                if (!previous_exact[end]) {
                    previous_values[end] = hardy_z_accurate(previous_points[end]);
                    previous_exact[end] = 1;
                }
            }
            (*brackets)[n].zlo = previous_values[piece - 1];
            (*brackets)[n].zhi = previous_values[piece];
        }
    }
    free(previous_points);
    free(previous_values);
    free(previous_exact);
    free(previous_bracket_pieces);
    return result;
}

typedef struct {
    GramSample left;
    GramSample right;
    size_t requested;
    Bracket *brackets;
    size_t capacity;
    size_t found;
    int confirmed;
    int deep_refined;
} GramBlockJob;

static void resolve_gram_block(GramBlockJob *job, int use_pool) {
    job->found = find_brackets(job->left.point, job->right.point, job->left.value, job->right.value, job->requested, &job->confirmed, &job->brackets, &job->capacity, BRACKET_REFINEMENT_PASSES, 0.0, use_pool);
    job->deep_refined = 0;
    if (job->found != SIZE_MAX && !job->confirmed && job->found >= job->requested) {
        job->found = find_brackets(job->left.point, job->right.point, job->left.value, job->right.value, job->requested, &job->confirmed, &job->brackets, &job->capacity, DEEP_BRACKET_REFINEMENT_PASSES, DEEP_BRACKET_MIN_CELL, use_pool);
        job->deep_refined = 1;
    }
}

#if !defined(_WIN32)
static void resolve_gram_block_work(void *argument, size_t begin, size_t end) {
    GramBlockJob *jobs = argument;
    for (size_t n = begin; n < end; ++n) {
        resolve_gram_block(&jobs[n], 0);
    }
}
#endif

static void resolve_gram_blocks(GramBlockJob *jobs, size_t count) {
#if !defined(_WIN32)
    if (count >= 32 && logical_processors > 1) {
        start_worker_pool(resolve_gram_block_work, jobs, count, 1);
        wait_worker_pool();
        return;
    }
#endif
    for (size_t n = 0; n < count; ++n) {
        resolve_gram_block(&jobs[n], 1);
    }
}

typedef struct {
    GramSample sample;
    uint64_t roots;
} GramBoundary;

typedef struct {
    GramBoundary boundaries[GRAM_BOUNDARY_SLOTS];
    size_t newest;
    size_t count;
} GramLookback;

static void push_gram_boundary(GramLookback *lookback, RootPipeline *pipeline, double point, double value, int64_t index) {
    lookback->newest = (lookback->newest + 1) & (GRAM_BOUNDARY_SLOTS - 1);
    GramBoundary *boundary = &lookback->boundaries[lookback->newest];
    boundary->sample.point = point;
    boundary->sample.value = value;
    boundary->sample.index = index;
    boundary->roots = pipeline->submitted;
    if (lookback->count > GRAM_LOOKBACK_BLOCKS) {
        release_roots(pipeline, lookback->boundaries[(lookback->newest - GRAM_LOOKBACK_BLOCKS) & (GRAM_BOUNDARY_SLOTS - 1)].roots);
    } else {
        ++lookback->count;
    }
}

static int resolve_with_held_blocks(GramLookback *lookback, RootPipeline *pipeline, GramBlockJob *job, const GramSample *right) {
    for (size_t depth = 1; depth < lookback->count; ++depth) {
        const GramBoundary *boundary = &lookback->boundaries[(lookback->newest - depth) & (GRAM_BOUNDARY_SLOTS - 1)];
        const size_t span = (size_t)(right->index - boundary->sample.index);
        if (span > MAX_GRAM_BLOCK_SPAN) {
            break;
        }
        job->left = boundary->sample;
        job->right = *right;
        job->requested = span;
        resolve_gram_block(job, 1);
        if (job->confirmed && job->found == span) {
            pipeline->batches[pipeline->active].count -= (size_t)(pipeline->submitted - boundary->roots);
            pipeline->submitted = boundary->roots;
            lookback->newest = (lookback->newest - depth) & (GRAM_BOUNDARY_SLOTS - 1);
            lookback->count -= depth;
            return 1;
        }
        if (job->found >= span) {
            break;
        }
    }
    return 0;
}

static volatile sig_atomic_t stop_signal;

static void request_stop(int number) {
    stop_signal = number;
}

static void handle_stop_signal(int number) {
    if (signal(number, request_stop) == SIG_IGN) {
        (void)signal(number, SIG_IGN);
    }
}

static double elapsed_seconds(struct timespec start, struct timespec end) {
    return (double)(end.tv_sec - start.tv_sec) + 1.0e-9 * (double)(end.tv_nsec - start.tv_nsec);
}

static uint64_t parse_count(const char *text) {
    if (!text[0] || text[0] == '-') {
        die("zero indices must be non-negative whole numbers");
    }
    errno = 0;
    char *end;
    const uintmax_t value = strtoumax(text, &end, 10);
    if (errno == ERANGE || *end != '\0' || value > UINT64_MAX) {
        die("zero indices must be non-negative whole numbers");
    }
    return (uint64_t)value;
}

typedef struct {
    uint32_t left_gram_index;
    uint32_t right_gram_index;
    uint8_t required_roots;
} ForcedScanRange;

/*
 * Rosser exception ranges that require finding more zeros than their Gram span would cause one to
 * expect. Entries up to 400 million are derived from the published Rosser exceptions used by
 * mpmath. The entries from 400 million to 500 million agree with Table 7 (type 2, n/10^8 = 4) of
 * van de Lune, te Riele, and Winter, Math. Comp. 46 (1986), 667-681, except 469057449, which is not
 * in that table and was found by this program.
 */
#define FORCED_TRIPLE(index) { index, index + 1U, 3U }
static const ForcedScanRange forced_scan_ranges[] = {
    FORCED_TRIPLE(30930926U), FORCED_TRIPLE(49624540U), FORCED_TRIPLE(55221453U), FORCED_TRIPLE(56948779U),
    FORCED_TRIPLE(69784843U), FORCED_TRIPLE(79545240U), FORCED_TRIPLE(79652247U), FORCED_TRIPLE(83689522U),
    FORCED_TRIPLE(87947596U), FORCED_TRIPLE(100316551U), FORCED_TRIPLE(106941327U), FORCED_TRIPLE(107532016U),
    FORCED_TRIPLE(111885253U), FORCED_TRIPLE(121424391U), FORCED_TRIPLE(121692931U), FORCED_TRIPLE(121934170U),
    FORCED_TRIPLE(122612848U), FORCED_TRIPLE(128710277U), FORCED_TRIPLE(129398902U), FORCED_TRIPLE(130461096U),
    FORCED_TRIPLE(131331947U), FORCED_TRIPLE(137334071U), FORCED_TRIPLE(138799471U), FORCED_TRIPLE(145402379U),
    FORCED_TRIPLE(146130245U), FORCED_TRIPLE(147896099U), FORCED_TRIPLE(152863168U), FORCED_TRIPLE(153522726U),
    FORCED_TRIPLE(155171524U), FORCED_TRIPLE(157260686U), FORCED_TRIPLE(158298484U), FORCED_TRIPLE(160369050U),
    FORCED_TRIPLE(164198113U), FORCED_TRIPLE(164880228U), FORCED_TRIPLE(170704879U), FORCED_TRIPLE(172000992U),
    FORCED_TRIPLE(173737613U), FORCED_TRIPLE(176870843U), FORCED_TRIPLE(177332732U), FORCED_TRIPLE(177902861U),
    FORCED_TRIPLE(181233726U), { 182105255U, 182105257U, 4U }, FORCED_TRIPLE(182223559U), FORCED_TRIPLE(191116404U),
    FORCED_TRIPLE(191165599U), { 193264634U, 193264636U, 4U }, FORCED_TRIPLE(195916548U), FORCED_TRIPLE(196395160U),
    FORCED_TRIPLE(197889882U), FORCED_TRIPLE(201030605U), FORCED_TRIPLE(201184290U), FORCED_TRIPLE(202762875U),
    FORCED_TRIPLE(202860957U), FORCED_TRIPLE(203832577U), FORCED_TRIPLE(207159767U), FORCED_TRIPLE(207167343U),
    FORCED_TRIPLE(207482539U), FORCED_TRIPLE(207669540U), FORCED_TRIPLE(208110027U), FORCED_TRIPLE(209513826U),
    FORCED_TRIPLE(215170600U), FORCED_TRIPLE(215881039U), FORCED_TRIPLE(216274604U), FORCED_TRIPLE(216957120U),
    FORCED_TRIPLE(218803557U), FORCED_TRIPLE(219830062U), FORCED_TRIPLE(223907076U), { 224874044U, 224874046U, 4U },
    FORCED_TRIPLE(228006442U), FORCED_TRIPLE(228984552U), FORCED_TRIPLE(229140285U), FORCED_TRIPLE(232838062U),
    FORCED_TRIPLE(234389088U), FORCED_TRIPLE(236962876U), { 237516723U, 237516725U, 4U }, FORCED_TRIPLE(240221306U),
    FORCED_TRIPLE(241743684U), FORCED_TRIPLE(243780200U), FORCED_TRIPLE(244691224U), FORCED_TRIPLE(246450176U),
    FORCED_TRIPLE(252442157U), FORCED_TRIPLE(252904231U), FORCED_TRIPLE(255285971U), { 258447955U, 258447957U, 4U },
    FORCED_TRIPLE(259298045U), FORCED_TRIPLE(263681743U), FORCED_TRIPLE(266628044U), FORCED_TRIPLE(267388404U),
    FORCED_TRIPLE(267441672U), FORCED_TRIPLE(267554907U), FORCED_TRIPLE(270997583U), FORCED_TRIPLE(272096378U),
    FORCED_TRIPLE(274190881U), FORCED_TRIPLE(275297429U), FORCED_TRIPLE(275545476U), FORCED_TRIPLE(275898479U),
    FORCED_TRIPLE(277447310U), FORCED_TRIPLE(279059657U), FORCED_TRIPLE(279259144U), FORCED_TRIPLE(279513636U),
    FORCED_TRIPLE(279849069U), FORCED_TRIPLE(281449425U), FORCED_TRIPLE(281507953U), FORCED_TRIPLE(282547093U),
    FORCED_TRIPLE(283120963U), FORCED_TRIPLE(284764535U), FORCED_TRIPLE(286172639U), FORCED_TRIPLE(287222172U),
    FORCED_TRIPLE(287235534U), FORCED_TRIPLE(287304861U), FORCED_TRIPLE(287872422U), FORCED_TRIPLE(288766615U),
    FORCED_TRIPLE(290122963U), FORCED_TRIPLE(291426141U), FORCED_TRIPLE(292810353U), FORCED_TRIPLE(293109861U),
    FORCED_TRIPLE(293398054U), FORCED_TRIPLE(294134426U), FORCED_TRIPLE(295367141U), FORCED_TRIPLE(297834111U),
    FORCED_TRIPLE(299099969U), FORCED_TRIPLE(300746958U), FORCED_TRIPLE(303497445U), FORCED_TRIPLE(304165344U),
    FORCED_TRIPLE(304790218U), FORCED_TRIPLE(306785996U), FORCED_TRIPLE(307051443U), FORCED_TRIPLE(307481539U),
    FORCED_TRIPLE(308605569U), FORCED_TRIPLE(309237610U), FORCED_TRIPLE(310554057U), FORCED_TRIPLE(310646345U),
    FORCED_TRIPLE(311894272U), FORCED_TRIPLE(312683193U), FORCED_TRIPLE(314499804U), FORCED_TRIPLE(314689897U),
    FORCED_TRIPLE(314721319U), FORCED_TRIPLE(316132890U), FORCED_TRIPLE(316465705U), FORCED_TRIPLE(320822347U),
    FORCED_TRIPLE(321733242U), FORCED_TRIPLE(326704208U), FORCED_TRIPLE(327596247U), FORCED_TRIPLE(328123172U),
    FORCED_TRIPLE(328257498U), FORCED_TRIPLE(328998509U), FORCED_TRIPLE(333881266U), FORCED_TRIPLE(334703267U),
    FORCED_TRIPLE(334875138U), FORCED_TRIPLE(336531451U), FORCED_TRIPLE(337493998U), FORCED_TRIPLE(337861034U),
    FORCED_TRIPLE(342331982U), FORCED_TRIPLE(342676068U), FORCED_TRIPLE(347063781U), FORCED_TRIPLE(347697348U),
    FORCED_TRIPLE(347954319U), FORCED_TRIPLE(348162775U), FORCED_TRIPLE(349212913U), FORCED_TRIPLE(349913500U),
    FORCED_TRIPLE(350891529U), FORCED_TRIPLE(351089323U), FORCED_TRIPLE(351826158U), FORCED_TRIPLE(352376244U),
    FORCED_TRIPLE(355941556U), FORCED_TRIPLE(356586657U), FORCED_TRIPLE(356908232U), FORCED_TRIPLE(357912730U),
    FORCED_TRIPLE(358120344U), FORCED_TRIPLE(360819357U), FORCED_TRIPLE(363964804U), FORCED_TRIPLE(365414539U),
    FORCED_TRIPLE(366738474U), { 368714778U, 368714780U, 4U }, FORCED_TRIPLE(370109769U), FORCED_TRIPLE(370963333U),
    FORCED_TRIPLE(372541136U), FORCED_TRIPLE(373458970U), FORCED_TRIPLE(375648658U), FORCED_TRIPLE(376834728U),
    FORCED_TRIPLE(378091745U), FORCED_TRIPLE(379139522U), FORCED_TRIPLE(380619442U), FORCED_TRIPLE(381244231U),
    FORCED_TRIPLE(382357073U), FORCED_TRIPLE(383545479U), { 384401786U, 384401788U, 4U }, FORCED_TRIPLE(385198212U),
    FORCED_TRIPLE(385908194U), FORCED_TRIPLE(386946806U), { 387592175U, 387592177U, 4U }, FORCED_TRIPLE(388679566U),
    FORCED_TRIPLE(388832142U), FORCED_TRIPLE(390331207U), FORCED_TRIPLE(391674495U), FORCED_TRIPLE(391937831U),
    FORCED_TRIPLE(393007921U), FORCED_TRIPLE(393373210U), FORCED_TRIPLE(395956690U), FORCED_TRIPLE(396031670U),
    FORCED_TRIPLE(397076433U), FORCED_TRIPLE(397470601U), FORCED_TRIPLE(398289458U), FORCED_TRIPLE(400512031U),
    FORCED_TRIPLE(400961678U), FORCED_TRIPLE(401994749U), FORCED_TRIPLE(403011589U), FORCED_TRIPLE(403686489U),
    FORCED_TRIPLE(405164439U), FORCED_TRIPLE(406188266U), FORCED_TRIPLE(406617702U), FORCED_TRIPLE(407078327U),
    FORCED_TRIPLE(407892288U), FORCED_TRIPLE(408556863U), FORCED_TRIPLE(409157548U), FORCED_TRIPLE(409981904U),
    FORCED_TRIPLE(412405248U), FORCED_TRIPLE(413057360U), FORCED_TRIPLE(415641482U), FORCED_TRIPLE(418233444U),
    FORCED_TRIPLE(422415656U), FORCED_TRIPLE(423681584U), FORCED_TRIPLE(424370059U), FORCED_TRIPLE(428842285U),
    FORCED_TRIPLE(429719350U), FORCED_TRIPLE(430404908U), FORCED_TRIPLE(432943280U), FORCED_TRIPLE(433578320U),
    FORCED_TRIPLE(434070989U), FORCED_TRIPLE(434620071U), FORCED_TRIPLE(434883243U), { 437953499U, 437953501U, 4U },
    FORCED_TRIPLE(438999751U), FORCED_TRIPLE(439394722U), FORCED_TRIPLE(440113302U), FORCED_TRIPLE(440528509U),
    FORCED_TRIPLE(440650691U), FORCED_TRIPLE(442933544U), FORCED_TRIPLE(443227015U), FORCED_TRIPLE(445091769U),
    FORCED_TRIPLE(445344756U), FORCED_TRIPLE(446195974U), FORCED_TRIPLE(447926901U), FORCED_TRIPLE(449954702U),
    FORCED_TRIPLE(450440014U), FORCED_TRIPLE(451032709U), FORCED_TRIPLE(451080200U), FORCED_TRIPLE(452289957U),
    FORCED_TRIPLE(452435916U), FORCED_TRIPLE(453469451U), FORCED_TRIPLE(453539326U), FORCED_TRIPLE(457749449U),
    FORCED_TRIPLE(458853529U), FORCED_TRIPLE(459628420U), FORCED_TRIPLE(459689580U), FORCED_TRIPLE(461962122U),
    FORCED_TRIPLE(464447721U), FORCED_TRIPLE(465484391U), FORCED_TRIPLE(466303779U), FORCED_TRIPLE(466955362U),
    FORCED_TRIPLE(468958120U), FORCED_TRIPLE(469057449U), FORCED_TRIPLE(470355170U), FORCED_TRIPLE(472263220U), FORCED_TRIPLE(473960916U),
    FORCED_TRIPLE(475346894U), FORCED_TRIPLE(475879516U), FORCED_TRIPLE(478917095U), FORCED_TRIPLE(480397014U),
    FORCED_TRIPLE(480453360U), FORCED_TRIPLE(482085847U), FORCED_TRIPLE(483148290U), FORCED_TRIPLE(485349661U),
    FORCED_TRIPLE(485365407U), FORCED_TRIPLE(486250456U), FORCED_TRIPLE(490486078U), FORCED_TRIPLE(491776857U),
    FORCED_TRIPLE(493320318U), FORCED_TRIPLE(495534280U), FORCED_TRIPLE(498676699U), FORCED_TRIPLE(498784397U),
    FORCED_TRIPLE(499340609U), FORCED_TRIPLE(499786682U)
};
#undef FORCED_TRIPLE

static size_t forced_scan_target(int64_t left_index, int64_t right_index) {
    if (left_index < 0 || left_index >= ROSSER_TABLE_LIMIT) {
        return 0;
    }
    const uint32_t key = (uint32_t)left_index;
    size_t lo = 0;
    size_t hi = sizeof(forced_scan_ranges) / sizeof(forced_scan_ranges[0]);
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2;
        const uint32_t value = forced_scan_ranges[mid].left_gram_index;
        if (value < key) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    const size_t count = sizeof(forced_scan_ranges) / sizeof(forced_scan_ranges[0]);
    if (lo < count && forced_scan_ranges[lo].left_gram_index == key
        && forced_scan_ranges[lo].right_gram_index == right_index) {
        return forced_scan_ranges[lo].required_roots;
    }
    return 0;
}

static GramSample gram_sample_at(int64_t index) {
    const double n = (double)(index > 1 ? index : 2);
    const double rough = TWO_PI * n / log(n);
    double derivative;
    GramSample sample;
    sample.point = gram_point(index, rough, &derivative);
    sample.value = gram_value(sample.point, index);
    sample.index = index;
    return sample;
}

static int good_gram_sample(const GramSample *sample) {
    const int expected_sign = (sample->index & 1) ? -1 : 1;
    return expected_sign * sample->value > 0.0;
}

static int gram_block_has_expected_zeros(const GramSample *left, const GramSample *right) {
    const size_t expected = (size_t)(right->index - left->index);
    Bracket *brackets = NULL;
    size_t capacity = 0;
    int confirmed;
    const size_t found = find_brackets(left->point, right->point, left->value, right->value, expected, &confirmed, &brackets, &capacity, BRACKET_REFINEMENT_PASSES, 0.0, 1);
    free(brackets);
    return confirmed && found == expected;
}

static size_t sure_block_count(int64_t index) {
    const GramSample sample = gram_sample_at(index > 100 ? index - 100 : index);
    const double logarithm = log(sample.point);
    const double brent = 0.0061 * logarithm * logarithm + 0.08 * logarithm;
    const double trudgian = 0.0031 * logarithm * logarithm + 0.11 * logarithm;
    size_t count = (size_t)ceil(fmin(brent, trudgian));
    if (count < 2) {
        count = 2;
    }
    return count;
}

static GramSample certified_range_anchor(uint64_t skipped) {
    const size_t required = 2 * sure_block_count((int64_t)skipped);
    GramSample right = gram_sample_at((int64_t)skipped);
    while (!good_gram_sample(&right)) {
        right = gram_sample_at(right.index + 1);
    }
    GramSample certified_right = right;
    size_t consecutive = 0;
    while (consecutive < required) {
        GramSample next = gram_sample_at(right.index + 1);
        while (!good_gram_sample(&next)) {
            next = gram_sample_at(next.index + 1);
        }
        if (gram_block_has_expected_zeros(&right, &next)) {
            if (consecutive == 0) {
                certified_right = right;
            }
            ++consecutive;
        } else {
            consecutive = 0;
        }
        right = next;
    }
    GramSample left = gram_sample_at((int64_t)skipped - 1);
    while (!good_gram_sample(&left)) {
        left = gram_sample_at(left.index - 1);
    }
    GramSample certified_left = left;
    consecutive = 0;
    while (consecutive < required && left.index > 0) {
        GramSample previous = gram_sample_at(left.index - 1);
        while (!good_gram_sample(&previous)) {
            previous = gram_sample_at(previous.index - 1);
        }
        if (gram_block_has_expected_zeros(&previous, &left)) {
            if (consecutive == 0) {
                certified_left = left;
            }
            ++consecutive;
        } else {
            consecutive = 0;
        }
        left = previous;
    }
    if (consecutive == 0) {
        certified_left = left;
    }
    if (gram_block_has_expected_zeros(&certified_left, &certified_right)) {
        return certified_left;
    }
    if (gram_block_has_expected_zeros(&left, &right)) {
        return left;
    }
    die("could not certify the zero count near a requested index");
    return left;
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 3) {
        fprintf(stderr, "Usage: %s END\n       %s START END\n", argv[0], argv[0]);
        return EXIT_FAILURE;
    }
    const uint64_t start = argc == 3 ? parse_count(argv[1]) : 0;
    const uint64_t end = parse_count(argv[argc - 1]);
    if (start >= end) {
        die("START must be smaller than END");
    }
    const uint64_t wanted = end - start;
    if (end > 500000000ULL) {
        die("runs above 500,000,000 zeros require general Turing/block verification");
    }
#if !defined(_WIN32)
    const long detected_processors = sysconf(_SC_NPROCESSORS_ONLN);
    if (detected_processors > 1) {
        logical_processors = (size_t)detected_processors;
    }
    if (end <= 2000) {
        pool_worker_limit = 2;
    } else if (end <= 20000) {
        pool_worker_limit = 4;
    }
#endif
    handle_stop_signal(SIGINT);
    handle_stop_signal(SIGTERM);
#if defined(SIGHUP)
    handle_stop_signal(SIGHUP);
#endif
    struct timespec started;
    struct timespec finished;
    timespec_get(&started, TIME_UTC);
    const double reserve = sqrt((double)end) + 32.0;
    if (reserve > (double)SIZE_MAX) {
        die("requested count is too large for this computer");
    }
    ensure_terms((size_t)reserve);
    terms_locked = 1;
    RootPipeline root_pipeline = {0};
    root_pipeline.first_output_index = start + 1;
    root_pipeline.last_output_index = end;
    root_pipeline.capacity = wanted < ROOT_BATCH_CAPACITY ? (size_t)wanted : ROOT_BATCH_CAPACITY;
    root_pipeline.dispatch_at = root_pipeline.capacity;
    for (size_t n = 0; n < 2; ++n) {
        root_pipeline.batches[n].allocated = root_pipeline.capacity + 64;
        root_pipeline.batches[n].brackets = malloc(root_pipeline.batches[n].allocated * sizeof(*root_pipeline.batches[n].brackets));
        root_pipeline.batches[n].roots = malloc(root_pipeline.batches[n].allocated * sizeof(*root_pipeline.batches[n].roots));
        if (!root_pipeline.batches[n].brackets
            || !root_pipeline.batches[n].roots) {
            die("not enough memory");
        }
    }
    GramBlockJob fallback_job = {0};
    double previous_derivative;
    double block_left;
    double block_left_z;
    int64_t block_left_index;
    int64_t gram_index;
    uint64_t anchor_count;
    if (start == 0) {
        block_left = gram_point(0, 17.85, &previous_derivative);
        block_left_z = hardy_z_with_angle(block_left, 0.0);
        const double first_left_z = hardy_z(10.0);
        if ((first_left_z < 0.0 && block_left_z > 0.0) || (first_left_z > 0.0 && block_left_z < 0.0)) {
            queue_root(&root_pipeline, 10.0, block_left, first_left_z, block_left_z, 0, 0);
        }
        block_left_index = 0;
        gram_index = 1;
        anchor_count = 0;
    } else {
        const GramSample anchor = certified_range_anchor(start);
        block_left = anchor.point;
        block_left_z = anchor.value;
        block_left_index = anchor.index;
        gram_index = anchor.index + 1;
        anchor_count = (uint64_t)(anchor.index + 1);
        root_pipeline.next_root_index = anchor_count;
        (void)theta_and_derivative(block_left, &previous_derivative);
    }
    const GramSample end_anchor = certified_range_anchor(end);
    root_pipeline.check_height = end_anchor.point;
    root_pipeline.below_check = anchor_count;
    const uint64_t limit = end + 1 - anchor_count;
    const size_t gram_capacity = limit + GRAM_LOOKAHEAD < GRAM_BATCH_CAPACITY ? (size_t)limit + GRAM_LOOKAHEAD : GRAM_BATCH_CAPACITY;
    GramSample *gram_samples = malloc(gram_capacity * sizeof(*gram_samples));
    GramBlockJob *block_jobs = calloc(gram_capacity, sizeof(*block_jobs));
    if (!gram_samples || !block_jobs) {
        die("not enough memory");
    }
    GramLookback lookback = {0};
    lookback.boundaries[0].sample.point = block_left;
    lookback.boundaries[0].sample.value = block_left_z;
    lookback.boundaries[0].sample.index = block_left_index;
    lookback.boundaries[0].roots = root_pipeline.submitted;
    lookback.count = 1;
    root_pipeline.released = root_pipeline.submitted;
    size_t block_extensions = 0;
    double previous_gram = block_left;
    while (root_pipeline.released < limit && stop_signal == 0) {
        uint64_t remaining = limit - root_pipeline.submitted + GRAM_LOOKAHEAD;
        const size_t gram_count = remaining < gram_capacity ? (size_t)remaining : gram_capacity;
        for (size_t n = 0; n < gram_count; ++n) {
            const double step = PI / previous_derivative;
            const double guess = previous_gram + step - step * step / (4.0 * previous_gram * previous_derivative);
            const double gram = gram_point(gram_index, guess, &previous_derivative);
            gram_samples[n].point = gram;
            gram_samples[n].index = gram_index;
            previous_gram = gram;
            ++gram_index;
        }
        complete_root_batch(&root_pipeline);
        evaluate_gram_batch(gram_samples, gram_count);
        size_t job_count = 0;
        GramSample job_left = {block_left, block_left_z, block_left_index};
        for (size_t sample_index = 0; sample_index < gram_count; ++sample_index) {
            const GramSample *sample = &gram_samples[sample_index];
            if (!good_gram_sample(sample)) {
                continue;
            }
            const size_t expected = (size_t)(sample->index - job_left.index);
            const size_t forced_target = forced_scan_target(job_left.index, sample->index);
            if ((expected != 1 || forced_target != 0) && expected <= MAX_GRAM_BLOCK_SPAN) {
                GramBlockJob *job = &block_jobs[job_count++];
                job->left = job_left;
                job->right = *sample;
                job->requested = forced_target != 0 ? forced_target : expected;
            }
            job_left = *sample;
        }
        resolve_gram_blocks(block_jobs, job_count);
        size_t next_job = 0;
        for (size_t sample_index = 0; sample_index < gram_count && root_pipeline.released < limit && stop_signal == 0; ++sample_index) {
            const double gram = gram_samples[sample_index].point;
            const double gram_z = gram_samples[sample_index].value;
            const int64_t current_index = gram_samples[sample_index].index;
            if ((current_index % 1000000) == 0 && root_pipeline.submitted < limit) {
                fprintf(stderr, "progress: Gram index %" PRId64 ", submitted=%" PRIu64 "\n", current_index, root_pipeline.submitted);
            }
            const int expected_sign = (current_index & 1) ? -1 : 1;
            const int is_good = expected_sign * gram_z > 0.0;
            if (!is_good) {
                continue;
            }
            const size_t expected = (size_t)(current_index - block_left_index);
            const size_t forced_target = forced_scan_target(block_left_index, current_index);
            if (expected == 1 && forced_target == 0) {
                if (root_pipeline.submitted < limit) {
                    queue_root(&root_pipeline, block_left, gram, block_left_z, gram_z, 0, 0);
                }
                push_gram_boundary(&lookback, &root_pipeline, gram, gram_z, current_index);
                block_left = gram;
                block_left_z = gram_z;
                block_left_index = current_index;
                continue;
            }
            if (expected > MAX_GRAM_BLOCK_SPAN) {
                fprintf(stderr, "zetanate: could not resolve the Gram block starting at Gram index %" PRId64 "\n", block_left_index);
                die("unresolved Gram block");
            }
            while (next_job < job_count && block_jobs[next_job].right.index < current_index) {
                ++next_job;
            }
            const GramBlockJob *job;
            if (next_job < job_count && block_jobs[next_job].right.index == current_index && block_jobs[next_job].left.index == block_left_index && block_jobs[next_job].found != SIZE_MAX) {
                job = &block_jobs[next_job];
            } else {
                fallback_job.left.point = block_left;
                fallback_job.left.value = block_left_z;
                fallback_job.left.index = block_left_index;
                fallback_job.right = gram_samples[sample_index];
                fallback_job.requested = forced_target != 0 ? forced_target : expected;
                resolve_gram_block(&fallback_job, 1);
                job = &fallback_job;
            }
            const Bracket *brackets = job->brackets;
            const size_t found = job->found;
            const int confirmed = job->confirmed;
            const int deep_refined = job->deep_refined;
            if (forced_target != 0 && found < forced_target) {
                fprintf(stderr, "WARNING: known excess range not fully separated: " "left=%" PRId64 " right=%" PRId64 " found=%zu\n", block_left_index, current_index, found);
                ++block_extensions;
                continue;
            }
            if (!confirmed || found != expected) {
                fprintf(stderr, "Gram anomaly: left=%" PRId64 " right=%" PRId64 " span=%zu found=%zu\n", block_left_index, current_index, expected, found);
                if (found < expected && block_extensions != 0 && block_extensions <= GRAM_LOOKBACK_BLOCKS
                    && resolve_with_held_blocks(&lookback, &root_pipeline, &fallback_job, &gram_samples[sample_index])) {
                    fprintf(stderr, "Gram block merged backward: left=%" PRId64 " right=%" PRId64 " span=%zu found=%zu\n", fallback_job.left.index, current_index, (size_t)(current_index - fallback_job.left.index), fallback_job.found);
                    for (size_t n = 0; n < fallback_job.found && root_pipeline.submitted < limit; ++n) {
                        queue_root(&root_pipeline, fallback_job.brackets[n].lo, fallback_job.brackets[n].hi, fallback_job.brackets[n].zlo, fallback_job.brackets[n].zhi, 1, fallback_job.brackets[n].accurate_values);
                    }
                } else {
                    ++block_extensions;
                    continue;
                }
            } else {
                for (size_t n = 0; n < found && root_pipeline.submitted < limit; ++n) {
                    queue_root(&root_pipeline, brackets[n].lo, brackets[n].hi, brackets[n].zlo, brackets[n].zhi, deep_refined, brackets[n].accurate_values);
                }
            }
            push_gram_boundary(&lookback, &root_pipeline, gram, gram_z, current_index);
            block_left = gram;
            block_left_z = gram_z;
            block_left_index = current_index;
            block_extensions = 0;
        }
    }
    const int stopped = root_pipeline.released < limit;
    if (stopped) {
        complete_root_batch(&root_pipeline);
    } else {
        finish_root_pipeline(&root_pipeline);
        if (root_pipeline.emitted != wanted) {
            die("range accounting produced the wrong number of zeros");
        }
        if (root_pipeline.below_check != (uint64_t)(end_anchor.index + 1)) {
            fprintf(stderr, "zetanate: found %" PRIu64 " zeros below Gram point %" PRId64 " instead of %" PRId64 "\n", root_pipeline.below_check, end_anchor.index, end_anchor.index + 1);
            die("the zero count at the end of the range is wrong, so the printed list is not reliable");
        }
    }
    flush_output();
    if (fflush(stdout) == EOF) {
        die("could not write the zero list");
    }
    timespec_get(&finished, TIME_UTC);
    const double seconds = elapsed_seconds(started, finished);
    if (stopped) {
        const uint64_t last = start + root_pipeline.emitted;
        if (last < end) {
            fprintf(stderr, "Stopped early after zero %" PRIu64 ". To continue, append the output of: %s %" PRIu64 " %" PRIu64 "\n", last, argv[0], last, end);
        } else {
            fprintf(stderr, "Stopped before the final count check.\n");
        }
    }
    fprintf(stderr, "Computed %" PRIu64 " zeros in %.8f seconds (%.0f zeros per second).\n", root_pipeline.emitted, seconds, (double)root_pipeline.emitted / seconds);
#if !defined(_WIN32)
    destroy_worker_pool();
#endif
    for (size_t n = 0; n < gram_capacity; ++n) {
        free(block_jobs[n].brackets);
    }
    free(block_jobs);
    free(fallback_job.brackets);
    free(gram_samples);
    for (size_t n = 0; n < 2; ++n) {
        free(root_pipeline.batches[n].roots);
        free(root_pipeline.batches[n].brackets);
    }
    free(accurate_log_tails);
    free(inv_sqrt_terms);
    free(log_term_tails);
    free(log_terms);
    return stopped ? 128 + (int)stop_signal : EXIT_SUCCESS;
}
