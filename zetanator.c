/*
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#include <errno.h>
#include <inttypes.h>
#include <math.h>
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
#ifndef SLOPE_PHASE_HEIGHT
#define SLOPE_PHASE_HEIGHT 4.0e7
#endif

typedef struct {
    double lo;
    double hi;
    double zlo;
    double zhi;
} Bracket;

typedef struct {
    Bracket *brackets;
    double *roots;
    size_t count;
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
static size_t terms_length;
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

static double fast_cos_split(double high, double low) {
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
__attribute__((optimize("no-fast-math")))
#endif
static double hardy_z_accurate(double t) {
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
    const long double extended_two_pi = 2.0L * extended_pi;
    const long double angle = 0.5L * extended_t * logl(extended_t / extended_two_pi) - 0.5L * extended_t - extended_pi / 8.0L + inverse * tail;
    const long double extended_tau = extended_t / extended_two_pi;
    const long double extended_alpha = sqrtl(extended_tau);
    const double tau = (double)extended_tau;
    const double alpha = (double)extended_alpha;
    const size_t count = (size_t)alpha;
    ensure_terms(count);
    long double sum = 0.0L;
    for (size_t n = 0; n < count; ++n) {
        const long double value = (long double)(n + 1);
        sum += cosl(angle - extended_t * logl(value)) / sqrtl(value);
    }
    const long double remainder = (1.0L / sqrtl(extended_alpha)) * correction(alpha - (double)count, tau);
    return (double)(2.0L * sum + ((count & 1U) ? remainder : -remainder));
}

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

#if !defined(_WIN32)
static void evaluate_gram_work(void *argument, size_t begin, size_t end) {
    GramSample *samples = argument;
    for (size_t n = begin; n < end; ++n) {
        GramSample *sample = &samples[n];
        sample->value = hardy_z_with_angle(sample->point, (double)sample->index * PI);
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
        samples[n].value = hardy_z_with_angle(samples[n].point, (double)samples[n].index * PI);
    }
}

static double refine_root_with_mode(double left, double right, double left_z, double right_z, int accurate, double *slope) {
    double a = left;
    double b = right;
    double c = right;
    double fa = accurate ? hardy_z_accurate(left) : left_z;
    double fb = accurate ? hardy_z_accurate(right) : right_z;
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

static double refine_root(double left, double right, double left_z, double right_z) {
    double slope;
    const double root = refine_root_with_mode(left, right, left_z, right_z, 0, &slope);
    (void)slope;
    if (root >= EXTENDED_PHASE_HEIGHT && right - left < 0.08) {
        return refine_root_with_mode(left, right, left_z, right_z, 1, &slope);
    }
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
        const double root = refine_root(bracket->lo, bracket->hi, bracket->zlo, bracket->zhi);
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
        const double root = refine_root(bracket->lo, bracket->hi, bracket->zlo, bracket->zhi);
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

static void dispatch_root_batch(RootPipeline *pipeline) {
    RootBatch *batch = &pipeline->batches[pipeline->active];
#if !defined(_WIN32)
    if (batch->count >= 128 && logical_processors > 1) {
        complete_root_batch(pipeline);
        const size_t index = pipeline->active;
        start_worker_pool(refine_root_work, batch, batch->count, ROOT_WORK_CHUNK);
        pipeline->running = index;
        pipeline->has_running = 1;
        pipeline->active ^= 1U;
        return;
    }
#endif
    refine_root_batch(batch, 0);
    emit_root_batch(pipeline, pipeline->active);
}

static void finish_root_pipeline(RootPipeline *pipeline) {
    complete_root_batch(pipeline);
    RootBatch *batch = &pipeline->batches[pipeline->active];
    if (batch->count != 0) {
        refine_root_batch(batch, 0);
        emit_root_batch(pipeline, pipeline->active);
    }
}

static void queue_root(RootPipeline *pipeline, double lo, double hi, double zlo, double zhi) {
    RootBatch *batch = &pipeline->batches[pipeline->active];
    Bracket *root = &batch->brackets[batch->count++];
    root->lo = lo;
    root->hi = hi;
    root->zlo = zlo;
    root->zhi = zhi;
    ++pipeline->submitted;
    if (batch->count == pipeline->capacity) {
        dispatch_root_batch(pipeline);
    }
}

static size_t find_brackets(double left, double right, double left_z, double right_z, size_t expected, Bracket **brackets, size_t *capacity) {
    if (expected == 0) {
        return 0;
    }
    size_t pieces;
    if (expected == 1) {
        pieces = 8;
    } else {
        if (expected > SIZE_MAX / 2) {
            die("Gram block is too large");
        }
        pieces = expected * 2;
        if (pieces < 4) {
            pieces = 4;
        }
    }
    for (size_t pass = 0; pass < BRACKET_REFINEMENT_PASSES; ++pass) {
        if (*capacity < pieces) {
            Bracket *new_brackets = realloc(*brackets, pieces * sizeof(**brackets));
            if (!new_brackets) {
                die("not enough memory");
            }
            *brackets = new_brackets;
            *capacity = pieces;
        }
        size_t found = 0;
        double previous_t = left;
        double previous_z = left_z;
        for (size_t piece = 1; piece <= pieces; ++piece) {
            const double t = left + (right - left) * (double)piece / (double)pieces;
            const double z = piece == pieces ? right_z : hardy_z(t);
            if ((previous_z < 0.0 && z > 0.0) || (previous_z > 0.0 && z < 0.0)) {
                (*brackets)[found].lo = previous_t;
                (*brackets)[found].hi = t;
                (*brackets)[found].zlo = previous_z;
                (*brackets)[found].zhi = z;
                ++found;
            }
            previous_t = t;
            previous_z = z;
        }
        if (found >= expected) {
            return found;
        }
        if (pass + 1 == BRACKET_REFINEMENT_PASSES) {
            return found;
        }
        if (pieces > SIZE_MAX / 2) {
            die("bracket subdivision overflow");
        }
        pieces *= 2;
    }
    return 0;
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

/*
 * Gram intervals whose first interval contains three zeros. These agree with the published
 * Rosser-exception data used by mpmath through 400 million. The 78 entries from 400 million to 500
 * million match the count in Table 7 (type 2, n/10^8 = 4) of van de Lune, te Riele, and Winter,
 * Math. Comp. 46 (1986), 667--681.
 */
static const uint32_t single_interval_scan_indices[] = {
    30930926U, 49624540U, 55221453U, 56948779U, 69784843U, 79545240U, 79652247U, 83689522U,
    87947596U, 100316551U, 106941327U, 107532016U, 111885253U, 121424391U, 121692931U, 121934170U,
    122612848U, 128710277U, 129398902U, 130461096U, 131331947U, 137334071U, 138799471U, 145402379U,
    146130245U, 147896099U, 152863168U, 153522726U, 155171524U, 157260686U, 158298484U, 160369050U,
    164198113U, 164880228U, 170704879U, 172000992U, 173737613U, 176870843U, 177332732U, 177902861U,
    181233726U, 182223559U, 191116404U, 191165599U, 195916548U, 196395160U, 197889882U, 201030605U,
    201184290U, 202762875U, 202860957U, 203832577U, 207159767U, 207167343U, 207482539U, 207669540U,
    208110027U, 209513826U, 215170600U, 215881039U, 216274604U, 216957120U, 218803557U, 219830062U,
    223907076U, 228006442U, 228984552U, 229140285U, 232838062U, 234389088U, 236962876U, 240221306U,
    241743684U, 243780200U, 244691224U, 246450176U, 252442157U, 252904231U, 255285971U, 259298045U,
    263681743U, 266628044U, 267388404U, 267441672U, 267554907U, 270997583U, 272096378U, 274190881U,
    275297429U, 275545476U, 275898479U, 277447310U, 279059657U, 279259144U, 279513636U, 279849069U,
    281449425U, 281507953U, 282547093U, 283120963U, 284764535U, 286172639U, 287222172U, 287235534U,
    287304861U, 287872422U, 288766615U, 290122963U, 291426141U, 292810353U, 293109861U, 293398054U,
    294134426U, 295367141U, 297834111U, 299099969U, 300746958U, 303497445U, 304165344U, 304790218U,
    306785996U, 307051443U, 307481539U, 308605569U, 309237610U, 310554057U, 310646345U, 311894272U,
    312683193U, 314499804U, 314689897U, 314721319U, 316132890U, 316465705U, 320822347U, 321733242U,
    326704208U, 327596247U, 328123172U, 328257498U, 328998509U, 333881266U, 334703267U, 334875138U,
    336531451U, 337493998U, 337861034U, 342331982U, 342676068U, 347063781U, 347697348U, 347954319U,
    348162775U, 349212913U, 349913500U, 350891529U, 351089323U, 351826158U, 352376244U, 355941556U,
    356586657U, 356908232U, 357912730U, 358120344U, 360819357U, 363964804U, 365414539U, 366738474U,
    370109769U, 370963333U, 372541136U, 373458970U, 375648658U, 376834728U, 378091745U, 379139522U,
    380619442U, 381244231U, 382357073U, 383545479U, 385198212U, 385908194U, 386946806U, 388679566U,
    388832142U, 390331207U, 391674495U, 391937831U, 393007921U, 393373210U, 395956690U, 396031670U,
    397076433U, 397470601U, 398289458U,
    400512031U, 400961678U, 401994749U, 403011589U, 403686489U, 405164439U, 406188266U,
    406617702U, 407078327U, 407892288U, 408556863U, 409157548U, 409981904U, 412405248U,
    413057360U, 415641482U, 418233444U, 422415656U, 423681584U, 424370059U, 428842285U,
    429719350U, 430404908U, 432943280U, 433578320U, 434070989U, 434620071U, 434883243U,
    438999751U, 439394722U, 440113302U, 440528509U, 440650691U, 442933544U, 443227015U,
    445091769U, 445344756U, 446195974U, 447926901U, 449954702U, 450440014U, 451032709U,
    451080200U, 452289957U, 452435916U, 453469451U, 453539326U, 457749449U, 458853529U,
    459628420U, 459689580U, 461962122U, 464447721U, 465484391U, 466303779U, 466955362U,
    468958120U, 470355170U, 472263220U, 473960916U, 475346894U, 475879516U, 478917095U,
    480397014U, 480453360U, 482085847U, 483148290U, 485349661U, 485365407U, 486250456U,
    490486078U, 491776857U, 493320318U, 495534280U, 498676699U, 498784397U, 499340609U,
    499786682U
};

static int needs_single_interval_scan(int64_t left_index, int64_t right_index) {
    if (right_index != left_index + 1) {
        return 0;
    }
    if (left_index < 0 || left_index >= ROSSER_TABLE_LIMIT) {
        return 0;
    }
    const uint32_t key = (uint32_t)left_index;
    size_t lo = 0;
    size_t hi = sizeof(single_interval_scan_indices) / sizeof(single_interval_scan_indices[0]);
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2;
        const uint32_t value = single_interval_scan_indices[mid];
        if (value < key) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    const size_t count = sizeof(single_interval_scan_indices) / sizeof(single_interval_scan_indices[0]);
    return lo < count && single_interval_scan_indices[lo] == key;
}

static GramSample gram_sample_at(int64_t index) {
    const double n = (double)(index > 1 ? index : 2);
    const double rough = TWO_PI * n / log(n);
    double derivative;
    GramSample sample;
    sample.point = gram_point(index, rough, &derivative);
    sample.value = hardy_z_with_angle(sample.point, (double)index * PI);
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
    const size_t found = find_brackets(left->point, right->point, left->value, right->value, expected, &brackets, &capacity);
    free(brackets);
    return found >= expected;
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
    while (consecutive < required) {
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
    if (gram_block_has_expected_zeros(&certified_left, &certified_right)) {
        return certified_left;
    }
    if (gram_block_has_expected_zeros(&left, &right)) {
        return left;
    }
    die("could not certify the requested range anchor");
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
    for (size_t n = 0; n < 2; ++n) {
        root_pipeline.batches[n].brackets = malloc(root_pipeline.capacity * sizeof(*root_pipeline.batches[n].brackets));
        root_pipeline.batches[n].roots = malloc(root_pipeline.capacity * sizeof(*root_pipeline.batches[n].roots));
        if (!root_pipeline.batches[n].brackets
            || !root_pipeline.batches[n].roots) {
            die("not enough memory");
        }
    }
    Bracket *brackets = NULL;
    size_t bracket_capacity = 0;
    const size_t gram_capacity = wanted < GRAM_BATCH_CAPACITY ? (size_t)wanted : GRAM_BATCH_CAPACITY;
    GramSample *gram_samples = malloc(gram_capacity * sizeof(*gram_samples));
    if (!gram_samples) {
        die("not enough memory");
    }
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
            queue_root(&root_pipeline, 10.0, block_left, first_left_z, block_left_z);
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
    double previous_gram = block_left;
    size_t rosser_surplus = 0;
    while (anchor_count + root_pipeline.submitted < end) {
        uint64_t remaining = end - anchor_count - root_pipeline.submitted;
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
        for (size_t sample_index = 0; sample_index < gram_count && anchor_count + root_pipeline.submitted < end; ++sample_index) {
            const double gram = gram_samples[sample_index].point;
            const double gram_z = gram_samples[sample_index].value;
            const int64_t current_index = gram_samples[sample_index].index;
            if ((current_index % 1000000) == 0) {
                fprintf(stderr, "progress: Gram index %" PRId64 ", submitted=%" PRIu64 "\n", current_index, root_pipeline.submitted);
            }
            const int expected_sign = (current_index & 1) ? -1 : 1;
            const int is_good = expected_sign * gram_z > 0.0;
            if (!is_good) {
                continue;
            }
            const size_t expected = (size_t)(current_index - block_left_index);
            const int known_triple_interval = rosser_surplus == 0 && expected == 1 && needs_single_interval_scan(block_left_index, current_index);
            if (expected == 1 && rosser_surplus == 0 && !known_triple_interval) {
                queue_root(&root_pipeline, block_left, gram, block_left_z, gram_z);
                block_left = gram;
                block_left_z = gram_z;
                block_left_index = current_index;
                continue;
            }
            const size_t adjusted_expected = expected > rosser_surplus ? expected - rosser_surplus : 0;
            const size_t search_target = known_triple_interval ? 3 : adjusted_expected;
            const size_t requested_brackets = search_target != 0 ? search_target : 1;
            const size_t found = find_brackets(block_left, gram, block_left_z, gram_z, requested_brackets, &brackets, &bracket_capacity);
            if (known_triple_interval && found < 3) {
                fprintf(stderr, "WARNING: known triple interval not fully separated: " "left=%" PRId64 " right=%" PRId64 " found=%zu\n", block_left_index, current_index, found);
                continue;
            }
            if (found != search_target) {
                fprintf(stderr, "Gram anomaly: left=%" PRId64 " right=%" PRId64 " span=%zu found=%zu\n", block_left_index, current_index, expected, found);
                continue;
            }
            for (size_t n = 0; n < found && anchor_count + root_pipeline.submitted < end; ++n) {
                queue_root(&root_pipeline, brackets[n].lo, brackets[n].hi, brackets[n].zlo, brackets[n].zhi);
            }
            if (found >= expected) {
                rosser_surplus += found - expected;
            } else {
                const size_t consumed = expected - found;
                if (consumed > rosser_surplus) {
                    die("Rosser-exception accounting underflow");
                }
                rosser_surplus -= consumed;
            }
            block_left = gram;
            block_left_z = gram_z;
            block_left_index = current_index;
        }
    }
    finish_root_pipeline(&root_pipeline);
    if (root_pipeline.emitted != wanted) {
        die("range accounting produced the wrong number of zeros");
    }
    flush_output();
    if (fflush(stdout) == EOF) {
        free(brackets);
        die("could not write the zero list");
    }
    timespec_get(&finished, TIME_UTC);
    const double seconds = elapsed_seconds(started, finished);
    fprintf(stderr, "Computed %" PRIu64 " zeros in %.8f seconds (%.0f zeros per second).\n", root_pipeline.emitted, seconds, (double)root_pipeline.emitted / seconds);
#if !defined(_WIN32)
    destroy_worker_pool();
#endif
    free(brackets);
    free(gram_samples);
    for (size_t n = 0; n < 2; ++n) {
        free(root_pipeline.batches[n].roots);
        free(root_pipeline.batches[n].brackets);
    }
    free(inv_sqrt_terms);
    free(log_term_tails);
    free(log_terms);
    return EXIT_SUCCESS;
}
