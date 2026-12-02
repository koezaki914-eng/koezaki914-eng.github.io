#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <windows.h>

#define TRIALS 7
#define STRIDE 16
#define TARGET_ACCESSES 16777216ULL

static volatile uint64_t checksum_sink = 0;

static uint32_t next_random(uint32_t *state) {
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

static uint64_t run_pattern(int mode, const volatile uint32_t *data,
                            const uint32_t *order, size_t n, size_t repeats) {
    uint64_t sum = 0;

    for (size_t r = 0; r < repeats; r++) {
        if (mode == 0) {             // Sequential
            for (size_t i = 0; i < n; i++) {
                sum += data[i];
            }
        } else if (mode == 1) {      // Strided
            for (size_t offset = 0; offset < STRIDE; offset++) {
                for (size_t i = offset; i < n; i += STRIDE) {
                    sum += data[i];
                }
            }
        } else {                     // Random
            for (size_t i = 0; i < n; i++) {
                sum += data[order[i]];
            }
        }
    }
    return sum;
}

static double median(const double values[TRIALS]) {
    double a[TRIALS];
    for (int i = 0; i < TRIALS; i++) a[i] = values[i];

    for (int i = 1; i < TRIALS; i++) {
        double x = a[i];
        int j = i - 1;
        while (j >= 0 && a[j] > x) {
            a[j + 1] = a[j];
            j--;
        }
        a[j + 1] = x;
    }
    return a[TRIALS / 2];
}

int main(void) {
    const size_t sizes_kib[] = {
        4, 16, 32, 64, 256, 1024, 4096, 8192, 16384, 32768, 65536
    };
    const size_t count = sizeof sizes_kib / sizeof sizes_kib[0];
    const char *names[] = {"Sequential", "Strided", "Random"};

    LARGE_INTEGER frequency, start, end;
    if (!QueryPerformanceFrequency(&frequency) || frequency.QuadPart == 0) {
        fprintf(stderr, "Timer initialization failed.\n");
        return 1;
    }

    FILE *raw = fopen("raw_results.csv", "w");
    FILE *summary = fopen("median_results.csv", "w");
    if (raw == NULL || summary == NULL) {
        fprintf(stderr, "Could not create CSV files.\n");
        if (raw) fclose(raw);
        if (summary) fclose(summary);
        return 1;
    }
    fprintf(raw, "array_kib,pattern,trial,elapsed_ms,ns_per_access,checksum\n");
    fprintf(summary, "array_kib,sequential_ns,strided_ns,random_ns\n");

    printf("Each pattern: %llu reads per trial; %d trials.\n",
           (unsigned long long)TARGET_ACCESSES, TRIALS);
    printf("Results are in nanoseconds per array read (ns/access).\n\n");

    for (size_t k = 0; k < count; k++) {
        size_t n = sizes_kib[k] * 1024 / sizeof(uint32_t);
        size_t repeats = (size_t)(TARGET_ACCESSES / n);
        uint32_t *arr = malloc(n * sizeof *arr);
        uint32_t *order = malloc(n * sizeof *order);

        if (arr == NULL || order == NULL) {
            fprintf(stderr, "Allocation failed at %zu KiB.\n", sizes_kib[k]);
            free(arr);
            free(order);
            fclose(raw);
            fclose(summary);
            return 1;
        }

        for (size_t i = 0; i < n; i++) {
            arr[i] = (uint32_t)(i % 256);
            order[i] = (uint32_t)i;
        }

        // Fisher-Yates shuffle, outside the timed region
        uint32_t state = 2463534242u;
        for (size_t i = n - 1; i > 0; i--) {
            size_t j = next_random(&state) % (i + 1);
            uint32_t tmp = order[i];
            order[i] = order[j];
            order[j] = tmp;
        }

        const volatile uint32_t *data = arr;
        double measured[3][TRIALS];
        uint64_t expected = (TARGET_ACCESSES / 2) * 255;

        // Warm up before measurement
        for (int mode = 0; mode < 3; mode++) {
            checksum_sink ^= run_pattern(mode, data, order, n, 1);
        }

        for (int trial = 0; trial < TRIALS; trial++) {
            // Rotate pattern order between trials
            for (int step = 0; step < 3; step++) {
                int mode = (trial + step) % 3;

                QueryPerformanceCounter(&start);
                uint64_t sum = run_pattern(mode, data, order, n, repeats);
                QueryPerformanceCounter(&end);

                double elapsed_ms = 1000.0 *
                    (double)(end.QuadPart - start.QuadPart) /
                    (double)frequency.QuadPart;
                double ns_per_access = elapsed_ms * 1000000.0 /
                    (double)TARGET_ACCESSES;
                measured[mode][trial] = ns_per_access;
                checksum_sink ^= sum;

                if (sum != expected) {
                    fprintf(stderr, "Checksum mismatch at %zu KiB!\n", sizes_kib[k]);
                    free(arr);
                    free(order);
                    fclose(raw);
                    fclose(summary);
                    return 1;
                }

                fprintf(raw, "%zu,%s,%d,%.6f,%.6f,%" PRIu64 "\n",
                        sizes_kib[k], names[mode], trial + 1,
                        elapsed_ms, ns_per_access, sum);
            }
        }

        double a = median(measured[0]);
        double b = median(measured[1]);
        double c = median(measured[2]);

        printf("%6zu KiB: Seq %7.3f | Stride %7.3f | Random %7.3f\n",
               sizes_kib[k], a, b, c);
        fprintf(summary, "%zu,%.6f,%.6f,%.6f\n",
                sizes_kib[k], a, b, c);

        free(order);
        free(arr);
    }

    fclose(raw);
    fclose(summary);
    printf("\nSaved: raw_results.csv and median_results.csv\n");
    return 0;
}