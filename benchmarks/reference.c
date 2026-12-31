#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdint.h>
#include <time.h>

enum { W = 512, H = 1024 };
static double data[H][W];

static uint64_t ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t) ts.tv_sec * 1000000000 + ts.tv_nsec;
}

static void pivot(double *restrict p, double (*restrict rows)[W], int count, int j, double inv) {
    for (int i = 0; i < count; ++i) {
        double f = rows[i][j];
        if (f == 0) continue;
        for (int k = 0; k < W; ++k) rows[i][k] -= f * p[k];
        rows[i][j] = -f * inv;
    }
}

int main(void) {
    for (int run = 0; run < 10; ++run) {
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j)
                data[i][j] = i > 0 && i < 65 && j < 64 ? i == j+1 :
                    (i*31+j*17+i*j*13)%101-50;
        uint64_t start = ns();
        for (int j = 0; j < 64; ++j) {
            int i = j+1;
            double *p = data[i], inv = 1.0/p[j];
            p[j] = 1;
            for (int k = 0; k < W; ++k) p[k] *= inv;
            pivot(p, data, i, j, inv);
            pivot(p, data+i+1, H-i-1, j, inv);
        }
        uint64_t elapsed = ns()-start;
        long long sum = 0;
        for (int i = 0; i < H; ++i)
            for (int j = 0; j < W; ++j)
                sum += (long long)data[i][j]*((i*W+j)%997+1);
        printf("%llu %lld\n", (unsigned long long)elapsed, sum);
    }
}
