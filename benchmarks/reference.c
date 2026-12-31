#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <inttypes.h>

typedef uint64_t U;
typedef struct { U value, mask; } Answer;
typedef struct { U weight, profit, bit, min_remaining; } Item;
typedef struct { U n, capacity; Item *items; Answer free; } Budget;
typedef struct { U n, k, *order, *diagonal, *pairs; } Basket;

static U ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (U)ts.tv_sec * 1000000000 + ts.tv_nsec;
}

static void basket(const Basket *p, U start, U need, U sum, U chosen, Answer *best) {
    if (!need) { *best = (Answer){sum, chosen}; return; }
    for (U i = start; i <= p->n - need; ++i) {
        if (sum + need * p->diagonal[i] >= best->value) break;
        U cost = sum + p->diagonal[i];
        for (U bits = chosen; bits; bits &= bits - 1)
            cost += p->pairs[i * p->n + __builtin_ctzll(bits)];
        if (cost < best->value) {
            U next = chosen | (UINT64_C(1) << i);
            if (need == 1) *best = (Answer){cost, next};
            else basket(p, i+1, need-1, cost, next, best);
        }
    }
}

static void budget(const Item *items, U n, U capacity, Answer current, Answer *best) {
    for (U i = 0; i < n; ++i) {
        if (capacity < items[i].min_remaining) return;
        U room = capacity, value = current.value, mask = current.mask;
        U j = i;
        while (j < n && items[j].weight <= room) {
            room -= items[j].weight;
            value += items[j].profit;
            mask |= items[j].bit;
            ++j;
        }
        if (value > best->value) *best = (Answer){value, mask};
        if (j == n || room * items[j].profit < (best->value-value+1)*items[j].weight)
            return;
        if (items[i].weight <= capacity) {
            Answer next = {current.value + items[i].profit, current.mask | items[i].bit};
            budget(items+i+1, n-i-1, capacity-items[i].weight, next, best);
        }
    }
}

static U read_u(void) {
    U x;
    if (scanf("%"SCNu64, &x) != 1) exit(2);
    return x;
}

static U *array(U n) {
    U *x = calloc(n, sizeof(U));
    for (U i = 0; i < n; ++i) x[i] = read_u();
    return x;
}

static void report(const char *name, U elapsed, U repeat, const Answer *out, U n) {
    printf("%s %"PRIu64" %"PRIu64, name, elapsed, repeat);
    for (U i = 0; i < n; ++i) printf(" %"PRIu64" %"PRIu64, out[i].value, out[i].mask);
    puts("");
}

int main(void) {
    U months = read_u(), years = read_u();
    Basket *m = calloc(months, sizeof(*m));
    Budget *y = calloc(years, sizeof(*y));
    Answer *out = calloc(months + years, sizeof(*out));
    for (U i = 0; i < months; ++i) {
        U n = read_u();
        m[i].n = n;
        m[i].k = read_u();
        m[i].order = array(n);
        m[i].diagonal = array(n);
        m[i].pairs = array(n*n);
    }
    for (U i = 0; i < years; ++i) {
        y[i].n = read_u();
        y[i].capacity = read_u();
        y[i].free.value = read_u();
        y[i].free.mask = read_u();
        y[i].items = calloc(y[i].n, sizeof(Item));
        for (U j = 0; j < y[i].n; ++j) {
            Item *t = y[i].items+j;
            t->weight = read_u();
            t->profit = read_u();
            t->bit = read_u();
        }
        U min_remaining = UINT64_MAX;
        for (U j = y[i].n; j > 0; --j) {
            Item *t = y[i].items+j-1;
            if (t->weight < min_remaining) min_remaining = t->weight;
            t->min_remaining = min_remaining;
        }
    }
    for (int r = 0; r < 10; ++r) {
        U begin = ns();
        for (int pass = 0; pass < 8; ++pass) {
            for (U i = 0; i < months; ++i) {
                Answer ans = {UINT64_MAX, 0};
                basket(m+i, 0, m[i].k, 0, 0, &ans);
                U mask = 0;
                for (U b = ans.mask; b; b &= b-1)
                    mask |= UINT64_C(1) << m[i].order[__builtin_ctzll(b)];
                out[i] = (Answer){ans.value, mask};
            }
            __asm__ volatile("" : : "r"(out) : "memory");
        }
        report("monthly", ns()-begin, 8, out, months);
    }
    for (int r = 0; r < 10; ++r) {
        U begin = ns();
        for (int pass = 0; pass < 512; ++pass) {
            for (U i = 0; i < years; ++i) {
                Answer ans = y[i].free;
                budget(y[i].items, y[i].n, y[i].capacity, ans, &ans);
                out[i] = ans;
            }
            __asm__ volatile("" : : "r"(out) : "memory");
        }
        report("annual", ns()-begin, 512, out, years);
    }
    for (U i = 0; i < months; ++i) {
        free(m[i].order);
        free(m[i].diagonal);
        free(m[i].pairs);
    }
    for (U i = 0; i < years; ++i) free(y[i].items);
    free(m);
    free(y);
    free(out);
}
