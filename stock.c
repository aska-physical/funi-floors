/* Exact cutting stock with mixed-radix demand states, as in stock.py. */
#include "stock.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_PIECES = 128, MAX_STATES = 8192 };

typedef struct {
    int32_t length, count, stride;
} Item;

typedef struct {
    int64_t cost;
    int32_t length, count, bar, next;
} Choice;

typedef struct {
    Item items[MAX_PIECES];
    int32_t kerf, price6, price12;
    Choice *table;
} Order;

static int32_t quantity(int32_t state, Item item) {
    return (state / item.stride) % (item.count + 1);
}

static int better(Choice a, Choice b) {
    if (a.cost != b.cost) return a.cost < b.cost;
    if (a.length != b.length) return a.length < b.length;
    return a.count < b.count;
}

/* Enumerate the next bar from long to short. Subtracting a digit's stride
 * leaves every lower digit unchanged. The first available cut is mandatory,
 * so every leaf looks up a strictly smaller, already solved demand. */
static void patterns(const Order *order, int types, int32_t rest, int32_t used, Choice *best) {
    if (types > 0) {
        Item item = order->items[types - 1];
        int32_t have = quantity(rest, item);
        int32_t width = item.length + order->kerf;
        int32_t fit = (12000 - used) / width;
        int32_t required = have && used == -order->kerf;
        for (int32_t n = have < fit ? have : fit; n >= required; --n) {
            patterns(order, types - 1, rest - n * item.stride, used + n * width, best);
        }
        return;
    }

    int small = used <= 6000 && order->price6 <= order->price12;
    Choice candidate = order->table[rest];
    candidate.next = rest;
    candidate.bar = small ? 6000 : 12000;
    candidate.cost += small ? order->price6 : order->price12;
    candidate.length += candidate.bar;
    ++candidate.count;
    if (better(candidate, *best)) *best = candidate;
}

int64_t stock_optimize(const int32_t *pieces, size_t n, int32_t kerf,
                       int32_t price6, int32_t price12, int32_t *starts, int32_t *cuts) {
    if (n > MAX_PIECES || (n && (!pieces || !starts || !cuts)) || kerf < 0 || kerf > 12000 ||
        price6 < 1 || price6 > 1000000000 || price12 < 1 || price12 > 1000000000)
        return -1;
    if (!n) return 0;

    Order order = {.kerf = kerf, .price6 = price6, .price12 = price12};
    Item *items = order.items;
    int types = 0;
    for (size_t i = 0; i < n; ++i) {
        if (pieces[i] < 1 || pieces[i] > 12000) return -1;
        int j = 0;
        while (j < types && items[j].length < pieces[i]) ++j;
        if (j == types || items[j].length != pieces[i]) {
            memmove(items + j + 1, items + j, (types - j) * sizeof(Item));
            items[j] = (Item){.length = pieces[i]};
            ++types;
        }
        ++items[j].count;
    }

    /* The cap bounds recursion to 13 levels. At most 128 bars contribute
     * to a score, so purchased mm fit in int32_t and cents in int64_t. */
    int32_t states = 1;
    for (int i = 0; i < types; ++i) {
        items[i].stride = states;
        states *= items[i].count + 1;
        if (states > MAX_STATES) return -1;
    }
    Choice *table = calloc(states, sizeof(Choice));
    if (!table) return -2;
    order.table = table;
    for (int32_t s = 1; s < states; ++s) {
        table[s].cost = INT64_MAX;
        patterns(&order, types, s, -kerf, table + s);
    }

    memset(starts, 0, n * sizeof(*starts));
    size_t pos = 0;
    for (int32_t s = states - 1; s; s = table[s].next) {
        starts[pos] = table[s].bar;
        int32_t pattern = s - table[s].next;
        for (int i = types - 1; i >= 0; --i) {
            int32_t count = quantity(pattern, items[i]);
            while (count-- > 0) cuts[pos++] = items[i].length;
        }
    }
    int64_t cost = table[states - 1].cost;
    free(table);
    return cost;
}
