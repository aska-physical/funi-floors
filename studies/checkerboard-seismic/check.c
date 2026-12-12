/* Streaming recognizer for the two canonical JSON certificates.
   Only the case selector can affect the model. No input products. */
#include "rational.h"

static void literal(const char *s)
{
    while (*s)
        need(getchar() == *s++);
}

static I integer(int delimiter)
{
    int c = getchar(), negative = c == '-';
    if (negative)
        c = getchar();
    if (c == '0') {
        need(!negative && getchar() == delimiter);
        return 0;
    }
    need(c >= '1' && c <= '9');
    I value = 0;
    do {
        int digit = c - '0';
        value = checked_add(checked_mul(value, 10), negative ? -digit : digit);
        c = getchar();
    } while (c >= '0' && c <= '9');
    need(c == delimiter);
    return value;
}

static void field(const char *name, Q expected)
{
    literal(",\n\"");
    literal(name);
    literal("\":[");
    I n = integer(',');
    I d = integer(']');
    if (n != expected.n || d != expected.d)
        fprintf(stderr, "Mismatch in %s\n", name);
    need(n == expected.n && d == expected.d);
}

static void named(const char *prefix, const char *suffix, Q value)
{
    char key[80];
    int size = snprintf(key, sizeof key, "%s_%s", prefix, suffix);
    need(size > 0 && (size_t)size < sizeof key);
    field(key, value);
}

/* Consecutive rational bounds on a positive, non-square radical. */
typedef struct { Q lo, hi; } Cell;

static Cell root_cell(Q squared, I scale)
{
    I a = 0, b = checked_mul(1000, scale);
    need(cmp(squared, i(0)) > 0 && cmp(squared, i(1000000)) < 0);
    while (checked_sub(b, a) > 1) {
        I middle = checked_add(a, b) / 2;
        if (cmp(sq(q(middle, scale)), squared) < 0)
            a = middle;
        else
            b = middle;
    }
    need(cmp(sq(q(b, scale)), squared) > 0);
    return (Cell){q(a, scale), q(b, scale)};
}

#include "arch.h"
#include "connections.h"
#include "tied.h"
#include "seismic.h"

int main(void)
{
    literal("{\n\"version\":[1,1],\n\"rotation_kNm\":[");
    I stiffness = integer(',');
    need(stiffness == 20000 || stiffness == 200000);
    literal("1]");
    arch();
    connections();
    tied();
    seismic(i(stiffness));
    literal("\n}\n");
    need(getchar() == EOF && !ferror(stdin));
    puts("OK");
    return 0;
}
