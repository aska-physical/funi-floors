/* Standalone driver for builds with address and undefined behavior sanitizers. */
#include "../stock.h"
#include <limits.h>

#define CHECK(condition) do { if (!(condition)) return __LINE__; } while (0)

int main(void) {
    int32_t demand[128] = {5999, 5999, 2999, 2999};
    int32_t starts[128], cuts[128];
    CHECK(stock_optimize(demand, 4, 2, 600, 1100, starts, cuts) == 1700);
    CHECK(starts[0] == 12000 && starts[1] == 0 && starts[2] == 6000 && starts[3] == 0);
    CHECK(cuts[0] == 5999 && cuts[1] == 5999 && cuts[2] == 2999 && cuts[3] == 2999);
    CHECK(stock_optimize(demand, 2, 3, 600, 1100, starts, cuts) == 1200);
    CHECK(stock_optimize(NULL, 0, 0, 1, 1, NULL, NULL) == 0);
    CHECK(stock_optimize(NULL, 1, 0, 1, 1, starts, cuts) == -1);
    CHECK(stock_optimize(demand, 1, 0, 1, 1, NULL, cuts) == -1);
    CHECK(stock_optimize(demand, SIZE_MAX, 0, 1, 1, starts, cuts) == -1);
    CHECK(stock_optimize(demand, 1, INT32_MAX, 1, 1, starts, cuts) == -1);
    CHECK(stock_optimize(demand, 1, 0, 1, INT32_MIN, starts, cuts) == -1);
    CHECK(stock_optimize(demand, 5, 0, 1, 1, starts, cuts) == -1);
    for (int i = 0; i < 128; ++i) demand[i] = 12000 - i;
    CHECK(stock_optimize(demand, 128, 0, 1, 1, starts, cuts) == -1);
    CHECK(stock_optimize(demand, 13, 5, 1, 1, starts, cuts) == 13);
    for (int i = 0; i < 128; ++i) demand[i] = 12000;
    CHECK(stock_optimize(demand, 128, 5, 1, 1000000000, starts, cuts) == INT64_C(128000000000));
    CHECK(cuts[127] == 12000 && starts[127] == 12000);
    /* Exercise mixed patterns and reconstruction under both sanitizers. */
    for (int i = 0; i < 500; ++i) {
        int32_t kerf = 2 + i % 4;
        int32_t job[7] = {5996 + i % 6, 5996 + i % 6, 2920, 2920,
                          980 + i % 60, 980 + i % 60, 980 + i % 60};
        int64_t cost = stock_optimize(job, 7, kerf, 600, 1100, starts, cuts);
        int32_t room = 0;
        CHECK(cost > 0);
        for (int j = 0; j < 7; ++j) {
            if (starts[j]) {
                CHECK(starts[j] == 6000 || starts[j] == 12000);
                room = starts[j];
                cost -= starts[j] == 6000 ? 600 : 1100;
            } else {
                room -= kerf;
            }
            room -= cuts[j];
            CHECK(room >= 0 && cuts[j] > 0);
            int k = 0;
            while (k < 7 && job[k] != cuts[j]) ++k;
            CHECK(k < 7);
            job[k] = 0;
        }
        CHECK(cost == 0);
    }
    return 0;
}
