/* Optional fast clique-polynomial counter (graphs with at most 32 vertices).
 * Build:  gcc -O2 -shared -fPIC -o cliqueprod/libcclique.so cliqueprod/_cclique.c
 * m[i] is the adjacency bitmask of vertex i; a[0..n] receives the clique counts. */
#include <stdint.h>

static void rec(const uint32_t *m, uint32_t cand, int size, int64_t *a) {
    while (cand) {
        int v = __builtin_ctz(cand);
        cand &= cand - 1;
        a[size + 1]++;
        rec(m, cand & m[v], size + 1, a);
    }
}

void cpoly(const uint32_t *m, int n, int64_t *a) {
    for (int i = 0; i <= n; i++) a[i] = 0;
    a[0] = 1;
    rec(m, (n == 32) ? 0xffffffffu : ((1u << n) - 1), 0, a);
}
