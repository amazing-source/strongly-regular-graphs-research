/* Count the induced cycles of length 5, 6 and 7 (pentagons, hexagons, heptagons) of a graph given as an edge
   list on n <= 256 vertices, and compare them with the values of Reimbayev (arXiv:2409.10620, 2511.06572) for
   strongly regular graphs with lambda = 1, mu = 2:
       p5 = n k (k-2)(k-4) / 5                         (exact, a theorem),
       P6 = n k (k-2)(2k^2 - 21k + 53) / 12            (conjectured value of p6; proved lower bound),
       P7 = n k (k-2)(k-4)(2k^2 - 30k + 133) / 14      (conjectured value of p7; proved upper bound).
   Each cycle is counted once: v0 is its smallest vertex and v1 < v_{L-1}.
   Usage: ./induced_cycles FILE.edges N K
   C99, no dependencies:  cc -O3 -std=c99 induced_cycles.c -o induced_cycles                                   */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef struct { uint64_t w[4]; } bs;
static bs N[256]; static int nb[256][256], deg[256];
static int path[8], L;
static long long count;
static int has(int a, int b) { return (N[a].w[b >> 6] >> (b & 63)) & 1; }
static void extend(int i) {              /* path[0..i] is an induced path, path[0] its smallest vertex */
    int v = path[i];
    for (int j = 0; j < deg[v]; j++) {
        int w = nb[v][j], ok = 1;
        if (w <= path[0]) continue;
        if (i + 1 == L - 1) {            /* last vertex: adjacent to path[0], to no other earlier vertex */
            if (w <= path[1] || !has(w, path[0])) continue;
            for (int t = 1; t < i; t++) if (w == path[t] || has(w, path[t])) { ok = 0; break; }
            if (ok) count++;
        } else {
            for (int t = 0; t < i; t++) if (w == path[t] || has(w, path[t])) { ok = 0; break; }
            if (ok) { path[i + 1] = w; extend(i + 1); }
        }
    }
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s FILE.edges N K\n", argv[0]); return 2; }
    FILE *f = fopen(argv[1], "r"); int n = atoi(argv[2]); long long k = atoll(argv[3]); int a, b;
    if (!f) { fprintf(stderr, "cannot open %s\n", argv[1]); return 2; }
    while (fscanf(f, "%d %d", &a, &b) == 2) {
        N[a].w[b >> 6] |= 1ULL << (b & 63); N[b].w[a >> 6] |= 1ULL << (a & 63);
        nb[a][deg[a]++] = b; nb[b][deg[b]++] = a;
    }
    long long p[8];
    for (L = 5; L <= 7; L++) {
        count = 0;
        for (int v0 = 0; v0 < n; v0++) { path[0] = v0; extend(0); }
        p[L] = count;
    }
    long long f5 = n * k * (k - 2) * (k - 4) / 5;
    long long P6 = n * k * (k - 2) * (2 * k * k - 21 * k + 53) / 12;
    long long P7 = n * k * (k - 2) * (k - 4) * (2 * k * k - 30 * k + 133) / 14;
    printf("%s: p5 = %lld (formula %lld), p6 = %lld = P6 %+lld, p7 = %lld = P7 %+lld\n",
           argv[1], p[5], f5, p[6], p[6] - P6, p[7], p[7] - P7);
    return 0;
}
