// vcdim.cpp -- VC-dimension of the neighbourhood set system of every graph in a Spence-format file.
// For each graph prints the largest size of a vertex set S shattered by the open neighbourhoods
// {N(v) ∩ S : v in V} and by the closed neighbourhoods {N[v] ∩ S}.  Shattering is hereditary, so a
// depth-first search over shattered sets (in increasing vertex order) is exhaustive.
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
static int n; static uint64_t nb[64], cnb[64];
static int best;
static void dfs(const uint64_t* N, std::vector<uint64_t>& cls, int last, int size) {
    if (size > best) best = size;
    if ((1LL << (size + 1)) > n) return;                       // not enough vertices for 2^(size+1) traces
    for (int x = last + 1; x < n; ++x) {
        std::vector<uint64_t> nc; nc.reserve(cls.size() * 2); bool ok = true;
        for (uint64_t c : cls) { uint64_t a = c & N[x], b = c & ~N[x]; if (!a || !b) { ok = false; break; } nc.push_back(a); nc.push_back(b); }
        if (ok) dfs(N, nc, x, size + 1);
    }
}
int main(int argc, char** argv) {
    std::ifstream f(argv[1]); std::string s; std::vector<std::string> rows; int idx = 0;
    auto flush = [&]() {
        if (rows.empty()) return; n = rows.size(); ++idx;
        for (int i = 0; i < n; ++i) { nb[i] = 0; for (int j = 0; j < n; ++j) if (rows[i][j] == '1') nb[i] |= 1ULL << j; cnb[i] = nb[i] | (1ULL << i); }
        uint64_t all = (n == 64) ? ~0ULL : ((1ULL << n) - 1);
        std::vector<uint64_t> c0{all}; best = 0; dfs(nb, c0, -1, 0); int o = best;
        std::vector<uint64_t> c1{all}; best = 0; dfs(cnb, c1, -1, 0); int c = best;
        std::printf("%d %d %d\n", idx, o, c); rows.clear(); };
    while (std::getline(f, s)) { std::string t; for (char ch : s) if (ch == '0' || ch == '1') t.push_back(ch); else if (ch != ' ' && ch != '\r') { t.clear(); break; }
        if (!t.empty() && (rows.empty() || t.size() == rows[0].size())) rows.push_back(t); else flush(); }
    flush(); return 0; }
