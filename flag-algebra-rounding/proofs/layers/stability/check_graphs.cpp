#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>

// Read nauty directg -oT records. Vertex sets fit in a seven-bit mask.
using Row = std::array<int, 7>;
int size(int mask) { return __builtin_popcount(static_cast<unsigned>(mask)); }
int first(int mask) { return __builtin_ctz(static_cast<unsigned>(mask)); }
bool has(int mask, int i) { return mask & (1 << i); }

struct Stats {
    long long graphs = 0, with_p = 0, no_bad = 0, anchors = 0, large_anchors = 0;
    int max_h = -1;
    long long winners = 0, winners_bad = 0, winners_not_p = 0;
};

void require(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}

void check(int n, const Row& out, const Row& in, Stats& stats) {
    int all = (1 << n) - 1;
    Row missing{};
    for (int u = 0; u < n; ++u)
        missing[u] = all ^ (out[u] | in[u] | (1 << u));

    int interval[7][7]{};
    int h_count = 0, active = 0;
    bool property_p = true;
    for (int s = 0; s < n; ++s) {
        for (int ts = out[s]; ts; ts &= ts - 1) {
            int t = first(ts);
            int middle = interval[s][t] = out[s] & in[t];
            active |= middle;
            int pairs = 0;
            for (int bits = middle; bits; bits &= bits - 1) {
                int u = first(bits);
                pairs += size(missing[u] & middle);
                if (missing[u] & ~middle) property_p = false;
            }
            h_count += pairs / 2;
        }
    }

    bool bad = false;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            for (int k = j + 1; k < n; ++k) {
                int triple = (1 << i) | (1 << j) | (1 << k);
                int arcs = size(out[i] & triple) + size(out[j] & triple) + size(out[k] & triple);
                bool two_step = ((in[i] & triple) && (out[i] & triple)) ||
                                ((in[j] & triple) && (out[j] & triple)) ||
                                ((in[k] & triple) && (out[k] & triple));
                if (arcs == 1 || (arcs == 2 && two_step)) bad = true;
            }
        }
    }
    require(bad || property_p, "two forbidden triples absent but P fails");
    ++stats.graphs;
    stats.no_bad += !bad;
    if (h_count > stats.max_h) {
        stats.max_h = h_count;
        stats.winners = stats.winners_bad = stats.winners_not_p = 0;
    }
    if (h_count == stats.max_h) {
        ++stats.winners;
        stats.winners_bad += bad;
        stats.winners_not_p += !property_p;
    }
    if (!property_p) return;
    ++stats.with_p;

    Row component{};
    for (int u = 0; u < n; ++u) component[u] = missing[u] | (1 << u);
    for (int v = 0; v < n; ++v)
        for (int u = 0; u < n; ++u)
            if (has(component[u], v)) component[u] |= component[v];
    for (int v = 0; v < n; ++v) {
        if (!has(active, v)) continue;
        require(!(component[v] & ~active), "partly active component");
        require(!(component[v] & out[v]), "internal arc in active component");
    }
    for (int s = 0; s < n; ++s) {
        for (int t = 0; t < n; ++t) {
            int middle = interval[s][t];
            for (int cs = middle; cs; cs &= cs - 1) {
                int c = first(cs);
                require(!(component[c] & ~middle), "interval is not a union of components");
                for (int ds = middle & out[c]; ds; ds &= ds - 1) {
                    int d = first(ds);
                    ++stats.anchors;
                    stats.large_anchors += size(component[c]) > 1 || size(component[d]) > 1;
                    for (int vs = component[c]; vs; vs &= vs - 1)
                        require(!(component[d] & ~out[first(vs)]), "mixed directions between anchored components");
                }
            }
        }
    }
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n, arcs;
    Stats stats;
    while (std::cin >> n >> arcs) {
        require(4 <= n && n <= 7 && 0 <= arcs && arcs <= n * (n - 1) / 2, "invalid header");
        Row out{}, in{};
        for (int i = 0; i < arcs; ++i) {
            int u, v;
            require(bool(std::cin >> u >> v), "truncated record");
            require(0 <= u && u < n && 0 <= v && v < n && u != v, "invalid arc");
            require(!has(out[u] | in[u], v), "repeated pair");
            out[u] |= 1 << v;
            in[v] |= 1 << u;
        }
        check(n, out, in, stats);
    }
    require(std::cin.eof(), "unreadable graph header");
    std::cout << stats.graphs << ' ' << stats.with_p << ' ' << stats.no_bad << ' '
              << stats.anchors << ' ' << stats.large_anchors << ' ' << stats.max_h << ' '
              << stats.winners << ' ' << stats.winners_bad << ' ' << stats.winners_not_p << '\n';
}
