// Cross-check the seven-point integer inequality by canonical extension in nauty.
#include <nauty/nauty.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using Adjacency = std::array<unsigned, 13>;

template<class T>
std::vector<T> read_table(const char* path, size_t size) {
    std::ifstream input(path, std::ios::binary);
    std::vector<T> result(size);
    input.read(reinterpret_cast<char*>(result.data()), size * sizeof(T));
    if (!input || input.peek() != EOF) throw std::runtime_error(path);
    return result;
}

unsigned select_bits(unsigned bits, unsigned subset) {
    unsigned result = 0, slot = 1;
    while (subset) {
        unsigned first = subset & -subset;
        if (bits & first) result |= slot;
        subset ^= first;
        slot <<= 1;
    }
    return result;
}

unsigned induced(const Adjacency& neighbors, unsigned subset) {
    unsigned mask = 0, stride = 0, seen = 0, tail = subset;
    for (unsigned k = 0; tail; ++k) {
        int v = __builtin_ctz(tail);
        mask |= select_bits(neighbors[v], seen) << stride;
        seen |= 1U << v;
        tail &= tail - 1;
        stride += k;
    }
    return mask;
}

std::vector<graph> canonical(const Adjacency& neighbors, int n) {
    graph g[13]{};
    std::vector<graph> can(n);
    int lab[13], ptn[13], orbits[13];
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < j; ++i)
            if (neighbors[j] & (1U << i)) ADDONEEDGE(g, i, j, 1);
    DEFAULTOPTIONS_GRAPH(options);
    options.getcanon = TRUE;
    statsblk stats{};
    densenauty(g, lab, ptn, orbits, &options, &stats, 1, n, can.data());
    return can;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    auto table = read_table<std::uint16_t>(argv[1], 1U << 21);
    auto score = read_table<std::int64_t>(argv[2], 1044);
    auto classes = read_table<std::uint32_t>(argv[3], 1044);
    std::vector<Adjacency> parents;
    for (unsigned h = 0; h < classes.size(); ++h) {
        if (score[h] >= 0) continue;
        Adjacency row{};
        for (int j = 1, k = 0; j < 7; ++j)
            for (int i = 0; i < j; ++i, ++k)
                if ((classes[h] >> k) & 1U) { row[i] |= 1U << j; row[j] |= 1U << i; }
        parents.push_back(row);
    }
    std::cout << parents.size();
    for (int n = 8; n <= 13; ++n) {
        const unsigned m = n - 1, choices = 1U << m;
        std::map<std::vector<graph>, Adjacency> children;
        for (const auto& parent : parents) {
            std::vector<std::int64_t> values(choices, 0);
            std::int64_t inherited = 0;
            for (unsigned s = 0; s < choices; ++s) {
                int k = __builtin_popcount(s);
                if (k == 7) inherited += score[table[induced(parent,s)]];
                if (k != 6) continue;
                unsigned base = induced(parent,s);
                std::array<std::int64_t,64> weights;
                for (unsigned root = 0; root < 64; ++root)
                    weights[root] = score[table[base | (root << 15)]];
                for (unsigned edges = 0; edges < choices; ++edges)
                    values[edges] += weights[select_bits(edges,s)];
            }
            for (unsigned edges = 0; edges < choices; ++edges) {
                if (inherited + values[edges] >= 0) continue;
                auto row = parent;
                row[m] = edges;
                for (unsigned i = 0; i < m; ++i)
                    if ((edges >> i) & 1U) row[i] |= 1U << m;
                children.emplace(canonical(row,n), row);
            }
        }
        parents.clear();
        for (const auto& entry : children) parents.push_back(entry.second);
        std::cout << ' ' << parents.size();
    }
    std::cout << '\n';
}
