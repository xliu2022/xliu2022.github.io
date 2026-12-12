// Check a different catalogue by rooting unordered vertex subsets and partitioning the remainder.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>

using Integer = boost::multiprecision::cpp_int;
using Order = std::array<int, 6>;
using Matrix = std::vector<std::vector<Integer>>;
using Matrices = std::array<Matrix, 45>;

struct Graph {
    int arc[6][6]{};

    int code(const int* order, int n) const {
        int value = 0;
        for (int j = n - 1; j >= 1; --j)
            for (int i = j - 1; i >= 0; --i)
                value = 3 * value + arc[order[i]][order[j]];
        return value;
    }
};

std::vector<Order> permutations(int n) {
    Order order{0, 1, 2, 3, 4, 5};
    std::vector<Order> result;
    do { result.push_back(order); } while (std::next_permutation(order.begin(), order.begin() + n));
    return result;
}

struct Tables {
    std::vector<Order> six = permutations(6);
    std::vector<Order> four = permutations(4);
    std::array<int, 27> triple{};
    std::array<int, 729> root{};
    std::array<int, 243> two_tail{};

    Tables() {
        root.fill(-1);
        for (int n : {3, 4}) {
            const int end = n == 3 ? 27 : 729;
            const auto perm = permutations(n);
            int next = 0;
            for (int h = 0; h < end; ++h) {
                int value = h;
                Graph small;
                for (int j = 1; j < n; ++j) {
                    for (int i = 0; i < j; ++i) {
                        small.arc[i][j] = value % 3;
                        small.arc[j][i] = (3 - value % 3) % 3;
                        value /= 3;
                    }
                }
                int best = h;
                for (const auto& order : perm) best = std::min(best, small.code(order.data(), n));
                if (n == 3) triple[h] = best == h ? next++ : triple[best];
                else if (best == h) root[h] = 3 + next++;
            }
            if (next != (n == 3 ? 7 : 42)) throw std::runtime_error("small types");
        }
        int next = 0;
        for (int h = 0; h < 243; ++h) {
            Graph g;
            int x = h;
            for (auto edge : {std::array<int,2>{0,2}, {1,2}, {0,3}, {1,3}, {2,3}}) {
                int i = edge[0], j = edge[1];
                g.arc[i][j] = x % 3;
                g.arc[j][i] = (3 - x % 3) % 3;
                x /= 3;
            }
            int other = pair_flag(g,0,1,3,2);
            two_tail[h] = other < h ? two_tail[other] : next++;
        }
        if (next != 126) throw std::runtime_error("two-root flags");
    }

    static int pair_flag(const Graph& g, int a, int b, int x, int y) {
        return g.arc[a][x] + 3*g.arc[b][x] + 9*g.arc[a][y] + 27*g.arc[b][y] + 81*g.arc[x][y];
    }
};

std::vector<int> members(int mask) {
    std::vector<int> vertices;
    for (int i = 0; i < 6; ++i) if ((mask >> i) & 1) vertices.push_back(i);
    return vertices;
}

bool target(const Graph& g, const std::vector<int>& points) {
    // In the four-cycle with one chord the two non-neighbours are linked by directed
    // paths of length two in both directions, and the two internal vertices are adjacent.
    int a = -1, b = -1;
    for (int x : points) for (int y : points) {
        if (x >= y || g.arc[x][y] != 0) continue;
        if (a != -1) return false;
        a = x; b = y;
    }
    if (a == -1) return false;
    bool forward = false, backward = false;
    for (int z : points) if (z != a && z != b) {
        forward |= g.arc[a][z] == 1 && g.arc[z][b] == 1;
        backward |= g.arc[b][z] == 1 && g.arc[z][a] == 1;
    }
    return forward && backward;
}

struct Row { int canonical = 0, labelled = 0; Integer slack; };

Row evaluate(const Graph& g, const Tables& t, const Matrices& q, const Integer& den) {
    int canon = 14348907, multiplicity = 0;
    for (const auto& p : t.six) {
        int h = g.code(p.data(), 6);
        if (h < canon) { canon = h; multiplicity = 0; }
        multiplicity += (h == canon);
    }
    if (720 % multiplicity) throw std::runtime_error("orbit size");

    const int full = 63;
    Integer empty_roots = 0, two_roots = 0, four_roots = 0;
    int hits = 0;
    for (int mask = 1; mask < full; ++mask) {
        auto root = members(mask);
        auto tail = members(full ^ mask);
        if (root.size() == 3 && (mask & 1) && !q[0].empty()) {
            int i = t.triple[g.code(root.data(), 3)], j = t.triple[g.code(tail.data(), 3)];
            empty_roots += q[0][i][j];
        } else if (root.size() == 2) {
            for (int order = 0; order < 2; ++order) {
                int a = root[order], b = root[1 - order], arc = g.arc[a][b];
                if (arc == 2 || q[1 + arc].empty()) continue;
                for (int partner = 1; partner < 4; ++partner) {
                    int rest[2], filled = 0;
                    for (int k = 1; k < 4; ++k) if (k != partner) rest[filled++] = tail[k];
                    int x = t.two_tail[Tables::pair_flag(g,a,b,tail[0],tail[partner])];
                    int y = t.two_tail[Tables::pair_flag(g,a,b,rest[0],rest[1])];
                    two_roots += q[1 + arc][x][y];
                }
            }
        } else if (root.size() == 4) {
            hits += target(g, root);
            for (const auto& p : t.four) {
                int v[4];
                for (int k = 0; k < 4; ++k) v[k] = root[p[k]];
                int block = t.root[g.code(v,4)];
                if (block < 0 || q[block].empty()) continue;
                int x = 0, y = 0;
                for (int k = 3; k >= 0; --k) {
                    x = 3*x + g.arc[v[k]][tail[0]];
                    y = 3*y + g.arc[v[k]][tail[1]];
                }
                four_roots += q[block][x][y];
            }
        }
    }
    Integer sum = 72*empty_roots + 8*two_roots + 2*four_roots;
    return {canon, 720/multiplicity, (320 - 144*hits)*den - 3*sum};
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    Integer denominator;
    int num_blocks;
    Matrices matrices;
    std::ifstream coeffs(argv[1]);
    if (!(coeffs >> denominator >> num_blocks)) throw std::runtime_error("matrix file");
    for (int b = 0; b < num_blocks; ++b) {
        int index, n;
        if (!(coeffs >> index >> n) || index < 0 || index >= 45 ||
            n != (index == 0 ? 7 : index < 3 ? 126 : 81)) throw std::runtime_error("block header");
        matrices[index] = Matrix(n, std::vector<Integer>(n));
        auto& entries = matrices[index];
        for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) {
            if (!(coeffs >> entries[i][j])) throw std::runtime_error("incomplete block");
            entries[j][i] = entries[i][j];
        }
    }
    std::ifstream catalog(argv[2]);
    std::vector<Graph> graphs;
    int n, m;
    while (catalog >> n >> m) {
        if (n != 6 || m < 0 || m > 15) throw std::runtime_error("graph order");
        Graph g;
        for (int k = 0; k < m; ++k) {
            int u, v;
            if (!(catalog >> u >> v) || u < 0 || v < 0 || u >= 6 || v >= 6 || u == v || g.arc[u][v])
                throw std::runtime_error("invalid arc");
            g.arc[u][v] = 1; g.arc[v][u] = 2;
        }
        graphs.push_back(g);
    }
    if (graphs.size() != 21480) throw std::runtime_error("catalogue size");
    Tables tables;
    std::vector<Row> rows(graphs.size());
    #pragma omp parallel for schedule(dynamic,32)
    for (int k = 0; k < int(graphs.size()); ++k) rows[k] = evaluate(graphs[k], tables, matrices, denominator);
    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.canonical < b.canonical; });
    int last = -1, labelled = 0, zeros = 0;
    std::ofstream output(argv[3]);
    for (const auto& row : rows) {
        if (row.canonical <= last || row.slack < 0) throw std::runtime_error("duplicate graph or negative slack");
        last = row.canonical;
        labelled += row.labelled;
        zeros += row.slack == 0;
        output << row.slack << '\n';
    }
    if (labelled != 14348907) throw std::runtime_error("incomplete coverage");
    std::cout << "hosts " << rows.size() << "\nlabelled " << labelled << "\ntight " << zeros << "\n";
}
