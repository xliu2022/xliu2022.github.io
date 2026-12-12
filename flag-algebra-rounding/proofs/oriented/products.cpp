// Enumerate six-vertex oriented graphs by relabelling every pair of vertices.
// Ternary digit j(j-1)/2+i is 0 for no edge, 1 for i->j and 2 for j->i (i<j).
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Order = std::array<int, 6>;
using Relabelling = std::array<std::array<int, 243>, 3>;
std::array<int, 16> power{};
std::array<int, 27> three_type{};
std::array<int, 729> four_type{};
std::array<int, 243> two_root_flags{};
std::array<int, 46> offset{};

int arc(int graph, int i, int j) {
    if (i > j) return (3 - arc(graph, j, i)) % 3;
    return graph / power[j * (j - 1) / 2 + i] % 3;
}

int relabel(int graph, int n, const Order& vertices) {
    int result = 0;
    for (int j = 1; j < n; ++j)
        for (int i = 0; i < j; ++i)
            result += power[j * (j - 1) / 2 + i] * arc(graph,vertices[i],vertices[j]);
    return result;
}

std::vector<Order> orders(int n) {
    Order p{0,1,2,3,4,5};
    std::vector<Order> result;
    do { result.push_back(p); } while (std::next_permutation(p.begin(),p.begin() + n));
    return result;
}

std::vector<Relabelling> tables(int n) {
    // A relabelling acts separately on three groups of five ternary digits.
    const auto perms = orders(n);
    const int num_pairs = n * (n - 1) / 2;
    std::vector<Relabelling> result(perms.size(), Relabelling{});
    for (size_t k = 0; k < perms.size(); ++k)
        for (int b = 0; 5 * b < num_pairs; ++b)
            for (int v = 0; v < 243; ++v)
                result[k][b][v] = relabel(v * power[5 * b],n,perms[k]);
    return result;
}

std::vector<int> catalogue(int n, const std::vector<Relabelling>& perms) {
    std::vector<char> seen(power[n * (n - 1) / 2], 0);
    std::vector<int> representatives;
    for (int h = 0; h < int(seen.size()); ++h) {
        if (seen[h]) continue;
        representatives.push_back(h);
        int a = h % 243, b = h / 243 % 243, c = h / 59049;
        for (const auto& p : perms) seen[p[0][a] + p[1][b] + p[2][c]] = 1;
    }
    return representatives;
}

void initialize_flags() {
    power[0] = 1;
    for (int k = 0; k < 15; ++k) power[k + 1] = 3 * power[k];
    auto three = catalogue(3,tables(3));
    auto four = catalogue(4,tables(4));
    if (three.size() != 7 || four.size() != 42) throw std::runtime_error("type catalogue");
    for (int k = 0; k < 7; ++k)
        for (const auto& p : orders(3)) three_type[relabel(three[k],3,p)] = k;
    four_type.fill(-1);
    for (int k = 0; k < 42; ++k) four_type[four[k]] = k + 3;
    int num = 0;
    for (int h = 0; h < 243; ++h) {
        int swapped = (h / 9 % 9) + 9 * (h % 9) + 81 * ((3 - h / 81) % 3);
        if (h <= swapped) two_root_flags[h] = two_root_flags[swapped] = num++;
    }
    if (num != 126) throw std::runtime_error("two-root flags");
    for (int b = 0; b < 45; ++b) {
        int n = b == 0 ? 7 : b < 3 ? 126 : 81;
        offset[b + 1] = offset[b] + n * (n + 1) / 2;
    }
}

void add(std::vector<int>& entries, int block, int i, int j) {
    if (i > j) std::swap(i,j);
    entries.push_back(offset[block] + j * (j + 1) / 2 + i);
}

struct Row {
    int hits = 0;
    std::vector<int32_t> coordinates;
    std::vector<uint16_t> counts;
};

Row products(int graph, const std::vector<Relabelling>& perms, const std::array<bool,729>& target) {
    std::vector<int> entries;
    entries.reserve(2160);
    int a = graph % 243, b = graph / 243 % 243, c = graph / 59049, hits = 0;
    for (const auto& p : perms) {
        int v = p[0][a] + p[1][b] + p[2][c];
        int root = v % 729, pair = v % 3;
        hits += target[root];
        int to_four = v / 729 % 81;      // Edges from vertices 0..3 to vertex 4.
        int to_five = v / 59049 % 243;   // Edges from vertices 0..4 to vertex 5.
        int last_three = to_four / 27 % 3 + 3 * (to_five / 27 % 3) + 9 * (to_five / 81);
        add(entries,0,three_type[v % 27],three_type[last_three]);
        if (pair <= 1) {
            int left = v / 3 % 9 + 9 * (v / 27 % 9) + 81 * (v / 243 % 3);
            int right = to_four % 9 + 9 * (to_five % 9) + 81 * (to_five / 81);
            add(entries,1 + pair,two_root_flags[left],two_root_flags[right]);
        }
        if (four_type[root] >= 0) add(entries,four_type[root],to_four,to_five % 81);
    }
    if (hits % 48) throw std::runtime_error("induced four-set count");
    Row row;
    row.hits = hits / 48;
    std::sort(entries.begin(),entries.end());
    for (size_t i = 0; i < entries.size();) {
        size_t j = i + 1;
        while (j < entries.size() && entries[j] == entries[i]) ++j;
        row.coordinates.push_back(entries[i]);
        row.counts.push_back(static_cast<uint16_t>(j - i));
        i = j;
    }
    return row;
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    initialize_flags();
    const auto perms = tables(6);
    const auto graphs = catalogue(6,perms);
    if (graphs.size() != 21480) throw std::runtime_error("six-vertex catalogue");
    // Directed cycle 0->1->3->2->0 with chord 1->2.
    const int pattern = 1 + 2 * 3 + 9 + 81 + 2 * 243;
    std::array<bool,729> target{};
    for (const auto& p : orders(4)) target[relabel(pattern,4,p)] = true;
    std::vector<Row> rows(graphs.size());
    #pragma omp parallel for schedule(dynamic,16)
    for (int h = 0; h < int(graphs.size()); ++h) rows[h] = products(graphs[h],perms,target);
    const std::string prefix = argv[1];
    std::ofstream hosts(prefix + "/hosts.txt");
    std::ofstream cols(prefix + "/col.bin",std::ios::binary), counts(prefix + "/val.bin",std::ios::binary);
    for (size_t h = 0; h < rows.size(); ++h) {
        const auto& row = rows[h];
        hosts << graphs[h] << " " << row.hits << " " << row.coordinates.size() << "\n";
        cols.write(reinterpret_cast<const char*>(row.coordinates.data()),sizeof(int32_t) * row.coordinates.size());
        counts.write(reinterpret_cast<const char*>(row.counts.data()),sizeof(uint16_t) * row.counts.size());
    }
    if (!hosts || !cols || !counts) throw std::runtime_error("failed to write product table");
    std::cout << "hosts " << graphs.size() << " coordinates " << offset.back() << "\n";
}
