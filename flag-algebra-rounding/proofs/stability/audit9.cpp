// Independent membership test. Generate the signed partitions themselves,
// then test an exhaustive graph6 stream of unlabelled nine-vertex graphs.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint64_t;

int edge_index(int i, int j) { return j * (j - 1) / 2 + i; }

Mask graph6(const std::string& word, int n) {
    if (int(word.size()) != 1 + (n * (n - 1) / 2 + 5) / 6 || int(word[0]) - 63 != n)
        throw std::runtime_error("unexpected graph6 record");
    Mask graph = 0;
    for (int k = 0; k < n * (n - 1) / 2; ++k)
        graph |= Mask(((word[1 + k / 6] - 63) >> (5 - k % 6)) & 1) << k;
    return graph;
}

void add_partitions(int i, int classes, Mask inside, std::vector<int>& labels,
                    const std::vector<Mask>& cuts, Mask all, std::vector<Mask>& family) {
    if (i == int(labels.size())) {
        for (Mask cut : cuts) {
            family.push_back(inside ^ cut);
            family.push_back(all ^ inside ^ cut);
        }
        return;
    }
    for (int colour = 0; colour <= classes; ++colour) {
        labels[i] = colour;
        Mask next = inside;
        for (int j = 0; j < i; ++j)
            if (labels[j] == colour) next |= Mask(1) << edge_index(j, i);
        add_partitions(i + 1, std::max(classes, colour + 1), next, labels, cuts, all, family);
    }
}

std::vector<Mask> family(int n, int bell) {
    std::vector<Mask> cuts;
    for (int sides = 0; sides < (1 << n); sides += 2) {
        Mask cut = 0;
        for (int j = 1; j < n; ++j)
            for (int i = 0; i < j; ++i)
                if (((sides >> i) ^ (sides >> j)) & 1) cut |= Mask(1) << edge_index(i, j);
        cuts.push_back(cut);
    }
    Mask all = (Mask(1) << (n * (n - 1) / 2)) - 1;
    std::vector<Mask> result;
    result.reserve(2 * bell * cuts.size());
    std::vector<int> labels(n);
    add_partitions(1, 1, 0, labels, cuts, all, result);
    if (result.size() != 2 * bell * cuts.size()) throw std::runtime_error("partition enumeration");
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

Mask omit(Mask h, int v) {
    Mask eight = 0;
    int out = 0;
    for (int j = 1; j < 9; ++j)
        for (int i = 0; i < j; ++i)
            if (i != v && j != v) eight |= ((h >> edge_index(i, j)) & 1) << out++;
    return eight;
}

int main(int argc, char** argv) {
    if (argc != 2) throw std::runtime_error("give the uncompressed eight-host slack table");
    auto eight = family(8, 4140);
    auto nine = family(9, 21147);
    std::ifstream rows(argv[1]);
    std::string g, numerator;
    int hosts = 0, tight = 0;
    while (rows >> g >> numerator) {
        bool belongs = std::binary_search(eight.begin(), eight.end(), graph6(g, 8));
        if (belongs != (numerator == "0")) throw std::runtime_error("eight-host discrepancy");
        ++hosts;
        tight += belongs;
    }
    int tested = 0, belongs9 = 0;
    while (std::cin >> g) {
        Mask h = graph6(g, 9);
        bool belongs = std::binary_search(nine.begin(), nine.end(), h);
        bool every_deletion_belongs = true;
        for (int i = 0; i < 9; ++i) {
            if (!std::binary_search(eight.begin(), eight.end(), omit(h, i))) {
                every_deletion_belongs = false;
                break;
            }
        }
        if (belongs != every_deletion_belongs) throw std::runtime_error("nine-host discrepancy");
        ++tested;
        belongs9 += belongs;
    }
    if (hosts != 12346 || tight != 465 || tested != 274668)
        throw std::runtime_error("incomplete graph catalogue");
    std::cout << "eight_classes " << hosts << "\neight_allowed " << tight
              << "\nnine_classes " << tested << "\nnine_allowed " << belongs9
              << "\nnine_counterexamples 0\n";
}
