// Count disjoint flag extensions on every ordered catalogue host.
// Reuse the labelled-root, unordered-extension basis of the c44 verifier.
#include "flag_basis.hpp"

int main() {
    vector<FlagBasis> bases;
    for (int t : {2, 4, 6}) bases.emplace_back(t);
    vector<int> hosts;
    string line;
    while (getline(cin, line)) {
        if (line.size() != 6 || line.front() != 'G') return 2;
        int mask = 0;
        for (int i = 0; i < 28; ++i)
            mask |= (((line[1+i/6] - 63) >> (5-i%6)) & 1) << i;
        hosts.push_back(mask);
    }
    for (size_t start = 0; start < hosts.size(); start += 128) {
        int size = min<size_t>(128, hosts.size()-start);
        vector<vector<Entry>> rows(size);
        #pragma omp parallel for schedule(dynamic,1)
        for (int h = 0; h < size; ++h) {
            vector<Entry> terms;
            auto graph = from_mask(hosts[start+h], 8);
            for (const auto& basis : bases) basis.count(graph, terms);
            sort(terms.begin(), terms.end());
            auto& row = rows[h];
            for (const auto& term : terms) {
                if (!row.empty() && equal(term.begin(), term.begin()+3, row.back().begin()))
                    row.back()[3] += term[3];
                else
                    row.push_back(term);
            }
        }
        for (const auto& row : rows) {
            int32_t n = row.size();
            write_ints(&n, 1);
            for (const auto& e : row) write_ints(e.data(), 4);
        }
    }
    return 0;
}
