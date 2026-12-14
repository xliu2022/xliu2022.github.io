// Verify orbit coverage, degree-five rows and midpoint routing by counting
// permutations and expanding every replaced factor separately.
#define main original_driver
#include "../local/refined_cover.cpp"
#undef main

int rank_order(const V &order) {
    int mask = 1023, rank = 0;
    for (int i = 0; i < 10; ++i) {
        int bit = 1 << order[i];
        if (!(mask & bit)) throw runtime_error("permutation repeats a color");
        rank = rank * (10 - i) + __builtin_popcount(unsigned(mask & (bit - 1)));
        mask ^= bit;
    }
    return rank;
}

int main() {
    initialize();
    vector<unsigned char> visited(3628800);
    for (const V &map : sym) {
        for (int i = 0; i < 10; ++i) for (int j = 0; j < i; ++j) {
            bool edge = (labels[i] & labels[j]) == 0;
            if (edge != ((labels[map[i]] & labels[map[j]]) == 0))
                throw runtime_error("map is not a Petersen automorphism");
        }
    }
    for (const V &order : orders) {
        for (const V &map : sym) {
            V image{};
            for (int k = 0; k < 10; ++k) image[k] = map[order[k]];
            if (visited[rank_order(image)]++) throw runtime_error("duplicate orbit image");
        }
    }
    if (count(visited.begin(), visited.end(), 1) != 3628800)
        throw runtime_error("missing orders");

    for (int a = 0; a < 11; ++a) for (int b = 0; b < 11; ++b) if (a != b) {
        for (size_t index = 0; index < mon[5].size(); ++index) {
            const auto &row = mon[5][index];
            const auto &route = routes[a][b][index];
            int slots = 0;
            for (int k = 0; k < 5; ++k) if (row[k] == a) slots |= 1 << k;
            if (route.len != __builtin_popcount(unsigned(slots)))
                throw runtime_error("wrong midpoint denominator");
            array<int,6> weights{};
            for (int mask = slots; ; mask = (mask - 1) & slots) {
                Addr actual = row;
                for (int k = 0; k < 5; ++k) if (mask & (1 << k)) actual[k] = b;
                sort(actual.begin(), actual.end());
                int j = __builtin_popcount(unsigned(mask));
                if (mon[5].at(route.ix[j]) != actual) throw runtime_error("incorrect branch");
                ++weights[j];
                if (!mask) break;
            }
            for (int j = 0; j <= route.len; ++j)
                if (weights[j] != bin[route.len][j]) throw runtime_error("midpoint multiplicity");
        }
    }
    cout << "PASS 3628800 distinct coordinate orders and all 330330 Bernstein midpoint rows\n";
}
