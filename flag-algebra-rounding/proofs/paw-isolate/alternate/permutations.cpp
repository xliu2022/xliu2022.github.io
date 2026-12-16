// Literal average over all 8! orders, using integer Gram matrices supplied by check.py.
#include <algorithm>
#include <array>
#include <gmpxx.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif

using Integer = mpz_class;
constexpr int orders = 40320;
constexpr int triangle(int n) { return n * (n - 1) / 2; }
constexpr int bit(int x, int y) {
    return x < y ? triangle(y) + x : triangle(x) + y;
}
void check(bool good, const char* why) {
    if (!good) throw std::runtime_error(why);
}

// Compress only the edges incident to the second tail, omitting root-root edges.
constexpr unsigned right_mask(int t) {
    unsigned mask = 0;
    int first = t + (8 - t) / 2;
    for (int j = first; j < 8; ++j) {
        for (int i = 0; i < t; ++i) mask |= 1U << bit(i, j);
        for (int i = first; i < j; ++i) mask |= 1U << bit(i, j);
    }
    return mask;
}
inline unsigned compress(unsigned graph, unsigned mask) {
#ifdef __BMI2__
    return _pext_u32(graph, mask);
#else
    unsigned result = 0, output = 1;
    while (mask) {
        unsigned low = mask & -mask;
        if (graph & low) result |= output;
        mask ^= low;
        output <<= 1;
    }
    return result;
#endif
}

struct Block {
    int offset;
    std::vector<int> flags;
};
struct Certificate {
    Integer denominator;
    std::array<std::vector<int>, 7> root;
    std::vector<Block> blocks;
    std::vector<Integer> coefficients;
};
Certificate load(const char* path) {
    Certificate data;
    std::ifstream in(path);
    int count = 0;
    std::string digits;
    check(bool(in >> digits >> count), "short Gram header");
    data.denominator = Integer(digits, 10);
    check(count > 0 && data.denominator > 0, "invalid Gram file");
    for (int t : {0, 2, 4, 6}) data.root[t].assign(1 << triangle(t), -1);
    for (int k = 0; k < count; ++k) {
        int t, g, n, codes;
        check(bool(in >> t >> g >> n >> codes), "missing block");
        check((t == 0 || t == 2 || t == 4 || t == 6) && n > 0 && n <= 272,
              "invalid kind of block");
        check(g >= 0 && g < int(data.root[t].size()) && data.root[t][g] < 0,
              "duplicate or invalid root");
        check(codes == (1 << (triangle((8+t)/2) - triangle(t))), "invalid flag count");
        data.root[t][g] = k;
        Block b{int(data.coefficients.size()), std::vector<int>(codes)};
        for (auto& i : b.flags) check(bool(in >> i) && i >= 0 && i < n, "bad flag");
        for (int i = 0; i < n*(n+1)/2; ++i) {
            check(bool(in >> digits), "short Gram file");
            Integer x(digits, 10);
            data.coefficients.push_back(std::move(x));
        }
        data.blocks.push_back(std::move(b));
    }
    return data;
}

template<int t>
inline void add(unsigned graph, const Certificate& data, std::vector<int>& freq,
                std::vector<int>& touched) {
    constexpr unsigned root_mask = (1U << triangle(t)) - 1;
    constexpr unsigned left_mask = (1U << (triangle((8+t)/2)-triangle(t))) - 1;
    int index = data.root[t][graph & root_mask];
    if (index < 0) return;
    const Block& block = data.blocks[index];
    int left = block.flags[(graph >> triangle(t)) & left_mask];
    int right = block.flags[compress(graph, right_mask(t))];
    int high = std::max(left, right);
    int coordinate = block.offset + high*(high+1)/2 + std::min(left, right);
    if (freq[coordinate]++ == 0) touched.push_back(coordinate);
}

std::vector<unsigned> build_actions() {
    std::vector<unsigned> table(4 * 128 * orders);
    int p = 0;
    std::array<int, 8> new_label{0,1,2,3,4,5,6,7};
    do {
        int position[28];
        for (int j = 1; j < 8; ++j) for (int i = 0; i < j; ++i)
            position[bit(i,j)] = bit(new_label[i], new_label[j]);
        for (int c = 0; c < 4; ++c) for (unsigned word = 1; word < 128; ++word) {
            unsigned value = 0;
            for (unsigned bits = word; bits; bits &= bits - 1)
                value |= 1U << position[7*c + __builtin_ctz(bits)];
            table[(128*c + word)*orders + p] = value;
        }
        ++p;
    } while (std::next_permutation(new_label.begin(), new_label.end()));
    check(p == orders, "wrong permutation count");
    return table;
}

int main(int argc, char** argv) {
    try {
        check(argc == 3 || argc == 4, "expected Gram file, catalogue and optional output");
        Certificate data = load(argv[1]);
        std::ifstream input(argv[2]);
        std::vector<std::string> names;
        std::vector<unsigned> masks;
        std::string line;
        while (input >> line) {
            check(line.size() == 6 && line[0] == 'G', "bad graph6");
            unsigned mask = 0;
            for (int j = 0; j < 28; ++j)
                if ((line[1+j/6]-63) & (32 >> (j%6))) mask |= 1U << j;
            names.push_back(line);
            masks.push_back(mask);
        }
        check(masks.size() == 12346, "catalogue length");
        auto images = build_actions();
        std::array<int, 1024> target{};
        // Generate every labelling of the paw 012,03 and isolated vertex 4.
        std::array<int, 5> five{0,1,2,3,4};
        do {
            target[(1U << bit(five[0], five[1])) | (1U << bit(five[1], five[2])) | (1U << bit(five[0],five[2])) | (1U << bit(five[0],five[3]))] = 1;
        } while (std::next_permutation(five.begin(), five.end()));
        std::vector<Integer> numerators(masks.size());
        std::vector<unsigned> minima(masks.size());
        std::vector<int> automorphisms(masks.size());
        #pragma omp parallel
        {
            std::vector<int> frequency(data.coefficients.size()), touched;
            #pragma omp for schedule(dynamic,2)
            for (size_t h = 0; h < masks.size(); ++h) {
                unsigned m = masks[h], least = m;
                const unsigned* parts[4];
                for (int c = 0; c < 4; ++c)
                    parts[c] = &images[(128*c + ((m >> (7*c)) & 127))*orders];
                int successes = 0, stabilizer = 0;
                for (int k = 0; k < orders; ++k) {
                    unsigned g = parts[0][k] | parts[1][k] | parts[2][k] | parts[3][k];
                    least = std::min(least, g);
                    stabilizer += g == m;
                    successes += target[g & 1023];
                    add<0>(g, data, frequency, touched);
                    add<2>(g, data, frequency, touched);
                    add<4>(g, data, frequency, touched);
                    add<6>(g, data, frequency, touched);
                }
                if (successes % 720) std::abort(); // 5! 3! occurrences per five-subset
                Integer sum = 0;
                for (int i : touched) {
                    sum += data.coefficients[i] * frequency[i];
                    frequency[i] = 0;
                }
                touched.clear();
                numerators[h] = (35 - 4*(successes/720))*data.denominator - 224*sum;
                minima[h] = least;
                automorphisms[h] = stabilizer;
            }
        }
        check(std::set<unsigned>(minima.begin(), minima.end()).size() == masks.size(),
              "catalogue contains isomorphic entries");
        uint64_t labelled = 0;
        int zero = 0;
        Integer smallest = 0;
        for (size_t h = 0; h < masks.size(); ++h) {
            int a = automorphisms[h];
            check(a > 0 && orders % a == 0, "wrong stabilizer");
            labelled += orders / a;
            const auto& s = numerators[h];
            check(s >= 0, "negative slack");
            if (s == 0) ++zero;
            else if (smallest == 0 || s < smallest) smallest = s;
        }
        check(labelled == (1U << 28) && zero == 99, "incomplete catalogue or wrong support");
        if (argc == 4) {
            std::ofstream out(argv[3]);
            for (size_t h = 0; h < masks.size(); ++h) out << names[h] << ' ' << numerators[h].get_str() << '\n';
            check(bool(out), "could not write output");
        }
        std::cout << "ordered_samples " << uint64_t(masks.size())*orders
                  << "\nhosts " << masks.size() << "\nlabelled_graphs " << labelled
                  << "\ntight " << zero << "\nstrict " << masks.size()-zero
                  << "\nminimum_positive_numerator " << smallest.get_str()
                  << "\nslack_denominator " << Integer(224*data.denominator).get_str() << "\nupper 5/32\n";
    } catch (const std::exception& e) {
        std::cerr << "Verification failed: " << e.what() << '\n';
        return 1;
    }
}
