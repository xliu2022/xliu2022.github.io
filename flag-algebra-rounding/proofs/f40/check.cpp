// Count flag products and induced six-vertex targets by literal relabelling.
#include <algorithm>
#include <gmpxx.h>
using Z=mpz_class;
std::string decimal(const Z& x){return x.get_str();}
#include <array>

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
    unsigned coordinates = 0;std::vector<Z> gram;
    std::array<std::vector<int>, 7> root;
    std::vector<Block> blocks;

};
Certificate load(const char* path) {
    Certificate data;
    std::ifstream in(path);
    int count = 0;
    in >> count;
    check(count == 169, "invalid Gram file");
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
        Block b{int(data.coordinates), std::vector<int>(codes)};
        for (auto& i : b.flags) check(bool(in >> i) && i >= 0 && i < n, "bad flag");
        std::vector<Z> L(n*n);
        for(auto& v:L){
            std::string token;
            check(bool(in>>token) && v.set_str(token,10)==0 &&
                  v>-(Z(1)<<108) && v<(Z(1)<<108),"bad factor");
        }
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            Z v=0;
            for(int r=0;r<n;r++)v+=Z(L[i*n+r])*L[j*n+r];
            data.gram.push_back(v);
        }
        data.coordinates += n*(n+1)/2;
        data.blocks.push_back(std::move(b));
    }
    std::string extra;
    check(!(in>>extra) && data.gram.size()==data.coordinates,"bad certificate end");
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
        check(argc == 4, "expected integer certificate, catalogue and 6-vertex edge mask");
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
        std::array<int, 32768> target{};
        {
            unsigned m=std::stoul(argv[3]); check(m<32768,"invalid target");
            int c=0;
            std::array<int,6> p{0,1,2,3,4,5};
            do {
                unsigned h = 0;
                for (int j = 1; j < 6; ++j) for (int i = 0; i < j; ++i)
                    if (m & (1U << bit(i,j))) h |= 1U << bit(p[i],p[j]);
                check(!target[h] || target[h] == c+1, "isomorphic targets");
                target[h] = c+1;
            } while (std::next_permutation(p.begin(),p.end()));
        }
        const Z den=Z(40320)<<200;
        std::vector<Z> scores(masks.size());
        std::vector<unsigned> minima(masks.size());
        std::vector<int> automorphisms(masks.size());
        #pragma omp parallel
        {
            std::vector<int> frequency(data.coordinates), touched;
            #pragma omp for schedule(dynamic,2)
            for (size_t h = 0; h < masks.size(); ++h) {
                unsigned m = masks[h], least = m;
                const unsigned* parts[4];
                for (int c = 0; c < 4; ++c)
                    parts[c] = &images[(128*c + ((m >> (7*c)) & 127))*orders];
                int successes[8]{};
                int stabilizer = 0;
                for (int k = 0; k < orders; ++k) {
                    unsigned g = parts[0][k] | parts[1][k] | parts[2][k] | parts[3][k];
                    least = std::min(least, g);
                    stabilizer += g == m;
                    ++successes[target[g & 32767]];
                    add<0>(g, data, frequency, touched);
                    add<2>(g, data, frequency, touched);
                    add<4>(g, data, frequency, touched);
                    add<6>(g, data, frequency, touched);
                }
                if(successes[1]%1440) std::abort();
                Z score=Z(successes[1])<<200;
                for(auto i:touched){
                    score+=Z(frequency[i])*data.gram[i];
                    frequency[i]=0;
                }
                scores[h]=score;
                touched.clear();
                minima[h] = least;
                automorphisms[h] = stabilizer;
            }
        }
        check(std::set<unsigned>(minima.begin(), minima.end()).size() == masks.size(),
              "catalogue contains isomorphic entries");
        uint64_t labelled = 0;
        for (int a : automorphisms) {
            check(a > 0 && orders % a == 0, "wrong stabilizer");
            labelled += orders / a;
        }
        check(labelled == (1U << 28), "incomplete catalogue");
        for(auto v:scores)std::cout<<decimal(v)<<"\n";
        size_t arg=std::max_element(scores.begin(),scores.end())-scores.begin();
        std::cout<<"mask "<<argv[3]<<" maximum "<<decimal(scores[arg])<<" / "<<decimal(den)<<" on "<<names[arg]<<" index "<<arg<<"\n";
        check(scores[arg]>0 && scores[arg]<den, "bad result");
        Z rem=scores[arg];std::cout<<"decimal floor 0.";
        for(int i=0;i<40;i++){rem*=10;std::cout<<Z(rem/den).get_si();rem%=den;}
        std::cout<<"\n";
        std::cout << "Enumerated " << uint64_t(masks.size())*orders
                  << " orders of " << masks.size() << " hosts, covering "
                  << labelled << " labelled graphs.\n";
    } catch (const std::exception& e) {
        std::cerr << "Verification failed: " << e.what() << '\n';
        return 1;
    }
}
