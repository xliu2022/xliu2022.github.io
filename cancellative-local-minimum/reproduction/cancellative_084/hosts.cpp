// Enumerate mixed hosts over one graph6 representative for each ordinary shadow.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

using Bits = std::uint64_t;
using Perm = std::array<int, 7>;

struct Orders {
    int n;
    int pair[7][7]{}, triple[7][7][7]{};
    std::vector<int> pair_vertices, triple_vertices;
    std::vector<std::vector<int>> pair_images, triple_images;
    std::vector<Perm> perms;

    explicit Orders(int size) : n(size) {
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            pair[i][j]=pair[j][i]=pair_vertices.size();
            pair_vertices.push_back((1<<i)|(1<<j));
            for (int k=j+1; k<n; ++k) {
                triple[i][j][k]=triple_vertices.size();
                triple_vertices.push_back((1<<i)|(1<<j)|(1<<k));
            }
        }
        Perm p{};
        std::iota(p.begin(),p.end(),0);
        do {
            perms.push_back(p);
            pair_images.emplace_back();
            triple_images.emplace_back();
            for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
                pair_images.back().push_back(pair[p[i]][p[j]]);
                for (int k=j+1; k<n; ++k) {
                    std::array<int,3> t{p[i],p[j],p[k]};
                    std::sort(t.begin(),t.end());
                    triple_images.back().push_back(triple[t[0]][t[1]][t[2]]);
                }
            }
        } while (std::next_permutation(p.begin(),p.begin()+n));
    }

    static Bits image(Bits a, const std::vector<int>& perm) {
        Bits result=0;
        while(a) {
            int i=std::countr_zero(a);
            result |= Bits(1)<<perm[i];
            a &= a-1;
        }
        return result;
    }

    void enumerate(const std::string& line) const {
        Bits graph=0;
        int pos=0;
        for(int j=1;j<n;++j) for(int i=0;i<j;++i,++pos)
            if(((line[1+pos/6]-63) >> (5-pos%6)) & 1) graph |= Bits(1)<<pair[i][j];
        auto clique = [&](int vertices){
            for(std::size_t i=0;i<pair_vertices.size();++i)
                if((vertices & pair_vertices[i])==pair_vertices[i] && !(graph & (Bits(1)<<i)))
                    return false;
            return true;
        };
        std::vector<int> aut;
        for(std::size_t i=0;i<perms.size();++i)
            if(image(graph,pair_images[i])==graph) aut.push_back(i);
        Bits triangles=0;
        std::vector<Bits> conflict(triple_vertices.size(),0);
        for(std::size_t i=0;i<triple_vertices.size();++i) if(clique(triple_vertices[i])) {
            triangles |= Bits(1)<<i;
            for(std::size_t j=0;j<i;++j) {
                int united=triple_vertices[i]|triple_vertices[j];
                if(std::popcount(static_cast<unsigned>(united))==4 && clique(united)) {
                    conflict[i] |= Bits(1)<<j;
                    conflict[j] |= Bits(1)<<i;
                }
            }
        }
        // Two allowed triangles conflict exactly when both lie in a shadow K4.
        std::unordered_set<Bits> seen;
        auto visit = [&](auto&& self, Bits h, Bits left) -> void {
            if(!seen.count(h)) {
                std::cout << n << ' ' << graph << ' ' << h << '\n';
                for(int k:aut) seen.insert(image(h,triple_images[k]));
            }
            while(left) {
                int i=std::countr_zero(left);
                left &= left-1;
                self(self,h|(Bits(1)<<i),left & ~conflict[i]);
            }
        };
        visit(visit,0,triangles);
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::vector<Orders> orders;
    for(int n=0;n<=7;++n) orders.emplace_back(n);
    std::string line;
    while(std::cin>>line) {
        int n=line[0]-63;
        if(n<1 || n>7) return 2;
        orders[n].enumerate(line);
    }
}
