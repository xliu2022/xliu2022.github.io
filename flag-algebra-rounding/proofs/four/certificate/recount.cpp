// Independent audit of the coefficient table. Visit all 8! labellings, retaining
// the permutations whose ordered roots have the specified canonical type.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using Word = uint32_t;
using Key = uint64_t;
using Perm = array<int,8>;

int edge(int a, int b) {
    if (a>b) swap(a,b);
    return b*(b-1)/2+a;
}
Word extract(Word source, Word mask) {
#ifdef __BMI2__
    return _pext_u32(source,mask);
#else
    Word result=0, position=1;
    while (mask) {
        Word first=mask & -mask;
        if (source & first) result |= position;
        mask ^= first;
        position <<= 1;
    }
    return result;
#endif
}
int factorial(int n) {
    int x=1;
    for (int i=2;i<=n;++i) x*=i;
    return x;
}
Key key(int tag,int f,int g) {
    return (Key(tag)<<32) | (Key(min(f,g))<<16) | Key(max(f,g));
}
struct Convention {
    int t;
    Word root=0,wing1=0,wing2=0;
    vector<int> type_weight, flag_name;
    explicit Convention(int size) : t(size) {
        int q=(8-t)/2, skip=t*(t-1)/2, m=(t+q)*(t+q-1)/2-skip;
        root=(1U<<skip)-1;
        for (int j=t;j<t+q;++j) for (int i=0;i<j;++i) {
            wing1 |= 1U<<edge(i,j);
            wing2 |= 1U<<edge(i<t?i:i+q,j+q);
        }
        type_weight.assign(root+1,0);
        for (Word g=0;g<=root;++g) {
            Perm p; iota(p.begin(),p.end(),0);
            int stabilizer=0; bool minimal=true;
            do {
                Word h=0;
                for (int j=0;j<t;++j) for (int i=0;i<j;++i)
                    if (g&(1U<<edge(p[i],p[j]))) h|=1U<<edge(i,j);
                if (h<g) {minimal=false; break;}
                stabilizer+=(h==g);
            } while (next_permutation(p.begin(),p.begin()+t));
            if (minimal) type_weight[g]=factorial(t)/stabilizer;
        }
        flag_name.resize(1U<<m);
        for (Word f=0;f<flag_name.size();++f) {
            Perm p; iota(p.begin(),p.end(),0);
            Word smallest=f;
            do {
                Word h=0;
                for (int j=t;j<t+q;++j) for (int i=0;i<j;++i)
                    if (f&(1U<<(edge(p[i],p[j])-skip))) h |= 1U<<(edge(i,j)-skip);
                smallest=min(smallest,h);
            } while (next_permutation(p.begin()+t,p.begin()+t+q));
            flag_name[f]=smallest;
        }
    }
};
struct Swap {
    Word lower=0,higher=0;
    int index;
    explicit Swap(int i): index(i) {
        for (int j=0;j<i;++j) lower|=1U<<edge(i,j);
        for (int j=i+2;j<8;++j) higher|=1U<<edge(i,j);
    }
    Word apply(Word g) const {
        Word a=(g^(g>>index))&lower, b=(g^(g>>1))&higher;
        return g^a^(a<<index)^b^(b<<1);
    }
};
vector<Swap> adjacent_transpositions() {
    Perm p,direction; iota(p.begin(),p.end(),0); direction.fill(-1);
    vector<Swap> moves;
    for (;;) {
        int index=-1, label=-1;
        for (int i=0;i<8;++i) {
            int v=p[i], j=i+direction[v];
            if (0<=j && j<8 && p[j]<v && v>label) {index=i; label=v;}
        }
        if (index<0) break;
        int j=index+direction[label];
        moves.emplace_back(min(index,j));
        swap(p[index],p[j]);
        for (int v=label+1;v<8;++v) direction[v]*=-1;
    }
    return moves;
}
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    ifstream in(argv[1],ios::binary);
    if (!in) return 2;
    vector<Word> graphs;
    vector<vector<array<int32_t,4>>> expected;
    string line;
    while (getline(cin,line)) {
        if (line.size()!=6 || line[0]!='G') return 2;
        Word g=0;
        for (int k=0;k<28;++k)
            if ((line[1+k/6]-63)&(1<<(5-k%6))) g|=1U<<k;
        int32_t rows;
        if(!in.read(reinterpret_cast<char*>(&rows),4) || rows<=0) return 2;
        expected.emplace_back(rows);
        if(!in.read(reinterpret_cast<char*>(expected.back().data()),16*rows)) return 2;
        graphs.push_back(g);
    }
    if (in.peek()!=EOF) return 2;
    vector<Convention> conventions;
    for (int t:{0,2,4,6}) conventions.emplace_back(t);
    auto swaps=adjacent_transpositions();
    if (swaps.size()!=40319) return 2;
    int mismatches=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:mismatches)
    for (int h=0;h<int(graphs.size());++h) {
        unordered_map<Key,int> count;
        for (auto &v:expected[h]) count[key(v[0],v[1],v[2])]-=v[3];
        Word g=graphs[h];
        for (size_t i=0;;++i) {
            for (auto &c:conventions) {
                int rt=g&c.root, multiplicity=c.type_weight[rt];
                if (!multiplicity) continue;
                int f=c.flag_name[extract(g,c.wing1)], j=c.flag_name[extract(g,c.wing2)];
                count[key((c.t<<16)+rt,f,j)]+=multiplicity;
            }
            if (i==swaps.size()) break;
            g=swaps[i].apply(g);
        }
        for (auto &v:count) if (v.second) {++mismatches; break;}
    }
    cout<<"Independent recount: "<<graphs.size()<<" graphs, "<<swaps.size()+1
        <<" labellings per graph, "<<mismatches<<" mismatches."<<endl;
    return mismatches!=0;
}
