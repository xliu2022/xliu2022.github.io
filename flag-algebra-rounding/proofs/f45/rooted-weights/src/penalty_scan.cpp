// Re-price the three existing Gram combinations at the same upper bound.
// Store minimum exact slack at every nonempty detector count, without division.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using Int=__int128_t;
using Path=filesystem::path;
struct Det { uint64_t lo,hi; uint8_t ns[13],pad[3]; };
static_assert(sizeof(Det)==32);
struct Row { string host; int all=0,two=0; array<Int,3> gaps{}; };
string dec(Int x){
    if(x<0)return "-"+dec(-x);
    string s;do{s+=char('0'+x%10);x/=10;}while(x);
    reverse(s.begin(),s.end());return s;
}
uint64_t graph6(const string& name){
    assert(name.size()==9 && name[0]=='I');
    uint64_t mask=0;
    for(int i=0;i<45;i++)
        mask|=uint64_t(((name[1+i/6]-63)>>(5-i%6))&1)<<i;
    return mask;
}
unsigned induced_card(uint64_t graph,uint64_t keep){
#ifdef __BMI2__
    return _pext_u64(graph,keep);
#else
    unsigned card=0,bit=1;
    while(keep){
        if(graph&(keep&-keep))card|=bit;
        bit<<=1;
        keep&=keep-1;
    }
    return card;
#endif
}
int main(int argc,char**argv){
    assert(argc==6 || argc==7);
    const bool direct=argc==7;
    vector<uint16_t> lookup;
    vector<uint64_t> cards;
    if(direct){
        ifstream table(argv[6],ios::binary);
        lookup.resize(1u<<28);
        table.read(reinterpret_cast<char*>(lookup.data()),lookup.size()*sizeof(uint16_t));
        assert(table && table.peek()==EOF);
        for(int set=0;set<1024;set++)if(__builtin_popcount(set)==8){
            uint64_t keep=0;
            for(int j=1;j<10;j++)for(int i=0;i<j;i++)
                if((set&(1<<i)) && (set&(1<<j)))keep|=uint64_t(1)<<(j*(j-1)/2+i);
            cards.push_back(keep);
        }
        assert(cards.size()==45);
    }
    Path census=argv[1],slacks=argv[2],decks=argv[3];
    ifstream f(argv[4]);array<array<int64_t,12346>,2> lifts;int l;f>>l;assert(l==2);
    for(auto& v:lifts)for(auto& q:v)f>>q;assert(f);
    const Int unit=Int(630)*2*40320*(Int(1)<<44);
    using Buckets=array<array<Row,211>,2>;
    vector<Buckets> mins(32);array<size_t,32> counts{};
    #pragma omp parallel for schedule(dynamic,1)
    for(int k=0;k<32;k++){
        string name="chunk-"+to_string(k/10)+to_string(k%10)+".g6";
        ifstream names(census/name),ds(slacks/(name+".det"),ios::binary),ix;
        if(!direct)ix.open(decks/(name+".ten"),ios::binary);
        Row r;Det d;array<int16_t,48> ids;
        while(names>>r.host){
            ds.read((char*)&d,sizeof(d));assert(ds);
            if(direct){
                uint64_t graph=graph6(r.host);
                for(size_t j=0;j<cards.size();j++)ids[j]=lookup[induced_card(graph,cards[j])];
            }else{
                ix.read((char*)ids.data(),sizeof(ids));assert(ix);
            }
            array<int64_t,2> add{};for(int j=0;j<45;j++){
                assert(ids[j]>=0&&ids[j]<12346);
                for(int k=0;k<2;k++)add[k]+=lifts[k][ids[j]];
            }
            r.all=0;for(auto q:d.ns)r.all+=q;
            r.two=d.ns[2]+d.ns[3];assert(r.all<=210);
            r.gaps[0]=(Int(d.hi)<<64)+d.lo;
            for(int j=0;j<2;j++){
                r.gaps[j+1]=r.gaps[0]-unit*add[j];
                assert(r.gaps[j+1]>=0);
            }
            for(int j=0;j<2;j++){
                auto& old=mins[k][j][j==0?r.all:r.two];
                if(old.host.empty()||old.gaps[j+1]>r.gaps[j+1])old=r;
            }
            counts[k]++;
        }
        assert(names.eof()&&counts[k]>0&&ds.peek()==EOF&&(direct || ix.peek()==EOF));
    }
    size_t total=0;for(auto n:counts)total+=n;assert(total==12005168);
    ofstream out(argv[5]);out<<total<<'\n';
    for(int j=0;j<2;j++)for(int c=0;c<=210;c++){
        Row best;for(auto& chunks:mins){
            auto& t=chunks[j][c];
            if(!t.host.empty()&&(best.host.empty()||t.gaps[j+1]<best.gaps[j+1]))best=t;
        }
        if(best.host.empty())continue;
        out<<j<<' '<<c<<' '<<best.host<<' '<<best.all<<' '<<best.two;
        for(auto g:best.gaps)out<<' '<<dec(g);
        out<<'\n';
    }
    assert(out.good());
}
