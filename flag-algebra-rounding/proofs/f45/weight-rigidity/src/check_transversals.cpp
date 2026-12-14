// Independent enumeration by Boolean subset sums, checking the rows from the Walsh method.
// Pair counts are formed for literal 21-bit words, including each allowed diagonal bit.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;

int main(int argc,char** argv) {
    assert(argc==4);
    ifstream base(argv[1]), detector(argv[2],ios::binary), table(argv[3]);
    int n; base>>n; assert(n==27);
    array<string,27> B;
    for(auto& row:B) base>>row;
    array<unsigned char,32768> D;
    detector.read(reinterpret_cast<char*>(D.data()),D.size()); assert(detector);
    array<array<int,10>,64> expected;
    for(auto& row:expected) for(int& v:row) table>>v;
    assert(table);
    const vector<int> singles={3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    const vector<pair<int,int>> twins={{0,24},{1,4},{2,5},{6,17},{9,11},{19,20}};
    #pragma omp parallel for schedule(dynamic,1)
    for(int option=0;option<64;option++) {
        auto labels=singles;
        for(int j=0;j<6;j++) labels.push_back(option&(1<<j)?twins[j].second:twins[j].first);
        map<int,int> words;
        for(int i=0;i<27;i++) {
            int w=0,free_bit=0;
            for(int j=0;j<21;j++) {
                if(B[i][labels[j]]=='1') w|=1<<j;
                if(i==labels[j]) free_bit=1<<j;
            }
            words[w]=words[w|free_bit]=i;
        }
        words[0]=27; words[(1<<21)-1]=28;
        assert(words.size()==50);
        vector<int> score(1<<21);
        struct Four {int mask, edges, scale; array<int,4> positions;};
        vector<Four> fours;
        for(int mask=0;mask<(1<<21);mask++) {
            int k=__builtin_popcount(unsigned(mask)); if(k!=4 && k!=5) continue;
            array<int,5> pos{}; int i=0,e=0,scale=1;
            for(int j=0;j<21;j++) if(mask&(1<<j)) {
                for(int l=0;l<i;l++) if(B[labels[pos[l]]][labels[j]]=='1') e|=1<<(i*(i-1)/2+l);
                pos[i++]=j; if(j>=15) scale*=2;
            }
            if(k==4){fours.push_back({mask,e,scale,{pos[0],pos[1],pos[2],pos[3]}});continue;}
            array<int,32> coeff{},lift{};
            for(int bits=0;bits<32;bits++) {
                coeff[bits]=bool(D[e|(bits<<10)]&2);
                for(int t=0;t<5;t++) if(bits&(1<<t)) lift[bits]|=1<<pos[t];
            }
            for(int t=0;t<5;t++) for(int b=0;b<32;b++) if(b&(1<<t)) coeff[b]-=coeff[b^(1<<t)];
            for(int b=0;b<32;b++) score[lift[b]]+=scale*coeff[b];
        }
        for(int step=1;step<(1<<21);step*=2)
            for(int offset=0;offset<(1<<21);offset+=2*step)
                for(int j=0;j<step;j++) score[offset+j+step]+=score[offset+j];
        int minimum=1000000,first=-1;
        for(int w=0;w<(1<<21);w++) {
            assert(score[w]>=0 && (score[w]==0)==bool(words.count(w)));
            if(score[w]>0 && score[w]<minimum){minimum=score[w];first=w;}
        }
        vector<pair<int,int>> values(words.begin(),words.end());
        vector<vector<unsigned char>> nbr(values.size(),vector<unsigned char>(fours.size()));
        for(size_t i=0;i<values.size();i++) for(size_t f=0;f<fours.size();f++)
            for(int t=0;t<4;t++) nbr[i][f]|=((values[i].first>>fours[f].positions[t])&1)<<t;
        array<int,3> ordinary{1000000,1000000,1000000}, disjoint=ordinary;
        for(size_t i=0;i<values.size();i++) for(size_t j=i+1;j<values.size();j++) {
            int a=values[i].second,b=values[j].second;
            if(a==b || min(a,b)>=27) continue;
            int cls=max(0,max(a,b)-26),flip=(cls?cls==1:B[a][b]=='0');
            int cnt=0,skip=0;
            for(size_t z=0;z<fours.size();z++) {
                auto& f=fours[z];
                if(!(D[f.edges|(nbr[i][z]<<6)|(nbr[j][z]<<10)|(flip<<14)]&2)) continue;
                cnt+=f.scale; bool ok=true;
                for(int v:f.positions) if(labels[v]==a||labels[v]==b) ok=false;
                if(ok) skip+=f.scale;
            }
            ordinary[cls]=min(ordinary[cls],cnt);disjoint[cls]=min(disjoint[cls],skip);
        }
        array<int,10> got={option,minimum,first,50,ordinary[0],ordinary[1],ordinary[2],
                           disjoint[0],disjoint[1],disjoint[2]};
        assert(got==expected[option]);
    }
    cout<<"PASS independent subset-sum transform on 134217728 words and literal two-root counts.\n";
}
