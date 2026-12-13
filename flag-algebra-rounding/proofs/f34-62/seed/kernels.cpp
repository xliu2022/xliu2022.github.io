// Enumerate all injections of a labelled six-vertex seed, identifying the two
// remaining probes through their six adjacencies to that seed.
#include <array>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <cstdlib>
#include <cmath>
using namespace std;
using P=array<int,8>;
int pos(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int edge(unsigned g,int i,int j){return (g>>pos(i,j))&1;}
int templ(int c,int i,int j){
    if(i==j)return i<3?-1:(c==62);
    if(i<3&&j<3)return 1;
    if(i>=3&&j>=3)return 0;
    return i%3!=j%3;
}
struct Embed{unsigned yes,no; P order;};
int main(int argc,char**argv){
    if(argc!=3)return 2;int f=atoi(argv[1]);if(f!=34&&f!=62)return 2;
    // Canonical class of label 0,1 and their respective triangle and leaves.
    // R0=0, R1=1, R2 is absent; T0 is adjacent to R1, T1 to R0.
    const array<int,6> C=f==34?array<int,6>{0,1,5,4,4,3}:array<int,6>{0,1,3,5,4,4};
    int canon=0;for(int j=0;j<6;j++)for(int i=0;i<j;i++){
        int t=templ(f,C[i],C[j]);if(t<0)throw runtime_error("wildcard within target seed");canon+=t<<pos(i,j);
    }
    int cls[64];
    for(int b=0;b<64;b++){
        int best=7;
        for(int k=0;k<6;k++){
            int v=0;for(int h=0;h<6;h++){int t=templ(f,k,C[h]);if(t!=-1&&t!=((b>>h)&1))v++;}
            if(v<best){best=v;cls[b]=k;}
        }
        for(int k=0;k<6;k++){bool good=true;for(int h=0;h<6;h++){int t=templ(f,k,C[h]);if(t>=0&&t!=((b>>h)&1))good=false;}
            if(good&&cls[b]!=k)throw runtime_error("overlapping ideal profiles");
        }
    }
    vector<Embed> em;P p{};iota(p.begin(),p.end(),0);
    do{if(p[6]<p[7]){unsigned yes=0,no=0;for(int j=0;j<6;j++)for(int i=0;i<j;i++)
        (edge(canon,i,j)?yes:no)|=1u<<pos(p[i],p[j]);em.push_back({yes,no,p});}}while(next_permutation(p.begin(),p.end()));
    ifstream in(argv[2]);string g6;
    while(in>>g6){
        unsigned g=0;for(int k=0;k<28;k++)g|=unsigned(bool((g6[1+k/6]-63)&(32>>(k%6))))<<k;
        int count=0,bad=0,size=0;
        for(auto& z:em)if((g&z.yes)==z.yes&&!(g&z.no)){
            auto color=[&](int i){int b=0;for(int h=0;h<6;h++)b|=edge(g,z.order[i],z.order[h])<<h;return cls[b];};
            const int i=color(6),j=color(7),v=templ(f,i,j);
            count++;bad+=v>=0&&v!=edge(g,z.order[6],z.order[7]);
            // Kernel for squared class masses is scaled by 27, sum r_i^2=5/27.
            size+=27*(i==j)-3*(i<3?1:2)-3*(j<3?1:2)+5;
        }
        cout<<g6<<' '<<count<<' '<<bad<<' '<<size<<'\n';
    }
}
