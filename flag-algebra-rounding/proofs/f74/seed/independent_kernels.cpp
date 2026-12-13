// Independently match the six-point target on each of the 28 subsets, then
// compare every ideal rook graph row with the observed six-bit pattern.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
int pos(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int main(int argc,char**argv){
    if(argc!=5)return 1;int f=stoi(argv[1]),N;ifstream graphs(argv[2]),full(argv[3]),base(argv[4]);base>>N;
    vector<string> B(N);for(auto &v:B)base>>v;
    if(f!=74 || N!=9)throw runtime_error("expected the 3 by 3 rook graph");
    const array<int,6> emb={0,2,8,1,3,4};
    const vector<int> es={1,3,4,12,13,35,45};
    using P=array<int,6>;vector<P> isos[32768];P p{};iota(p.begin(),p.end(),0);
    do{int h=0;for(int e:es)h+=1<<pos(p[e/10],p[e%10]);isos[h].push_back(p);}while(next_permutation(p.begin(),p.end()));
    auto ideal=[&](int i,int j){return i==j?-1:int(B[i][j]-'0');};
    array<int,64> which{};
    for(int b=0;b<64;b++){
        int mn=7;
        for(int c=0;c<N;c++){
            int d=0;
            for(int j=0;j<6;j++)if(c!=emb[j])d+=ideal(c,emb[j])!=(b>>j&1);
            if(!d&&!mn)throw runtime_error("overlapping ideal rows");
            if(d<mn){mn=d;which[b]=c;}
        }
    }
    string name;int count=0;
    while(graphs>>name){
        int G=0;for(int t=0;t<28;t++)if((name[1+t/6]-63)&(32>>(t%6)))G|=1<<t;
        auto edge=[&](int i,int j){return (G>>pos(i,j))&1;};
        int n=0,b=0,s=0;
        for(int y=0;y<8;y++)for(int z=y+1;z<8;z++){
            P root{};int k=0;for(int i=0;i<8;i++)if(i!=y&&i!=z)root[k++]=i;int mask=0;
            for(int j=1;j<6;j++)for(int i=0;i<j;i++)mask+=edge(root[i],root[j])<<pos(i,j);
            for(auto perm:isos[mask]){
                int a=0,t=0;for(int j=0;j<6;j++){a+=edge(y,root[perm[j]])<<j;t+=edge(z,root[perm[j]])<<j;}
                int c=which[a],d=which[t],r=ideal(c,d);
                n++;b+=r>=0&&r!=edge(y,z);s+=9*(c==d)-1;
            }
        }
        string g;array<int,3> row{};full>>g>>row[0]>>row[1]>>row[2];
        if(!full||g!=name||row!=array<int,3>{n,b,s})throw runtime_error("full seed kernel");

        count++;
    }if(count!=12346||full>>name)throw runtime_error("kernel length");
    cout<<"PASS seed kernel against all "<<count<<" hosts for F"<<f<<"\n";
}
