// Independently match the six-point target on each of the 28 subsets, then
// compare every ideal Petersen color row with the observed six-bit pattern.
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
    array<int,6> emb=f==74?array<int,6>{0,2,8,1,3,4}:array<int,6>{1,9,19,0,6,2};
    vector<int> es=f==74?vector<int>{1,3,4,12,13,35,45}:vector<int>{1,2,4,13,15,45};
    using P=array<int,6>;vector<P> isos[32768];P p{};iota(p.begin(),p.end(),0);
    do{int h=0;for(int e:es)h+=1<<pos(p[e/10],p[e%10]);isos[h].push_back(p);}while(next_permutation(p.begin(),p.end()));
    auto ideal=[&](int i,int j){return i==j?-1:int(B[i][j]-'0');};
    vector<int> group(N),weight(N);iota(group.begin(),group.end(),0);
    for(int m=0;m<64;m++){vector<int> matches;for(int i=0;i<N;i++){bool ok=true;for(int j=0;j<6;j++)if(emb[j]!=i&&ideal(i,emb[j])!=(m>>j&1))ok=false;if(ok)matches.push_back(i);}
        if(matches.size()>2)throw runtime_error("expected separated pairs");if(matches.size()==2)group[matches.back()]=matches.front();}
    for(int g:group)weight[g]++;int sq=inner_product(weight.begin(),weight.end(),weight.begin(),0);
    auto rule=[&](int i,int j){if(i==j)return -1;int v=ideal(i,j);for(int k=0;k<N;k++)for(int h=0;h<N;h++)if(group[k]==i&&group[h]==j&&ideal(k,h)!=v)return -1;return v;};
    array<int,64> which{},distance{};
    for(int b=0;b<64;b++){int mn=7;for(int c=0;c<N;c++){int d=0;for(int j=0;j<6;j++)if(c!=emb[j])d+=ideal(c,emb[j])!=(b>>j&1);
        if(d<mn){mn=d;which[b]=group[c];}}distance[b]=mn;}
    string name;int count=0;
    while(graphs>>name){
        int G=0;for(int t=0;t<28;t++)if((name[1+t/6]-63)&(32>>(t%6)))G|=1<<t;
        auto edge=[&](int i,int j){return (G>>pos(i,j))&1;};
        int n=0,b=0,s=0,bb=0,ss=0,u=0,v=0;
        for(int y=0;y<8;y++)for(int z=y+1;z<8;z++){
            P root{};int k=0;for(int i=0;i<8;i++)if(i!=y&&i!=z)root[k++]=i;int mask=0;
            for(int j=1;j<6;j++)for(int i=0;i<j;i++)mask+=edge(root[i],root[j])<<pos(i,j);
            for(auto perm:isos[mask]){
                int a=0,t=0;for(int j=0;j<6;j++){a+=edge(y,root[perm[j]])<<j;t+=edge(z,root[perm[j]])<<j;}
                int c=which[a],d=which[t],r=rule(c,d);bool m=!distance[a],l=!distance[t];int bad=r>=0&&r!=edge(y,z),bal=f==74?9*(c==d)-1:N*N*(c==d)-N*(weight[c]+weight[d])+sq;
                n++;b+=bad;s+=bal;v+=m+l;u+=m!=l;if(m&&l){bb+=bad;ss+=bal;}
            }
        }
        string g;array<int,5> row{};full>>g>>row[0]>>row[1]>>row[2];
        if(g!=name||row!=array<int,5>{n,b,s,0,0})throw runtime_error("full seed kernel");

        count++;
    }if(count!=12346||full>>name)throw runtime_error("kernel length");
    cout<<"PASS seed kernel against all "<<count<<" hosts for F"<<f<<"\n";
}
