// Independent rooted extension counts, all 27-cube orbit adjacencies and old Bernstein charges.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
using Mask=uint32_t;
const Mask ALL=(1u<<27)-1;
int bit(int i,int j){return max(i,j)*(max(i,j)-1)/2+min(i,j);}
int pc(Mask p){return __builtin_popcount(p);}
struct Term{Mask mask,ones;};
struct Row{int rep,wt,size,dist,five;array<int,27> nbr,q,leaf;};
int main(int argc,char **argv){
    assert(argc==3);ifstream in(argv[1]);int n;in>>n;assert(n==27);array<string,27> b;for(auto &s:b)in>>s;
    array<Mask,27> adj{};vector<Mask> canon;for(int i=0;i<27;i++){
        for(int j=0;j<27;j++)if(b[i][j]=='1')adj[i]|=1u<<j;
        assert(pc(adj[i])==10);canon.push_back(adj[i]);canon.push_back(adj[i]|(1u<<i));}
    int ng,N;in>>ng>>N;assert(ng==4&&N==5486);array<array<array<Mask,512>,3>,4> perm{};
    for(auto &tab:perm){
        array<int,27> g;for(auto &s:g)in>>s;auto a=g;sort(a.begin(),a.end());
        for(int i=0;i<27;i++){assert(a[i]==i);for(int j=0;j<27;j++)assert(b[i][j]==b[g[i]][g[j]]);}
        for(int k=0;k<3;k++)for(int m=1;m<512;m++)tab[k][m]=tab[k][m&(m-1)]|(1u<<g[9*k+__builtin_ctz(m)]);
    }
    vector<Row> rows(N);for(auto &r:rows)in>>r.rep>>r.wt>>r.size;assert(in);
    vector<uint16_t> ids(1u<<27,65535);uint64_t total=0;vector<Mask> orbit;orbit.reserve(51840);
    for(int o=0;o<N;o++){
        auto &r=rows[o];assert(ids[r.rep]==65535);orbit.clear();orbit.push_back(r.rep);ids[r.rep]=o;
        for(size_t i=0;i<orbit.size();i++){auto x=orbit[i];for(auto &t:perm){
            auto u=t[0][x&511]|t[1][(x>>9)&511]|t[2][x>>18];if(ids[u]==65535){ids[u]=o;orbit.push_back(u);}}}
        assert(orbit.size()==size_t(r.size));total+=orbit.size();
        r.dist=27;for(auto c:canon)r.dist=min(r.dist,pc(c^r.rep));assert((r.wt==0)==(r.dist==0));
    }
    assert(total==(1u<<27));
    array<unsigned char,32768> isF{};array<int,6> p={0,1,2,3,4,5};
    do{int h=0;for(auto [i,j]:array<pair<int,int>,6>{{{0,1},{0,2},{1,3},{2,3},{0,4},{1,5}}})h|=1<<bit(p[i],p[j]);isF[h]=1;}
    while(next_permutation(p.begin(),p.end()));
    vector<Term> five;array<vector<Term>,27> two;
    auto enumerate=[&](array<int,5> a,int duplicate){
        int base=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++)if(b[a[i]][a[j]]=='1')base|=1<<bit(i,j);
        for(int m=0;m<32;m++){
            if(duplicate>=0&&(m&3)!=1)continue;
            if(!isF[base|(m<<10)])continue;
            Mask all=0,s=0;
            for(int i=duplicate<0?0:2;i<5;i++){all|=1u<<a[i];if(m>>i&1)s|=1u<<a[i];}
            (duplicate<0?five:two[duplicate]).push_back({all,s});
        }
    };
    for(int v=0;v<27;v++)for(int w=v+1;w<27;w++)for(int x=w+1;x<27;x++){
        for(int y=x+1;y<27;y++)for(int z=y+1;z<27;z++)enumerate({v,w,x,y,z},-1);
        for(int i=0;i<27;i++)if(v!=i&&w!=i&&x!=i)enumerate({i,i,v,w,x},i);
    }
    assert(five.size()==77760);for(auto &t:two)assert(t.size()==640);
    #pragma omp parallel for schedule(dynamic,16)
    for(int o=0;o<N;o++){
        auto &r=rows[o];Mask s=r.rep;
        for(auto t:five)r.five+=(s&t.mask)==t.ones;
        for(int j=0;j<27;j++){
            r.nbr[j]=ids[s^(1u<<j)];int q=0;for(auto t:two[j])q+=(s&t.mask)==t.ones;
            r.q[j]=q;r.leaf[j]=pc(s&(ALL^adj[j]^(1u<<j)));
        }
    }
    ofstream f(argv[2]);for(const auto &r:rows){f<<r.rep<<' '<<r.wt<<' '<<r.size<<' '<<r.dist<<' '<<r.five;
        for(int j=0;j<27;j++)f<<' '<<r.nbr[j]<<' '<<r.q[j]<<' '<<r.leaf[j];f<<'\n';}
    assert(f.good());cout<<"covered "<<total<<" codes, 5486 orbits, 77760 transversal and 27 x 640 double-part terms\n";
}
