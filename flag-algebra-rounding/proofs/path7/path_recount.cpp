// Recount the products by choosing a root tuple and a subset of its complement.
// The catalogue and product generator are not included or linked into this code.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Word=uint64_t;
struct Host{Word code;int orbit,color;};
using Adj=std::array<std::array<int,7>,7>;
struct Type{int block,offset;std::map<Word,int> flags;};
int fact[]={1,1,2,6,24,120,720,5040};
Adj decode(Word c,int n){
    Adj a{};
    for(int j=1;j<n;++j)for(int i=0;i<j;++i){
        int s=c%3;c/=3;a[i][j]=s;a[j][i]=(3-s)%3;
    }
    return a;
}
Word readword(const Adj& a,const std::vector<int>& p){
    Word s=0;
    for(int j=int(p.size())-1;j>0;--j)for(int i=j-1;i>=0;--i)s=s*3+a[p[i]][p[j]];
    return s;
}
bool allowed(const Adj& a,int n){
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(a[i][j]==1)
        for(int k=0;k<j;++k)if(a[i][k]==1&&a[k][j])return false;
    return true;
}
std::vector<int> sequence(int n){std::vector<int> v;for(int i=0;i<n;++i)v.push_back(i);return v;}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::string dir=argv[1];std::map<std::pair<int,Word>,Type> types;
    std::ifstream b(dir+"/blocks.txt");std::string line;int offset=0,idx=0;
    while(std::getline(b,line)){
        std::istringstream s(line);int t,d;Word root,w;s>>t>>root>>d;int v=(7+t)/2;
        Type block{idx++,offset,{}};
        for(int j=0;j<d;++j){
            s>>w;auto a=decode(w,v);auto p=sequence(v);
            do{auto z=readword(a,p);if(block.flags.count(z)&&block.flags[z]!=j)throw std::runtime_error("duplicate flag");block.flags[z]=j;}
            while(std::next_permutation(p.begin()+t,p.end()));
        }
        types[{t,root}]=std::move(block);offset+=d*(d+1)/2;
    }
    std::vector<Host> previous{{0,1,1}},hosts;
    for(int n=1;n<=7;++n){
        std::ifstream in(dir+"/gallery"+std::to_string(n)+".txt");hosts.clear();Host h{};
        while(in>>h.code>>h.orbit>>h.color)hosts.push_back(h);
        Word power=1,sigs=1;for(int j=0;j<(n-1)*(n-2)/2;++j)power*=3;for(int j=0;j<n-1;++j)sigs*=3;
        uint64_t labelled=0,from_parent=0;
        #pragma omp parallel for reduction(+:from_parent) schedule(dynamic,4)
        for(size_t k=0;k<previous.size();++k)for(Word z=0;z<sigs;++z)
            if(allowed(decode(previous[k].code+z*power,n),n))from_parent+=previous[k].orbit;
        #pragma omp parallel for reduction(+:labelled) schedule(dynamic,4)
        for(size_t k=0;k<hosts.size();++k){
            auto h0=hosts[k];if(k&&hosts[k-1].code>=h0.code)throw std::runtime_error("gallery order");
            Adj a=decode(h0.code,n);if(!allowed(a,n))throw std::runtime_error("transitive triangle");
            auto p=sequence(n);int aut=0;
            do{auto z=readword(a,p);if(z<h0.code)throw std::runtime_error("noncanonical host");aut+=z==h0.code;}
            while(std::next_permutation(p.begin(),p.end()));
            if(h0.orbit*aut!=fact[n])throw std::runtime_error("orbit size");
            labelled+=h0.orbit;
        }
        if(labelled!=from_parent)throw std::runtime_error("missing host");
        previous=hosts;
    }
    // Count all 8^7 colour maps directly, indexed by their labelled ternary word.
    std::map<Word,int> colours;auto vertices=sequence(7);
    for(unsigned k=0;k<(1u<<21);++k){
        int c[7];for(int i=0;i<7;++i)c[i]=(k>>(3*i))&7;
        Adj a{};for(int j=1;j<7;++j)for(int i=0;i<j;++i){int d=(c[j]-c[i]+8)%8;a[i][j]=(d==1)+2*(d==7);}
        ++colours[readword(a,vertices)];
    }
    for(const auto& h:hosts)if(colours[h.code]!=h.color)throw std::runtime_error("colour count");
    std::ifstream raw(dir+"/counts.bin",std::ios::binary);std::vector<std::vector<uint32_t>> stored;
    for(size_t h=0;h<hosts.size();++h){uint32_t n=0;raw.read((char*)&n,4);stored.emplace_back(2*n);raw.read((char*)stored.back().data(),8*n);}
    if(!raw||raw.peek()!=EOF)throw std::runtime_error("binary length");
    #pragma omp parallel for schedule(dynamic,4)
    for(size_t z=0;z<hosts.size();++z){
        Adj a=decode(hosts[z].code,7);std::map<int,int> sums;
        for(int t:{1,3,5}){
            const int q=(7-t)/2;
            for(int mask=1;mask<128;++mask)if(__builtin_popcount(unsigned(mask))==t){
                std::vector<int> root,remaining;for(int v=0;v<7;++v)((mask>>v)&1?root:remaining).push_back(v);
                do{
                    auto type=types.find({t,readword(a,root)});if(type==types.end())continue;
                    for(int choice=0;choice<(1<<(2*q));++choice)if(__builtin_popcount(unsigned(choice))==q){
                        auto left=root,right=root;
                        for(int i=0;i<2*q;++i)((choice>>i)&1?left:right).push_back(remaining[i]);
                        int u=type->second.flags.at(readword(a,left)),v=type->second.flags.at(readword(a,right));
                        if(u<v)std::swap(u,v);
                        sums[type->second.offset+u*(u+1)/2+v]+=fact[q]*fact[q];
                    }
                }while(std::next_permutation(root.begin(),root.end()));
            }
        }
        std::vector<uint32_t> out;for(auto x:sums){out.push_back(x.first);out.push_back(x.second);}
        if(out!=stored[z])throw std::runtime_error("flag products differ");
    }
    std::cout<<"Independent catalogue, all 2097152 colourings, and flag entries on "<<hosts.size()<<" hosts agree.\n";
}
