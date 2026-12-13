// Independently count the same products by choosing the root vertices first.
// The two sets of tail vertices are unordered and all root embeddings are used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Order=std::array<int,8>;
using Graph=std::array<std::array<unsigned,8>,8>;
int pairs(int k){return k*(k-1)/2;}
int bit(int i,int j){return pairs(std::max(i,j))+std::min(i,j);}
void check(bool b,const char* why){if(!b)throw std::runtime_error(why);}
uint32_t read_u32(std::istream& in){
    uint32_t v;check(bool(in.read(reinterpret_cast<char*>(&v),4)),"truncated product file");return v;
}
struct Type{int size,offset;std::vector<int> flags;};
struct Roots{Order root{},outside{};};
struct Embedding{int type=-1;std::vector<Order> orders;};
struct Group{
    int t,q,weight;
    std::vector<Embedding> embedding;
    std::vector<Type> types;
    std::vector<Roots> subsets;
    std::vector<std::pair<Order,Order>> splits;
    Group(int r):t(r),q((8-r)/2),weight(2),embedding(1<<pairs(t)){
        for(int j=1;j<=q;++j)weight*=j*j;
        for(int s=0;s<256;++s)if(__builtin_popcount(unsigned(s))==t){
            Roots a;int l=0,h=0;
            for(int i=0;i<8;++i)if((s>>i)&1)a.root[l++]=i;else a.outside[h++]=i;
            subsets.push_back(a);
        }
        for(int s=1;s<(1<<(2*q));s+=2)if(__builtin_popcount(unsigned(s))==q){
            Order a{},b{};int i=0,j=0;
            for(int h=0;h<2*q;++h)if((s>>h)&1)a[i++]=h;else b[j++]=h;
            splits.emplace_back(a,b);
        }
    }
    void type(int raw,Type&& spec){
        int id=types.size();types.push_back(std::move(spec));
        std::vector<int> p(t);std::iota(p.begin(),p.end(),0);
        do{
            unsigned image=0;
            for(int j=1;j<t;++j)for(int i=0;i<j;++i)
                image|=((raw>>(pairs(j)+i))&1)<<bit(p[i],p[j]);
            auto& item=embedding[image];
            check(item.type<0||item.type==id,"repeated root class");item.type=id;
            Order v{};std::copy(p.begin(),p.end(),v.begin());item.orders.push_back(v);
        }while(std::next_permutation(p.begin(),p.end()));
    }
    void count(const Graph& h,std::vector<int>& remaining)const{
        for(const auto& s:subsets){
            unsigned raw=0;
            for(int j=1;j<t;++j)for(int i=0;i<j;++i)
                raw|=h[s.root[i]][s.root[j]]<<(pairs(j)+i);
            const auto& e=embedding[raw];const auto& spec=types[e.type];
            for(const auto& p:e.orders){
                Order order{};for(int j=0;j<t;++j)order[j]=s.root[p[j]];
                auto flag=[&](const Order& tail){
                    int w=0;
                    for(int j=t;j<t+q;++j){
                        order[j]=s.outside[tail[j-t]];
                        for(int i=0;i<j;++i)w|=h[order[i]][order[j]]<<(pairs(j)-pairs(t)+i);
                    }
                    return spec.flags[w];
                };
                for(const auto& split:splits){
                    int a=flag(split.first),b=flag(split.second);
                    int high=std::max(a,b);
                    int index=spec.offset+high*(high+1)/2+std::min(a,b);
                    remaining[index]-=weight;
                    if(remaining[index]<0)throw std::runtime_error("flag product multiplicity too small");
                }
            }
        }
    }
};
struct Row{Graph graph{};std::vector<std::pair<int,int>> entries;};

int main(int argc,char** argv){
    if(argc!=4)return 1;
    std::ifstream meta(argv[1]),gallery(argv[2]),direct(argv[3],std::ios::binary);
    std::vector<Group> groups;for(int t:{0,2,4,6})groups.emplace_back(t);
    int blocks,offset=0;meta>>blocks;check(blocks==170,"expected all 170 blocks");
    for(int k=0;k<blocks;++k){
        int t,raw,n,nflag;check(bool(meta>>t>>raw>>n>>nflag),"short metadata");
        check(t>=0&&t<=6&&t%2==0&&n>0&&n<=272&&nflag==(1<<(pairs((8+t)/2)-pairs(t))),"flag dimensions");
        Type spec{n,offset,std::vector<int>(nflag)};
        for(int& f:spec.flags)check(bool(meta>>f)&&f>=0&&f<n,"invalid tail flag");
        groups[t/2].type(raw,std::move(spec));offset+=n*(n+1)/2;
    }
    for(const auto& group:groups)for(const auto& e:group.embedding)check(e.type>=0,"missing root type");
    std::string graph;std::vector<Row> gallery_rows;uint64_t total=0;
    while(gallery>>graph){
        check(graph.size()==6 && graph[0]=='G',"graph6 order");Row row;
        for(int j=1;j<8;++j)for(int i=0;i<j;++i){
            int k=pairs(j)+i;row.graph[i][j]=row.graph[j][i]=((graph[1+k/6]-63)>>(5-k%6))&1;
        }
        unsigned nnz=read_u32(direct);
        for (int target : {62, 63, 66, 72, 73, 74, 75, 77}) {
            unsigned count=0;
            for (int subset=0; subset<256; ++subset) {
                if (__builtin_popcount(unsigned(subset)) != target/10) continue;
                int edges=0;
                for(int j=1;j<8;++j)for(int i=0;i<j;++i)
                    if ((subset & (1<<i)) && (subset & (1<<j))) edges+=row.graph[i][j];
                count += edges == target%10;
            }
            check(read_u32(direct)==count,"induced subset count mismatch");
        }
        for(unsigned j=0;j<nnz;++j){
            unsigned c=read_u32(direct),v=read_u32(direct);
            check(c<unsigned(offset)&&v>0&&v<=40320,"invalid product coordinate");
            row.entries.emplace_back(c,v);
        }
        total+=nnz;gallery_rows.push_back(std::move(row));
    }
    check(gallery_rows.size()==12346&&direct.peek()==EOF,"catalogue size or trailing data");
    #pragma omp parallel
    {
        std::vector<int> remaining(offset);
        #pragma omp for schedule(dynamic,4)
        for(size_t j=0;j<gallery_rows.size();++j){
            const auto& row=gallery_rows[j];
            for(auto [i,v]:row.entries){
                check(remaining[i]==0,"duplicate coordinate");remaining[i]=v;
            }
            for(const auto& g:groups)g.count(row.graph,remaining);
            for(auto [i,v]:row.entries)check(remaining[i]==0,"flag product multiplicity too large");
        }
    }
    std::cout<<total<<"\n";
}
