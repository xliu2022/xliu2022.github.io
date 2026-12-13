// Exact enumeration of transitive-triangle-free orientations and ordered flag pairs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#define _Thread_local thread_local
#include <nauty/nauty.h>
using Word=uint64_t;
using Order=std::array<int,8>;
using Adj=std::array<std::array<int,8>,8>;
std::array<Word,29> pw;
int pairs(int n){return n*(n-1)/2;}
unsigned arc(Word word,int i,int j){
    if(i>j)return (3-arc(word,j,i))%3;
    return (word/pw[pairs(j)+i])%3;
}
Adj unpack(Word x,int n){
    Adj a{};
    for(int j=1;j<n;++j)for(int i=0;i<j;++i){a[i][j]=x%3;a[j][i]=(3-x%3)%3;x/=3;}
    return a;
}
bool valid(const Adj& a,int n){
    for(int k=2;k<n;++k)for(int j=1;j<k;++j)if(a[j][k])
        for(int i=0;i<j;++i)if(a[i][j]&&a[i][k]&&!(a[i][j]==a[j][k]&&a[i][k]!=a[i][j]))return false;
    return true;
}
Word encode(const Adj& a,const Order& p,int n){
    Word g=0;
    for(int j=n-1;j>0;--j)for(int i=j-1;i>=0;--i)g=3*g+a[p[i]][p[j]];
    return g;
}
Word key(const Adj& a,int n){
    graph g[8]{},h[8]{};int lab[8],ptn[8],orbits[8];
    DEFAULTOPTIONS_GRAPH(options);options.digraph=TRUE;options.getcanon=TRUE;
    statsblk stats{};
    for(int j=1;j<n;++j)for(int i=0;i<j;++i){
        if(a[i][j]==1)ADDONEARC(g,i,j,1);
        if(a[i][j]==2)ADDONEARC(g,j,i,1);
    }
    densenauty(g,lab,ptn,orbits,&options,&stats,1,n,h);
    if(stats.errstatus)throw std::runtime_error("nauty error");
    Order p{};std::copy(lab,lab+n,p.begin());return encode(a,p,n);
}
struct Host{Word word;int orbit;int assignments;};
int color(const Adj& a,int n,Order& c,int j,int m){
    if(j==n)return 1;
    int total=0;
    for(int k=0;k<m;++k){
        int i=0;
        while(i<j){int d=(k+m-c[i])%m;int s=d==1?1:(d==m-1?2:0);if(a[i][j]!=s)break;++i;}
        if(i==j){c[j]=k;total+=color(a,n,c,j+1,m);}
    }
    return total;
}
std::vector<Order> orders(int n){
    std::vector<Order> ret;Order p{0,1,2,3,4,5,6,7};
    do{ret.push_back(p);}while(std::next_permutation(p.begin(),p.begin()+n));return ret;
}
std::vector<std::vector<Host>> catalogue(int N,int m,const std::string& dir){
    std::vector<std::vector<Host>> all(N+1);all[0]={{0,1,1}};
    for(int n=1;n<=N;++n){
        std::unordered_set<Word> keys;auto ps=orders(n);std::vector<Host> hosts;
        uint64_t labelled=0,check=0;
        for(auto old:all[n-1]){
            for(Word s=0;s<pw[n-1];++s){
                const auto a=unpack(old.word+pw[pairs(n-1)]*s,n);
                if(!valid(a,n))continue;
                labelled+=old.orbit;
                if(!keys.insert(key(a,n)).second)continue;
                Word least=UINT64_MAX;int aut=0;
                for(auto& p:ps){auto w=encode(a,p,n);least=std::min(least,w);aut+=w==old.word+pw[pairs(n-1)]*s;}
                Order c{};int count=m*color(a,n,c,1,m);
                hosts.push_back({least,int(ps.size())/aut,count});check+=ps.size()/aut;
            }
        }
        if(check!=labelled)throw std::runtime_error("orbit sum differs from labelled extensions");
        std::sort(hosts.begin(),hosts.end(),[](auto& x,auto& y){return x.word<y.word;});
        std::ofstream f(dir+"/gallery"+std::to_string(n)+".txt");
        uint64_t mass=0;
        for(auto h:hosts){f<<h.word<<" "<<h.orbit<<" "<<h.assignments<<"\n";mass+=uint64_t(h.orbit)*h.assignments;}
        uint64_t wanted=1;for(int j=0;j<n;++j)wanted*=m;
        if(mass!=wanted)throw std::runtime_error("model mass");
        std::cout<<n<<" hosts "<<hosts.size()<<" labelled "<<labelled<<" tight "<<std::count_if(hosts.begin(),hosts.end(),[](auto h){return h.assignments>0;})<<std::endl;
        all[n]=std::move(hosts);
    }
    return all;
}
struct Block{int t,q,offset,n;Word root;std::unordered_map<Word,int> flag;};
void products(int N,const std::string& dir,const std::vector<std::vector<Host>>& all){
    // Only canonical ordered roots receive blocks. Each flag orbit is indexed by its least tail labelling.
    std::vector<Block> blocks;std::array<std::unordered_map<Word,int>,8> which;
    std::ofstream meta(dir+"/blocks.txt");int offset=0;
    for(int t=N%2;t<=N-2;t+=2){
        int q=(N-t)/2,v=t+q;auto tail=orders(q);
        for(auto root:all[t]){
            Block b{t,q,offset,0,root.word,{}};std::vector<Word> reps;
            for(Word ext=0;ext<pw[pairs(v)-pairs(t)];++ext){
                Word w=root.word+pw[pairs(t)]*ext;
                if(b.flag.count(w))continue;
                auto a=unpack(w,v);if(!valid(a,v))continue;
                for(auto p:tail){
                    Order ord{0,1,2,3,4,5,6,7};
                    for(int i=0;i<q;++i)ord[t+i]=t+p[i];
                    b.flag[encode(a,ord,v)]=b.n;
                }
                reps.push_back(w);++b.n;
            }
            meta<<t<<" "<<b.root<<" "<<b.n;
            for(auto w:reps)meta<<" "<<w;
            meta<<"\n";offset+=b.n*(b.n+1)/2;which[t][b.root]=blocks.size();blocks.push_back(std::move(b));
        }
    }
    auto ps=orders(N);
    std::vector<std::vector<uint32_t>> rows(all[N].size());
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t h=0;h<all[N].size();++h){
        auto a=unpack(all[N][h].word,N);std::vector<int> list;
        for(auto& p:ps){
            Word pre[8]{};for(int j=1;j<N;++j){pre[j+1]=pre[j];for(int i=0;i<j;++i)pre[j+1]+=a[p[i]][p[j]]*pw[pairs(j)+i];}
            for(int t=N%2;t<=N-2;t+=2){
                auto it=which[t].find(pre[t]);if(it==which[t].end())continue;
                const auto& b=blocks[it->second];int q=b.q,v=t+q;
                Word right=pre[t];
                for(int j=t;j<v;++j){
                    for(int i=0;i<j;++i)right+=a[p[i<t?i:i+q]][p[j+q]]*pw[pairs(j)+i];
                }
                int i=b.flag.at(pre[v]),j=b.flag.at(right);if(i>j)std::swap(i,j);
                list.push_back(b.offset+j*(j+1)/2+i);
            }
        }
        std::sort(list.begin(),list.end());auto& row=rows[h];
        for(size_t i=0;i<list.size();){size_t j=i+1;while(j<list.size()&&list[i]==list[j])++j;row.push_back(list[i]);row.push_back(j-i);i=j;}
    }
    std::ofstream f(dir+"/counts.bin",std::ios::binary);
    for(auto& r:rows){uint32_t n=r.size()/2;f.write((char*)&n,4);f.write((char*)r.data(),4*r.size());}
}
int main(int argc,char**argv){
    if(argc!=4)return 1;int n=std::stoi(argv[1]),m=std::stoi(argv[2]);if(n<2||n>7||m<3||m>8)return 2;
    pw[0]=1;for(int i=1;i<=28;++i)pw[i]=3*pw[i-1];
    auto data=catalogue(n,m,argv[3]);products(n,argv[3],data);
}
