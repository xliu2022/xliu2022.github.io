// Independent product counter. Choose the set of roots first, transport its
// labelled type, and split the complement as two unordered sets of equal size.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Perm=array<int,8>;
struct Block {int start, size; vector<int> flag;};
struct Route {int block; Perm order;};
struct Placement {uint32_t yes,no; array<int,4> root; int x,y;};
struct Result {int p=0,k=0,edge=0; vector<int> data;};
int place(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int fact(int k){int v=1;for(int i=1;i<=k;i++)v*=i;return v;}
void require(bool b){if(!b)throw runtime_error("inconsistent enumerator input");}
int edge(uint32_t g,int x,int y){return (g>>place(x,y))&1;}
int main(int argc,char **argv){
    require(argc==4);
    ifstream fd(argv[1]);int count; require(bool(fd>>count));vector<Block> blocks;
    array<vector<vector<Route>>,7> atlas;
    for(int t:{0,2,4,6})atlas[t].resize(1<<(t*(t-1)/2));
    int next=0;
    for(int h=0;h<count;h++){
        int t,canon,n,c;require(bool(fd>>t>>canon>>n>>c));
        require(t==0||t==2||t==4||t==6);
        Block b{next,n,vector<int>(c)}; next+=n*(n+1)/2;
        for(int &v:b.flag)require(bool(fd>>v)&&v>=0&&v<n);
        blocks.push_back(move(b));
        Perm o{};iota(o.begin(),o.end(),0);
        do{
            int input=0;
            for(int j=1;j<t;j++)for(int i=0;i<j;i++)
                if(edge(canon,i,j))input|=1<<place(o[i],o[j]);
            atlas[t][input].push_back({h,o});
        }while(next_permutation(o.begin(),o.begin()+t));
    }
    vector<Placement> masks;
    Perm o{};iota(o.begin(),o.end(),0);
    const int model=(1<<place(0,1))|(1<<place(0,3))|(1<<place(0,4))|(1<<place(1,2))|(1<<place(1,5));
    do{if(o[6]<o[7]){
            uint32_t yes=0,no=0;
            for(int j=1;j<6;j++)for(int i=0;i<j;i++)
                (edge(model,i,j)?yes:no)|=1u<<place(o[i],o[j]);
            masks.push_back({yes,no,{o[3],o[0],o[1],o[2]},o[6],o[7]});
    }}while(next_permutation(o.begin(),o.end()));
    require(masks.size()==20160);
    array<int,16> classes{};
    for(int s=0;s<16;s++){
        int best=5;
        for(int t=0;t<4;t++){
            int dist=0;for(int j=0;j<4;j++)if(j!=t)dist+=((s>>j)&1)!=(abs(j-t)==1);
            if(dist<best){best=dist;classes[s]=t;}
        }
    }
    ifstream catalog(argv[2]);string g6;vector<uint32_t> hosts;
    while(catalog>>g6){require(g6.size()==6&&g6[0]=='G');uint32_t g=0;
        for(int j=0;j<28;j++)if((g6[j/6+1]-63)&(1<<(5-j%6)))g|=1u<<j;
        hosts.push_back(g);
    }
    require(hosts.size()==12346);
    vector<Result> answer(hosts.size());
    #pragma omp parallel for schedule(dynamic,8)
    for(int h=0;h<int(hosts.size());h++){
        auto g=hosts[h];auto &r=answer[h];r.edge=__builtin_popcount(g);
        for(const auto &v:masks)if((g&v.yes)==v.yes&&!(g&v.no)){
            auto color=[&](int x){int s=0;for(int i=0;i<4;i++)s|=edge(g,x,v.root[i])<<i;return classes[s];};
            int i=color(v.x),j=color(v.y);bool bad=(i!=j||i==0||i==3)&&(edge(g,v.x,v.y)!=(abs(i-j)==1));
            r.p++;r.k+=9*bad+18*(i==j)-(i==0||i==3?6:3)-(j==0||j==3?6:3)+5;
        }
        map<int,int> freq;
        for(int set=0;set<256;set++){
            int t=__builtin_popcount(unsigned(set));if(t%2||t>6)continue;
            Perm root{},tail{};int nr=0,nt=0;
            for(int v=0;v<8;v++){if(set&(1<<v))root[nr++]=v;else tail[nt++]=v;}
            int raw=0;for(int j=1;j<t;j++)for(int i=0;i<j;i++)raw|=edge(g,root[i],root[j])<<place(i,j);
            const int q=nt/2;
            for(const auto &route:atlas[t][raw]){
                const auto &b=blocks[route.block];Perm mapped{};
                for(int i=0;i<t;i++)mapped[i]=root[route.order[i]];
                vector<int> code(1<<nt);
                for(int split=0;split<(1<<nt);split++)if(__builtin_popcount(unsigned(split))==q){
                    int bit=0,value=0,used=t;
                    for(int j=0;j<nt;j++)if(split&(1<<j)){
                        for(int k=0;k<used;k++)value|=edge(g,mapped[k],tail[j])<<bit++;
                        mapped[used++]=tail[j];
                    }
                    code[split]=b.flag[value];
                }
                int all=(1<<nt)-1;
                for(int split=0;split<=(all>>1);split++)if(__builtin_popcount(unsigned(split))==q){
                    int i=code[split],j=code[all^split];if(i<j)swap(i,j);
                    freq[b.start+i*(i+1)/2+j]+=2*fact(q)*fact(q);
                }
            }
        }
        for(auto [coord,num]:freq){r.data.push_back(coord);r.data.push_back(num);}
    }
    ofstream of(argv[3],ios::binary);
    for(const auto &r:answer){int32_t header[4]={int(r.data.size()/2),r.p,r.k,r.edge};
        of.write(reinterpret_cast<const char*>(header),sizeof(header));
        of.write(reinterpret_cast<const char*>(r.data.data()),sizeof(int)*r.data.size());
    }
    require(bool(of));cout<<"Independent rooted-set counts complete on "<<hosts.size()<<" graphs.\n";
}
