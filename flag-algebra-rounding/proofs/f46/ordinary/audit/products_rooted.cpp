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
struct Result {vector<int> data;};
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
    ifstream catalog(argv[2]);string g6;vector<uint32_t> hosts;
    while(catalog>>g6){require(g6.size()==6&&g6[0]=='G');uint32_t g=0;
        for(int j=0;j<28;j++)if((g6[j/6+1]-63)&(1<<(5-j%6)))g|=1u<<j;
        hosts.push_back(g);
    }
    require(hosts.size()==12346);
    vector<Result> answer(hosts.size());
    #pragma omp parallel for schedule(dynamic,8)
    for(int h=0;h<int(hosts.size());h++){
        auto g=hosts[h];auto &r=answer[h];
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
    for(const auto &r:answer){int32_t header[1]={int(r.data.size()/2)};
        of.write(reinterpret_cast<const char*>(header),sizeof(header));
        of.write(reinterpret_cast<const char*>(r.data.data()),sizeof(int)*r.data.size());
    }
    require(bool(of));cout<<"Independent rooted-set counts complete on "<<hosts.size()<<" graphs.\n";
}
