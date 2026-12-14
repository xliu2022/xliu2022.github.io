// Independent audit. Enumerate realized tail graphs directly, over all 45
// possible marked color pairs. Recognize the target by its leaves and centre.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<int,4>;using Key=array<int,6>;
bool f26[1024][32];
int ix(int a,int b){if(a>b)swap(a,b);return (1<<(b*(b-1)/2+a));}
constexpr int labels[]={3,5,9,17,6,10,18,12,20,24};
void require(bool x){if(!x)throw runtime_error("charge audit failed");}
bool tree(int m){
    if(__builtin_popcount(unsigned(m))!=5)return false;
    int adj[6]={},d[6]={};
    for(int j=0;j<6;j++)for(int i=0;i<j;i++)if(m&ix(i,j)){
        adj[i]|=1<<j;adj[j]|=1<<i;d[i]++;d[j]++;
    }
    for(int c=0;c<6;c++)if(d[c]==3){
        int arms=0,shorts=0;
        for(int j=0;j<6;j++)if(adj[c]>>j&1){
            if(d[j]==1)shorts++;
            if(d[j]==2)for(int k=0;k<6;k++)if((adj[j]>>k&1)&&d[k]==1)arms++;
        }
        if(shorts==1&&arms==2)return true;
    }
    return false;
}
bool intersecting(int e){
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)if(e&ix(i,j))
        for(int k=0;k<5;k++)for(int l=0;l<k;l++)
            if(l!=i&&l!=j&&k!=i&&k!=j&&(e&ix(k,l)))return false;
    return true;
}
int main(int argc,char**argv){
    if(argc!=2)return 1;
    map<Key,Row> saved;ifstream in(argv[1]);Key key;
    while(in>>key[0]){
        for(int i=1;i<6;i++)in>>key[i];Row v;for(int&n:v)in>>n;
        require(saved.emplace(key,v).second);
    }
    for(int g=0;g<1024;g++)for(int h=0;h<32;h++)f26[g][h]=tree(g+1024*h);
    bool meet[1024];for(int e=0;e<1024;e++)meet[e]=intersecting(e);
    vector<array<int,10>> autos;array<int,5> perm{0,1,2,3,4};
    do{
        array<int,10> image{};
        for(int i=0;i<10;i++){
            int m=0;for(int b=0;b<5;b++)if(labels[i]>>b&1)m+=1<<perm[b];
            image[i]=find(begin(labels),end(labels),m)-begin(labels);
        }
        if(image[0]==0)autos.push_back(image);
    }while(next_permutation(perm.begin(),perm.end()));
    require(autos.size()==12);int verified=0;
    for(int a=0;a<10;a++)for(int b=a+1;b<10;b++){
        auto canon=autos[0];pair<int,int> minimal={10,10};
        for(auto t:autos){
            auto p=minmax(t[a],t[b]);
            if(make_pair(p.first,p.second)<minimal){minimal={p.first,p.second};canon=t;}
        }
        for(int c=0;c<10;c++)for(int d=c;d<10;d++)for(int f=d;f<10;f++){
            array<int,5> color{a,b,c,d,f};int clean=0,fixed=0,standard=0,own=0;
            for(int i=0;i<5;i++){
                if(!color[i])own|=1<<i;
                if(!(labels[0]&labels[color[i]]))standard|=1<<i;
                for(int j=0;j<i;j++)if(color[i]!=color[j]){
                    fixed|=ix(i,j);if(!(labels[color[i]]&labels[color[j]]))clean|=ix(i,j);
                }
            }
            Row worst[32]{};int upper[32]={},lower[32];fill(begin(lower),end(lower),1);
            for(int g=0;g<1024;g++)if((g&fixed)==clean)for(int h=0;h<32;h++){
                int u=f26[g][h],profit=int(f26[g][standard|(h&own)])-u;
                upper[h]=max(upper[h],u);lower[h]=min(lower[h],profit);
            }
            for(int g=0;g<1024;g++){
                int e=(g&fixed)^clean;
                if(!(e&1)||!meet[e])continue;
                int multiplicity=__builtin_popcount(unsigned(e));
                for(int h=0;h<32;h++){
                    int r=standard|(h&own);
                    int u=f26[g][h],j=int(f26[g][r])-u,ui=f26[g^e][h],ji=int(f26[g^e][r])-ui;
                    Row cost{u-upper[h],lower[h]-j,u-ui,ji-j};
                    for(int k=0;k<4;k++)worst[h][k]=max(worst[h][k],60*cost[k]/multiplicity);
                }
            }
            for(int h=0;h<32;h++){
                array<pair<int,int>,3> tail{};
                for(int t=0;t<3;t++)tail[t]={canon[color[t+2]],(h>>(t+2))&1};
                sort(tail.begin(),tail.end());int first=h%4;if(canon[a]>canon[b])first=first/2+2*(first%2);
                int mask=first;for(int r=0;r<3;r++)mask+=tail[r].second<<(r+2);
                Key kk{minimal.first,minimal.second,tail[0].first,tail[1].first,tail[2].first,mask};
                auto it=saved.find(kk);Row cap{};if(it!=saved.end())cap=it->second;
                int orders=c==f?1:(c==d||d==f?3:6);
                for(int k=0;k<4;k++)require(orders*worst[h][k]==cap[k]);verified++;
            }
        }
    }
    require(verified==45*220*32);
    cout<<"PASS "<<verified<<" ordered-root-bit tests, four joint charges, all marked color pairs\n";
}
