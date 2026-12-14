// Structural recognizers using degree sequences, connectivity, and the center of the tree.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using G=array<unsigned,12>;
void check(bool c){if(!c)throw runtime_error("independent census mismatch");}
int count(unsigned a){return __builtin_popcount(a);}
bool connected(const G& g,unsigned set){
    unsigned reached=set&-set;
    for(;;){unsigned more=reached;
        for(unsigned v=reached;v;v&=v-1)more|=g[__builtin_ctz(v)]&set;
        if(more==reached)return reached==set;
        reached=more;
    }
}
array<int,4> classify(const G& graph,int n,unsigned required=0){
    array<int,4> numbers{};
    for(unsigned mask=0;mask<(1u<<n);mask++){
        int k=count(mask);if((mask&required)!=required||(k!=5&&k!=6))continue;
        int ds[6]{},deg[12]{};G comp{};int j=0;
        for(unsigned bits=mask;bits;bits&=bits-1){int v=__builtin_ctz(bits);ds[j++]=deg[v]=count(graph[v]&mask);comp[v]=mask&~(graph[v]|(1u<<v));}
        sort(ds,ds+k);
        if(k==5){
            if(equal(ds,ds+5,array<int,5>{2,2,2,3,3}.begin())&&connected(comp,mask))numbers[2]++;
            if(!equal(ds,ds+5,array<int,5>{1,1,2,3,3}.begin()))continue;
            unsigned tri=0,leaves=0;
            for(int v=0;v<n;v++)if(mask>>v&1){if(deg[v]>1)tri|=1u<<v;else leaves|=1u<<v;}
            bool ok=true;unsigned hit=0;
            for(int v=0;v<n;v++){if(tri>>v&1)ok &= count(graph[v]&tri)==2;if(leaves>>v&1)hit|=graph[v]&tri;}
            if(ok&&count(hit)==2)numbers[1]++;
        }else if(connected(graph,mask)){
            if(equal(ds,ds+6,array<int,6>{1,1,2,2,2,2}.begin()))numbers[0]++;
            if(equal(ds,ds+6,array<int,6>{1,1,1,2,2,3}.begin())){
                unsigned mid=0;int center=-1;
                for(int v=0;v<n;v++)if(mask>>v&1){if(deg[v]==2)mid|=1u<<v;if(deg[v]==3)center=v;}
                if((graph[center]&mid)==mid)numbers[3]++;
            }
        }
    }
    return numbers;
}
int main(int argc,char** argv){
    check(argc==3||argc==4);G P{};const int labels[10]={3,5,9,17,6,10,18,12,20,24};
    for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(!(labels[i]&labels[j]))P[i]|=1u<<j;
    check(classify(P,10)==array<int,4>{0,0,0,60});
    for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){G g=P;g[i]^=1u<<j;g[j]^=1u<<i;auto h=classify(g,10);
        array<int,3>w=P[i]>>j&1?array<int,3>{12,0,0}:array<int,3>{4,6,2};check(equal(w.begin(),w.end(),h.begin()));}
    if(argc==4){
        ofstream out(argv[3]);vector<int> allowed,blind,standard;array<int,1024> tag;
        auto add=[](G g,int pos,int bits){for(int i=0;i<pos;i++)if(bits>>i&1){g[i]|=1u<<pos;g[pos]|=1u<<i;}return g;};
        for(int b=0;b<1024;b++){
            int d=11;tag[b]=-1;
            for(int j=0;j<10;j++){
                int diff=count((P[j]^unsigned(b))&~(1u<<j));
                if(!diff)tag[b]=j;
                d=min(d,diff);
            }
            auto h=classify(add(P,10,b),11,1u<<10);
            if(!h[0]&&!h[1]&&!h[2]){allowed.push_back(b);(d?blind:standard).push_back(b);}
            out<<"R "<<b<<" "<<d<<" "<<h[3]<<" "<<h[0]<<" "<<h[1]<<" "<<h[2]<<"\n";
        }
        for(int b:blind)for(int c:blind)for(int w:{0,1}){
            auto h=classify(add(add(P,10,b),11,c|(w<<10)),12,3u<<10);out<<"B "<<b<<" "<<c<<" "<<w<<" "<<h[3]<<"\n";
        }
        for(int b:standard)for(int c:allowed)if(b!=c && (b^c)!=(1<<tag[b])){
            int w=1-(c>>tag[b]&1);auto h=classify(add(add(P,10,b),11,c|(w<<10)),12,3u<<10);out<<"W "<<b<<" "<<c<<" "<<h[0]<<" "<<h[1]+h[2]<<"\n";
        }
        check(allowed.size()==27&&blind.size()==7&&standard.size()==20);
    }
    ifstream in(argv[1]),ref(argv[2]);string g6,other;int total=0;
    while(in>>g6){G g{};int p=0;for(int j=1;j<8;j++)for(int i=0;i<j;i++,p++)if((g6[1+p/6]-63)>>(5-p%6)&1){g[i]|=1u<<j;g[j]|=1u<<i;}
        array<int,4>x{};ref>>other;for(int&v:x)ref>>v;check(ref&&other==g6&&x==classify(g,8));total++;}
    check(total==12346&&!(ref>>other));cout<<"PASS 45 single edits and 12346 host censuses from degree tests.\n";
}
