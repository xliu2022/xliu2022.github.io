// Additional independent census. Append each possible ninth neighbourhood
// to every eight-vertex representative. Test the cycle by walking around it.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <set>
using namespace std;
using Vec=array<int,9>;
using Row=array<int,10>;
int low(int x){assert(x);return __builtin_ctz(x);}
int pc(int x){return __builtin_popcount(x);}
bool cycle(const Vec&a,int S,Vec&order){
    assert(pc(S)==7);
    for(int u=S;u;u&=u-1)if(pc(a[low(u)]&S)!=2)return false;
    order[0]=low(S);
    int seen=1<<order[0];
    for(int i=1;i<7;i++){
        int candidates=S&a[order[i-1]]&~seen;
        if(!candidates)return false;
        order[i]=low(candidates);seen|=1<<order[i];
    }
    return (a[order[6]]>>order[0])&1;
}
int label(const Vec&a,int x,const Vec&order){
    // Test all 28 possible positions by direct set intersection.
    int hit=0;
    for(int j=1;j<8;j++)for(int i=0;i<j;i++){
        int pos=(1<<i)+(1<<j);
        bool ok=true;
        for(int k=0;k<7;k++){
            int q=(1<<k)+(1<<((k+1)%7));
            if(pos!=q && bool(q&pos)!=bool((a[x]>>order[k])&1)){ok=false;break;}
        }
        if(ok){assert(!hit);hit=pos;}
    }
    return hit;
}
int del(const Vec&a,int x){
    int g=0;
    for(int j=8;j>=1;--j)if(j!=x)
        for(int i=j-1;i>=0;--i)if(i!=x)
            g=2*g+((a[j]>>i)&1);
    return g;
}
int main(int argc,char **argv){
    assert(argc==5);
    ifstream in(argv[1]);vector<Vec> hosts;
    for(string s;in>>s;){
        Vec a{};
        int p=0;assert(s.size()==6 && s[0]=='G');
        for(int j=1;j<8;j++)for(int i=0;i<j;i++,p++)
            if((s[1+p/6]-63)&(1<<(5-p%6))){a[i]|=1<<j;a[j]|=1<<i;}
        hosts.push_back(a);
    }
    assert(hosts.size()==12346);
    ifstream f(argv[2],ios::binary);vector<uint16_t> tab(1<<28);f.read((char*)tab.data(),tab.size()*2);assert(f);
    vector<array<int,2>> r(hosts.size());set<Row> all;
    long long hits=0;
    #pragma omp parallel reduction(+:hits)
    {
        set<Row> rows;
        #pragma omp for schedule(dynamic,12)
        for(int h=0;h<(int)hosts.size();h++){
            Vec order;
            for(int i=0;i<8;i++){
                if(!cycle(hosts[h],255^(1<<i),order))continue;
                r[h][0]++;r[h][1]+=!label(hosts[h],i,order);
            }
            for(int w=0;w<256;w++){
                Vec a=hosts[h];
                for(int i=0;i<8;i++)a[i]|=((w>>i)&1)<<8;
                a[8]=w;
                int z=0;
                for(int i=0;i<9;i++)for(int j=0;j<i;j++){
                    if(!cycle(a,511^(1<<i)^(1<<j),order))continue;
                    int p=label(a,i,order),q=label(a,j,order);
                    if(p && q && p!=q && bool(p&q)!=bool((a[i]>>j)&1))z++;
                }
                if(!z)continue;
                hits++;Row row{};row[0]=z;
                for(int i=0;i<9;i++)row[1+i]=tab[del(a,i)];
                assert(row[9]==h);
                sort(row.begin()+1,row.end());
                rows.insert(row);
            }
        }
        #pragma omp critical
        all.insert(rows.begin(),rows.end());
    }
    ofstream e(argv[3]),g(argv[4]);
    for(auto x:r)e<<x[0]<<' '<<x[1]<<'\n';
    for(auto x:all){for(auto y:x)g<<y<<' ';g<<'\n';}
    assert(e && g && all.size()==50);
    cout<<"Direct one-vertex extensions "<<256*hosts.size()<<" hit "<<hits<<" rows "<<all.size()<<endl;
}
