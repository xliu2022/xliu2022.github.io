// Independent cross-check. Different tensor order, split tie breaking, scales,
// and direct binomial substitution instead of repeated averaging.
#include <array>
#include <algorithm>
#include <iostream>
#include <cassert>
#include <vector>
#include <map>
#include <numeric>
using namespace std;
using Z=long long;
using wide=__int128;
using Tup=array<int,4>;
using Data=array<Z,210>;
using Vec=array<Z,7>;
using Vert=array<Vec,7>;
const Vec mid={217413,17060,51610,434072,147990,76446,55409};
const Z S=1LL<<55;
struct Op {int target,m;array<int,5> arg;};
int bin[5][5]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};
vector<Op> table[7][7];
long long visited=0,fine=0;
Data substitute(const Data&a,int x,int y){
    Data b=a;
    for(auto&op:table[x][y]){
        Z s=0;
        for(int r=0;r<=op.m;++r)s+=bin[op.m][r]*a[op.arg[r]];
        const Z h=1LL<<op.m;
        b[op.target]=s<=0?s/h:(s+h-1)/h;
    }
    return b;
}
void certify(const Data&b,Vert v,int dep){
    ++visited;
    if(*max_element(b.begin(),b.end())<=0)return;
    bool small=true;
    for(auto&w:v)for(int k=0;k<7;k++){
        wide error=(wide)w[k]*1000000-(wide)S*mid[k];
        if(error>100*(wide)S||error< -100*(wide)S)small=false;
    }
    if(small){fine++;return;}
    assert(dep<150);
    wide best=-1;
    int x=-1,y=-1;
    for(int i=6;i>=0;i--)for(int j=0;j<i;++j){
        wide dist=0;
        for(int h=0;h<7;h++){wide a=v[i][h]-v[j][h];dist+=a*a;}
        if(dist>best){best=dist;x=i;y=j;}
    }
    Vec w=v[x],h;
    for(int k=0;k<7;k++){Z s=v[x][k]+v[y][k];assert(s%2==0);h[k]=s/2;}
    v[x]=h;certify(substitute(b,x,y),v,dep+1);
    v[x]=w;v[y]=h;certify(substitute(b,y,x),v,dep+1);
}
int main(){
    Data init;Vert v={};
    map<Tup,int> ref;
    int val[]={0,2,4,6,5,3,1};
    for(int i=0;i<7;i++)v[i][i]=S;
    for(int d=0;d<7;d++)for(int c=0;c<=d;c++)for(int b=0;b<=c;b++)for(int a=0;a<=b;a++){
        int num=ref.size();
        ref[{a,b,c,d}]=num;
        vector<int> sample;
        for(int k:{a,b,c,d})sample.push_back(val[k]*10+sample.size());
        bool good=sample[0]<sample[3]&&sample[3]<sample[1]&&sample[1]<sample[2];
        // We use a slightly larger bound on the density of 231.
        Z z=good?1000000000000000LL:0;
        if(a==0&&b==6)z=464101615137755LL;
        init[num]=d==0?0:z-198836597027729LL;
    }
    assert(ref.size()==210);
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j){
        for(auto&it:ref){
            Tup t=it.first;
            int m=count(t.begin(),t.end(),i);
            if(!m)continue;
            Op op={it.second,m,{0}};
            for(int r=0;r<=m;r++){
                Tup z=t;sort(z.begin(),z.end());op.arg[r]=ref.at(z);
                if(r<m)*find(t.begin(),t.end(),i)=j;
            }
            table[i][j].push_back(op);
        }
    }
    certify(init,v,0);
    cout<<"PASS independent simplex nodes "<<visited<<" local "<<fine<<endl;
}
