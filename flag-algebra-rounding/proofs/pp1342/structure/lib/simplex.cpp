// Outward integer Bernstein subdivision of the quartic on block masses.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
const int N=7,L=210;
const I scale=100000000000000000LL, d=19883659702772900LL, mu=46410161513775459LL;
const I UNIT=1LL<<52;
const I center[N]={217413,17060,51610,434072,147990,76446,55409};
const int y[N]={1,3,5,7,6,4,2};
int idx[N][N][N][N];

struct Step{int i,j;};
vector<Step> op[N][N];
int id(int a,int b,int c,int d){
    int p[]={a,b,c,d};sort(p,p+4);
    return idx[p[0]][p[1]][p[2]][p[3]];
}
struct Cell{
    I val[L],v[N][N];
    void init(){
        memset(v,0,sizeof v);
        for(int i=0;i<N;i++)v[i][i]=UNIT;
        int u=0;
        for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++)for(int e=c;e<N;e++){
            idx[a][b][c][e]=u;

            bool yes=y[a]<y[e]&&y[e]<y[b]&&y[b]<=y[c]&&b!=6;
            val[u++]=e==0?0:((yes?scale:(a==0&&b==6?mu:0))-d);
        }
        assert(u==L);
        for(int p=0;p<N;p++)for(int q=0;q<N;q++)if(p!=q){
            for(int t=1;t<=4;t++)for(int r=3;r>=t-1;r--)for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
                if((a==p)+(b==p)+(c==p)==r)
                    op[p][q].push_back({id(a,b,c,p),id(a,b,c,q)});
            }
        }
    }
    void cut(int i,int j){
        for(auto t:op[i][j]) { I h=val[t.i]+val[t.j]; val[t.i]=h/2+(h>0 && h%2); }
        for(int k=0;k<N;k++){assert(!((v[i][k]+v[j][k])&1));v[i][k]=(v[i][k]+v[j][k])/2;}
    }
};
long long nodes,inside,outside; int deepest;
constexpr int rad=100;
void solve(Cell&c,int depth){
    ++nodes;deepest=max(depth,deepest);
    I mx=*max_element(c.val,c.val+L);
    if(mx<=0){++outside;return;}
    bool near=true;
    for(int i=0;i<N&&near;i++)for(int j=0;j<N;j++){
        if((__int128)c.v[i][j]*1000000>(__int128)(center[j]+rad)*UNIT || (__int128)c.v[i][j]*1000000<(__int128)(center[j]-rad)*UNIT){near=false;break;}
    }
    if(near){++inside;return;}

    if(depth>155){cerr<<"too deep "<<depth<<" "<<mx<<endl;exit(2);}
    int u=-1,w=-1;
    __int128 best=-1;

    for(int a=0;a<7;a++)for(int b=0;b<a;b++){
        int i=a,j=b;
        if(i==j)continue;
        __int128 dist=0;
        for(int k=0;k<N;k++){__int128 dd=c.v[i][k]-c.v[j][k];dist+=dd*dd;}
        if(dist>best){best=dist;u=i;w=j;}
    }
    if(u<0){cerr<<"positive vertex "<<mx<<" at depth "<<depth<<endl;exit(3);}
    Cell child=c;child.cut(u,w);c.cut(w,u);
    solve(child,depth+1);solve(c,depth+1);
}
int main(){

    Cell c;c.init();solve(c,0);
    cout<<"nodes "<<nodes<<" max depth "<<deepest<<" local "<<inside<<" outside "<<outside<<" radius "<<rad<<endl;
}
