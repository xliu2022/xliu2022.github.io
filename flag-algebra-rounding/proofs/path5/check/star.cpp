// Integer certificate for the weighted one-vertex inequality for the oriented five-path.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=int64_t;
using W=__int128;
using V=array<int,6>;
const int M=15,fac=648,dep=4096;
int link(int i,int j){return ((j-i+6)%6==1)+2*((i-j+6)%6==1);}
struct factor{int c,s,r;};
using word=vector<factor>;
vector<word> segment(int b,int s){
 if(!b)return {{}};
 vector<word> out;
 for(int i=0;i<6;i++){
   if(b>1)out.push_back({{i,s,b}});
   word w;
   for(int j=0;j<b;j++)w.push_back({(i+j)%6,j==(s==1?0:b-1)?s:0,1});
   out.push_back(w);
 }
 return out;
}
struct term{
 int n=0;I coeff=0;
 V u{},mult{};
 I x[4][M]={};
};
vector<term> terms;
int Z[15][3];
I mono[15];
int fall(int a,int b){return b==0?1:a*fall(a-1,b-1);}
void init(){
 int t=0;
 for(int i=0;i<=4;i++)for(int j=0;j<=4-i;j++,t++){
   int l=4-i-j;
   Z[t][0]=i;Z[t][1]=j;Z[t][2]=l;
   mono[t]=(fac*4/24/27)*(j+l)*fall(i,3)+(fac*4/24/3)*j*l*fall(i,2);
   // mono is h times 4*fac.
 }
 assert(t==M);
 for(int a=0;a<5;a++)for(auto x:segment(a,2))for(auto y:segment(4-a,1)){
    if(x.size()+y.size()==1)continue;
    bool ok=true;
    for(auto i:x)for(auto j:y)if(i.c==j.c||link(i.c,j.c))ok=false;
    if(!ok)continue;
    word z=x;z.insert(z.end(),y.begin(),y.end());
    term h;h.coeff=fac*dep;
    for(auto [c,s,r]:z){
       assert(1<=r&&r<=3&&!h.mult[c]);
       h.mult[c]=r;int j=h.n++;h.u[j]=c;
       int den=fall(4,r)*(r==3?4:1);
       assert(h.coeff%den==0);h.coeff/=den;
       for(int i=0;i<M;i++)h.x[j][i]=Z[i][s]*fall(Z[i][0],r-1);
    }
    terms.push_back(h);
 }
 assert(terms.size()==108);
}
struct polynomial{
 I s=0,g[6]={},h=0;
 void add(I a,const V&m){
   s+=a;
   for(int j=0;j<6;j++)if(m[j]){
      I l=a*m[j];
      g[j]+=l;h+=l*m[j];
   }
 }
};
int check(const V&z){
 polynomial F;I b=dep;
 for(int i=0;i<6;i++){
    I v=4;
    for(int j=0;j<6;j++)if(i!=j)v*=Z[z[j]][link(i,j)];
    b-=v;
    V e{};e[i]=4;
    F.add((dep-v)/4*mono[z[i]],e);
    if(v){
       V w={1,1,1,1,1,1};w[i]=0;
       for(int j=0;j<6;j++)if(i!=j){w[j]=0;F.add(-v*fac,w);w[j]=1;}
    }
 }
 for(auto&h:terms){
    I a=h.coeff;
    for(int i=0;i<h.n&&a;i++)a*=h.x[i][z[h.u[i]]];
    if(a)F.add(a,h.mult);
 }
 I p=b*fac,s=F.s;
 // D=6 ||G||^2 and H=3V for centered G and projected trace V.
 I D=-16*s*s,H=3*F.h-8*s;
 for(I j:F.g)D+=6*j*j;
 assert(p>=0&&s>=0&&D>=0&&H>=0);
 if(!p){assert(!s&&!D&&!H);return 0;}
 // r=6 ||w-uniform|| <= 3/20.
 // s + r*sqrt(D/6) + .42*r^2 H/3 <= (23/6 + (8/3)r + 5r^2) p.
 // Bound just the two possible positive coefficient differences at r=3/20.
 // 60000*(.42 H/3 -5p)*9/400 = 189H-6750p.
 W x=W(10000)*(23*p-6*s)-max(I(0),189*H-6750*p);
 if(x<0)return -1;
 x+=W(24000)*p;
 return x*x*6>=W(9000)*9000*D?1:-1;
}
int main(){
 init();
 int cnt=0,zero=0,bad=0,N=11390625;
 #pragma omp parallel for schedule(dynamic,6000) reduction(+:cnt,zero,bad)
 for(int k=0;k<N;k++){
     V z;int j=k;bool skip=false;
     for(int i=0;i<6;i++){z[i]=j%M;j/=M;if(z[i]<z[0]){skip=true;break;}}
     if(skip)continue;
     int h=check(z);
     cnt++;zero+=h==0;bad+=h<0;
 }
 int near=0;
 for(int w=0;w<729;w++){
    int x=w,st[6];for(int&n:st){n=x%3;x/=3;}
    int c=0,l=5;
    for(int i=0;i<6;i++){
       int t=0;
       for(int j=0;j<6;j++)t+=(i!=j&&st[j]!=link(i,j));
       c+=t==1;l=min(l,t);
    }
    if(l)near=max(near,c);
 }
 cout<<"star: "<<terms.size()<<" profiles, "<<cnt<<" orbit cover, "<<zero<<" zero, "<<bad<<" failed, at most "<<near<<" distance-one labels\n";
 return !(cnt==2299200&&zero==16&&bad==0&&near==2);
}
