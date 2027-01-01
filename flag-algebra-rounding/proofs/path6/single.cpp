// Weighted single-vertex recovery test for the directed path with six vertices
#include <bits/stdc++.h>
using namespace std;
using I=int64_t;
using W=__int128;
using V=array<int,7>;
const int M=10,fac=34560,dep=2187;
int link(int i,int j){return ((j-i+7)%7==1)+2*((i-j+7)%7==1);}
struct factor{int c,s,r;};
using word=vector<factor>;
vector<word> segment(int b,int s){
 if(!b)return {{}};
 vector<word> out;
 for(int i=0;i<7;i++){
   if(b>1)out.push_back({{i,s,b}});
   word w;
   for(int j=0;j<b;j++)w.push_back({(i+j)%7,j==(s==1?0:b-1)?s:0,1});
   out.push_back(w);
 }
 return out;
}
struct term{int n=0;I coeff=0; V u{},mult{};I x[5][M]={};};
vector<term> terms;
int Z[M][3];I mono[M];
int fall(int a,int b){return b==0?1:a*fall(a-1,b-1);}
void init(){
 int t=0;
 for(int i=0;i<=3;i++)for(int j=0;j<=3-i;j++,t++){
   int l=3-i-j;
   Z[t][0]=i;Z[t][1]=j;Z[t][2]=l;
   // (15/32 d n^2 + (15/2) p q n)/120. scaled by 3*fac.
   I u=I(3)*fac*(j+l)*fall(i,2),v=I(3)*fac*j*l*i;
   assert(u%(6*256)==0 && v%(6*16)==0);
   mono[t]=u/(6*256)+v/(6*16);
 }
 assert(t==M);
 for(int a=0;a<6;a++)for(auto x:segment(a,2))for(auto y:segment(5-a,1)){
    if(x.size()+y.size()==1)continue;
    bool ok=true;
    for(auto i:x)for(auto j:y)if(i.c==j.c||link(i.c,j.c))ok=false;
    if(!ok)continue;
    word z=x;z.insert(z.end(),y.begin(),y.end());
    term h;h.coeff=I(fac)*dep;
    for(auto [c,s,r]:z){
       assert(1<=r&&r<=4&&!h.mult[c]);
       h.mult[c]=r;int j=h.n++;h.u[j]=c;
       int h1=min(3,r);
       int den=fall(3,h1)*(r==3?4:r==4?27:1);
       assert(h.coeff%den==0);h.coeff/=den;
       for(int i=0;i<M;i++)h.x[j][i]=Z[i][s]*fall(Z[i][0],h1-1);
    }
    terms.push_back(h);
 }
}
struct polynomial{
 I s=0,g[7]={},h=0;
 void add(I a,const V&m){
   s+=a;
   for(int j=0;j<7;j++)if(m[j]){
      I l=a*m[j];g[j]+=l;h+=l*m[j];
   }
 }
};
int check(const V&z,double&u,double&v,double&w,double&j1){
 polynomial F;I b=dep;
 for(int i=0;i<7;i++){
    I v=3;
    for(int j=0;j<7;j++)if(i!=j)v*=Z[z[j]][link(i,j)];
    b-=v;
    V e{};e[i]=5;
    F.add((dep-v)/3*mono[z[i]],e);
    if(v){
       V w={1,1,1,1,1,1,1};w[i]=0;
       for(int j=0;j<7;j++)if(i!=j){w[j]=0;F.add(-v*fac,w);w[j]=1;}
    }
 }
 for(auto&h:terms){
    I a=h.coeff;
    for(int i=0;i<h.n&&a;i++)a*=h.x[i][z[h.u[i]]];
    if(a)F.add(a,h.mult);
 }
 I p=b*fac,s=F.s;
 W D=-W(25)*s*s; I H=7*F.h-25*s;
 for(I j:F.g)D+=W(7)*j*j;
 assert(p>=0&&s>=0&&D>=0&&H>=0);
 if(!p){assert(!s&&!D&&!H);return 0;}
 // The following three integer tests alone imply the bounds. Printed maxima are hints.
 if(5*s>19*p || W(10000)*D>W(7)*281*281*p*p || H>84*p)return -1;
 double A=1.*s/p,B=sqrt(double(D)/7)/p,C=.47*H/7/p;
 u=max(u,A);v=max(v,B);w=max(w,C);j1=max(j1,A+.15*B+.15*.15*C);
 return 1;
}
int main(){
 init();
 int cnt=0,zero=0,bad=0,N=10000000;
 double u=0,v=0,w=0,h=0;
 #pragma omp parallel for schedule(dynamic,6000) reduction(+:cnt,zero,bad) reduction(max:u,v,w,h)
 for(int k=0;k<N;k++){
     V z;int j=k;bool skip=false;
     for(int i=0;i<7;i++){z[i]=j%M;j/=M;if(z[i]<z[0]){skip=true;break;}}
     if(skip)continue;
     int b=check(z,u,v,w,h);
     cnt++;zero+=b==0;bad+=b<0;
 }
 int near=0;
 for(int w=0;w<2187;w++){
    int x=w,st[7];for(int&n:st){n=x%3;x/=3;}
    int c=0,l=6;
    for(int i=0;i<7;i++){
       int t=0;
       for(int j=0;j<7;j++)t+=(i!=j&&st[j]!=link(i,j));
       c+=t==1;l=min(l,t);
    }
    if(l)near=max(near,c);
 }
 cout<<"star: "<<terms.size()<<" profiles, "<<cnt<<" orbit cover, "<<zero<<" zero, "<<bad<<" failed, at most "<<near<<" distance-one labels\n";
 assert(terms.size()==224&&cnt==1978405&&zero==11&&bad==0&&near==2);
 cout<<setprecision(14)<<u<<" "<<v<<" "<<w<<" "<<h<<endl;
}
