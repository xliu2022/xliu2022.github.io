// Generate every labelled triangle-free graph by adding the last vertex.
// The first point is fixed. Do not use graph6, Python's orbit lists or flags.
#include <bits/stdc++.h>
using namespace std;
int pos(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
bool e(int g,int i,int j){return (g>>pos(i,j))&1;}
int pull(int g,const vector<int>&p){
 int z=0;
 for(int j=1;j<int(p.size());j++)for(int i=0;i<j;i++)
   z|=int(e(g,p[i],p[j]))<<pos(i,j);
 return z;
}
using Rec=array<int,5>;
vector<int> host;
vector<bool> seen(1<<28);
vector<vector<int>> orders;
long long labelled;
void extend(int k,int g){
 if(k==8){
  ++labelled;
  if(seen[g])return;
  int best=g;
  for(auto&p:orders){int y=pull(g,p);seen[y]=true;best=min(y,best);}
  host.push_back(best);return;
 }
 int ban[128]={};
 for(int s=0;s<(1<<k);s++){
  if(s){int i=__builtin_ctz(s);ban[s]=ban[s&(s-1)];for(int j=i+1;j<k;j++)if((s>>j&1)&&e(g,i,j))ban[s]=1;}
  if(!ban[s])extend(k+1,g|(s<<pos(0,k)));
 }
}
int reduceG(int h,int n,int r){
 vector<int> a(n);iota(a.begin(),a.end(),0);
 int s=h;
 do{s=min(s,pull(h,a));}while(next_permutation(a.begin()+r,a.end()));
 return s;
}
bool istarget(int g){
 // degree 3,3,2,2,1,1 with the two degree-2 vertices adjacent to both centres
 int d[6]={};
 for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(e(g,i,j))++d[i],++d[j];
 int f[6]={};
 for(int i=0;i<6;i++){
  ++f[d[i]];
  if(d[i]!=3)for(int j=0;j<6;j++)if(i!=j&&e(g,i,j)&&d[j]!=3)return false;
 }
 return f[3]==2&&f[2]==2&&f[1]==2;
}
struct Counts {
 map<Rec,int> t;
 void add(int op,int u,int v=0,int w=0,int a=1){if(a)t[{op,u,v,w,0}]+=a;}
 void dump(ofstream &o){
  int n=t.size();o.write((char*)&n,4);
  for(auto &kv:t){auto a=kv.first;a[4]=kv.second;o.write((char*)a.data(),20);}
 }
};
int main(int argc,char**argv){
 assert(argc==2||argc==3);
 vector<int>a(8);iota(a.begin(),a.end(),0);
 do{orders.push_back(a);}while(next_permutation(a.begin()+1,a.end()));
 extend(1,0);sort(host.begin(),host.end());
 cout<<"orderings "<<orders.size()<<" rooted "<<host.size()<<" labelled "<<labelled<<endl;
 assert(host.size()==2022&&unique(host.begin(),host.end())==host.end());
 static int red[3][1<<21], code[3][1<<21];static bool F[32768];
 for(int i=0;i<32768;i++)F[i]=istarget(i);
 for(int i=0;i<3;i++){
  int m=2+2*i;
  for(int g=0;g<(1<<(m*(m-1)/2));g++)red[i][g]=reduceG(g,m,1);
  for(int h=0;h<(1<<((5+i)*(4+i)/2));h++)code[i][h]=reduceG(h,5+i,m)>>(m*(m-1)/2);
 }
 // Two degree events are conditioned on the first seven positions.
 vector<vector<int>> d(2,vector<int>(1<<21,-1));
 for(int g:host)for(auto &p:orders){
  int h=pull(g,p)&((1<<21)-1);
  for(int j=0;j<2;j++)if(d[j][h]<0){
   vector<int> u{0,1,2,3,4,5,6};int b=reduceG(h,7,j+1);
   do{d[j][pull(h,u)]=b;}while(next_permutation(u.begin()+j+1,u.end()));
  }
 }
 vector<Counts> A(host.size());
 #pragma omp parallel for schedule(dynamic,4)
 for(int i=0;i<(int)host.size();i++){
  int g=host[i];Counts &T=A[i];T.add(99,g);
  for(auto&p:orders){
   int v=pull(g,p),z=v&32767,f=pull(v,{1,2,3,4,5,6});
   T.add(10,0,0,0,F[z]);
   for(int j=0;j<2;j++){
    int k=d[j][v&((1<<21)-1)];assert(k>=0);
    T.add(2*j+1,k);T.add(2*j,k,0,0,e(v,j,7));
    k=pull(v,{0,j?1:6,7});
    T.add(2*j+5,k);T.add(2*j+4,k,0,0,F[j?f:z]);
    T.add(8+j,j?pull(v,{0,1,2,7}):pull(v,{0,1,6,7}),0,0,int(F[j?f:z])-int(F[(j?f:z)^1]));
   }
   for(int j=0;j<3;j++){
    int m=2+2*j,root=v&((1<<(m*(m-1)/2))-1);
    if(red[j][root]!=root)continue;
    int x=v&((1<<((j+5)*(j+4)/2))-1);
    int y=j==0?pull(v,{0,1,5,6,7}):j==1?pull(v,{0,1,2,3,6,7}):pull(v,{0,1,2,3,4,5,7});
    int r=code[j][x],s=code[j][y];if(r>s)swap(r,s);
    T.add(20+m,root,r,s);
   }
  }
  // Two independent groups, chosen among the seven positions.
  int bare=reduceG(pull(g,{1,2,3,4,5,6,7}),7,0);
  for(int x=2;x<256;x+=2)for(int y=2;y<256;y+=2){
   if(x&y)continue;
   int u=__builtin_popcount(x),v=__builtin_popcount(y);
   if(!(u&v&1)||u>v||(u==v&&x>=y))continue;
   int c=0,w=0,k=0;bool ok=true;
   for(int p=1;p<=7;p++){
    if(e(g,p,0)){c+=x>>p&1;w+=y>>p&1;}
    for(int q=1;q<p;q++)if(e(g,p,q)){
     if(((x>>p)&(x>>q)&1)||((y>>p)&(y>>q)&1))ok=false;
     k+=((x>>p)&(y>>q)&1)+((y>>p)&(x>>q)&1);
    }
   }
   if(ok&&k)T.add(30,bare,100*u+10*v+k,0,2*c>u||2*w>v?-1:4);
  }
 }
 ofstream o(argv[1],ios::binary);assert(o);
 for(auto &b:A)b.dump(o);
 if(argc==3){
  vector<array<int,9>> marks(host.size());
  #pragma omp parallel for schedule(dynamic,4)
  for(int i=0;i<(int)host.size();i++){
   int g=host[i];auto &t=marks[i];t.fill(INT_MAX);
   for(auto &p:orders){
    t[0]=min(t[0],pull(g,vector<int>(p.begin()+1,p.end())));
    for(int k=0;k<8;k++){
     vector<int> y(p);for(auto &v:y)v=v==0?k:v==k?0:v;
     t[k+1]=min(t[k+1],pull(g,y));
    }
   }
  }
  ofstream m(argv[2],ios::binary);assert(m);
  for(auto &r:marks)m.write((char*)r.data(),36);
 }
}
