// Independent check. Place the marked endpoints FIRST, then add unattached sites.
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=uint64_t;
struct R{U b,c;uint32_t g;int h;};
using Key=tuple<int,U,U>;
int t,n,m;
bool near9(int a,int b){return (a+1)%8==b || (b+1)%8==a;}
struct Test{
 int label[9],pos[9],e[9];
 map<Key,int> out;
 bool err(int j,int k)const{
  return label[j]!=label[k]&&label[j]!=9&&label[k]!=9&&
     near9(label[j],label[k])!=near9(pos[j],pos[k]);
 }
 // Count all maximum matchings on a given set of sites by branching at its first vertex.
 pair<int,int> matching(int mask){
  if(!mask)return {0,1};
  int i=__builtin_ctz(mask);mask^=1<<i;
  auto [h,l]=matching(mask);
  for(int a=mask&e[i];a;a&=a-1){
   auto [v,r]=matching(mask^(a&-a));v++;
   if(v>h){l=0;h=v;}
   if(v==h)l+=r;
  }
  return {h,l};
 }
 void record(){
  memset(e,0,sizeof(e));
  for(int i=0;i<8;i++)for(int j=0;j<i;j++)if(err(j,i))e[j]|=1<<i;
  auto [h,l]=matching(255);
  if(h!=m)return;
  int id=0;
  for(int i=0;i<n;i++)id=id*10+label[i];
  for(int i=1;i<n;i++)for(int j=0;j<i;j++)id=2*id+near9(pos[i],pos[j]);
  vector<int> a[2];
  for(int i=n;i<8;i++){
   int b=0,c=0;
   for(int j=0;j<n;j++){
    if(err(j,i))b+=1<<j;
    if((label[i]==label[j]||label[j]==9)&&near9(pos[i],pos[j]))c+=1<<j;
   }
   a[b==0].push_back(32*label[i]+1+(b?b+16*t*near9(pos[i],pos[n-1]):c));
  }
  auto pack=[](vector<int>&v){sort(v.begin(),v.end());U s=0;for(auto p:v)s=(s<<9)|p;return s;};
  int &u=out[{id,pack(a[0]),pack(a[1])}];if(!u||u>l)u=l;
 }
 void fillmore(int i){
  if(i==8){record();return;}
  for(int u=0;u<8;u++){
   label[i]=u;
   bool ok=true;
   for(int j=n;j<i;j++)if(err(j,i)){ok=false;break;}
   if(ok) fillmore(i+1);
  }
 }
 void fillfree(){
  int q=n;
  for(int i=0;i<8;i++)if(find(pos,pos+n,i)==pos+n)pos[q++]=i;
  assert(q==8);fillmore(n);
 }
 void place(int a,int j,int b){
  pos[0]=0;pos[1]=a;pos[2]=b;
  label[0]=0;label[1]=j;
  if(a==b||!err(0,1))return;
  if(m==1){label[2]=9;fillfree();return;}
  for(int d=1;d<8;d++)if(d!=a&&d!=b){
   pos[3]=d;
   for(int u=0;u<8;u++)for(int v=u+1;v<8;v++){
    label[2]=u;label[3]=v;
    if(err(2,3)){if(!t)fillfree();else{label[4]=9;for(int l=1;l<8;l++)if(l!=a&&l!=b&&l!=d){pos[4]=l;fillfree();}}}
   }
  }
 }
};
int main(int argc,char**argv){
 int mode=atoi(argv[1]);m=mode==1?1:2;t=(mode>0);n=2*m+t;
 map<Key,int> out;
 #pragma omp parallel
 {
 Test test;
 #pragma omp for collapse(3) schedule(dynamic,1)
 for(int a=1;a<=4;a++)for(int j=1;j<=4;j++)for(int b=1;b<8;b++)test.place(a,j,b);
 #pragma omp critical
 for(auto [k,x]:test.out){int&u=out[k];if(!u||u>x)u=x;}
 }
 size_t s=out.size();assert(s>0);
 ifstream f(argv[2],ios::binary);R r;
 while(f.read((char*)&r,sizeof(r))){
  Key k{r.g,r.b,r.c};assert(out.at(k)==r.h);out.erase(k);
 }
 assert(out.empty());cout<<"PASS marked-first check, exterior "<<t<<" records "<<s<<endl;
}

