
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=unsigned long long;
inline int adj(int i,int j){return (abs(i-j)==1||abs(i-j)==8);}
struct Rec{
 U bad,clean;
 unsigned group;
 int n;
 bool operator<(const Rec&r)const{return tie(group,bad,clean,n)<tie(r.group,r.bad,r.clean,r.n);}
};
static int n,m,t,H,num;
using Codes=vector<Rec>;
int f[9];
void work(int it,Codes &out){
 int c[9],p[9];
 int z=it;
 if(t){p[2*H]=m==9?8:it%8;if(m==8)z/=8;}
 int x=-1;
 for(int i=0;i<m;i++){
  if(t&&i==p[2*H]){c[i]=9;continue;}
  c[i]=++x==0?0:z%9;if(x)z/=9;
 }
 if(t==0&&m==9&&c[8]<c[1])return; // reflect around 0
 int e[40],h=0,v=0;
 for(int i=0;i<m;i++)if(c[i]!=9)
 for(int j=0;j<i;j++)if(c[i]!=c[j]&&c[j]!=9&&adj(c[i],c[j])!=adj(i,j)){
  e[h++]=(1<<i)|(1<<j);v|=e[h-1];
 }
 if(h<H)return;
 int nmatch=0;
 pair<int,int> matches[160];
 if(H==1){
  for(int i=0;i<h;i++)for(int j=0;j<i;j++)if(!(e[i]&e[j]))return;
  for(int i=0;i<h;i++)matches[nmatch++]={e[i],0};
 }else{
  for(int i=1;i<h;i++)for(int j=0;j<i;j++)if(!(e[i]&e[j])){
   for(int k=0;k<j;k++)if(!((e[i]|e[j])&e[k]))return;
   matches[nmatch++]={e[i],e[j]};
   if(nmatch>=150)abort();
  }
 }
 for(int a=0;a<nmatch;a++)
 for(int b=0;b<(H==2?4:2);b++){
  int w=b&2?matches[a].second:matches[a].first,s=b&2?matches[a].first:matches[a].second;
  p[b&1]=__builtin_ctz(w);p[1-(b&1)]=__builtin_ctz(w&(w-1));
  int o=c[p[0]],sgn=(c[p[1]]-o+9)%9<=4?1:-1;
  auto lab=[&](int i){return c[i]==9?9:(9+sgn*(c[i]-o))%9;};
  if(s){p[2]=__builtin_ctz(s);p[3]=__builtin_ctz(s&(s-1));if(lab(p[2])>lab(p[3]))swap(p[2],p[3]);}
  unsigned group=0;
  int roots=0;
  for(int i=0;i<n;i++){group=group*10+lab(p[i]);roots|=1<<p[i];}
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)group=group*2+adj(p[i],p[j]);
  int cd[7],bd[7],nc=0,nb=0;
  for(int i=0;i<m;i++)if(!(roots>>i&1)){
   int mask=0,own=0;
   for(int j=0;j<n;j++){
    int l=p[j];
    if(c[i]==c[l]||c[l]==9)own|=adj(i,l)<<j;
    else mask|=(adj(i,l)!=adj(c[i],c[l]))<<j;
   }
   if(mask)bd[nb++]=lab(i)*32+mask+(t?16*adj(i,p[2*H]):0);
   else cd[nc++]=lab(i)*32+own;
  }
  sort(cd,cd+nc);sort(bd,bd+nb);
  U g=0,j=0;
  for(int i=0;i<nc;i++)g=g*512+cd[i]+1;
  for(int i=0;i<nb;i++)j=j*512+bd[i]+1;
  out.push_back({j,g,group,nmatch});
 }
}
int main(int argc,char**argv){
 m=atoi(argv[1]);t=atoi(argv[2]);H=t==1?1:2;t=(t>0);n=t+2*H;
 num=1;for(int i=1;i<m-t;i++)num*=9;
 if(t&&m==8)num*=8;
 Codes all;
 #pragma omp parallel
 {
 Codes cs;
 #pragma omp for schedule(dynamic,5000)
 for(int i=0;i<num;i++)work(i,cs);
 sort(cs.begin(),cs.end());
 #pragma omp critical
 all.insert(all.end(),cs.begin(),cs.end());
 }
 sort(all.begin(),all.end());
 int u=0;
 for(auto &r:all){
 if(u&&tie(r.group,r.bad,r.clean)==tie(all[u-1].group,all[u-1].bad,all[u-1].clean))continue;
 all[u++]=r;
 }
 cerr<<m<<" "<<t<<" "<<u<<" of "<<all.size()<<"\n";
 ofstream out(argv[3],ios::binary);out.write((char*)&all[0],u*sizeof(Rec));
}
