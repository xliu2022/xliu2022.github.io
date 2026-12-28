// Sixth-order path local remainders for core defect edges.
// U(J) is the ideal six-tuple with only J wrong, ignoring all edges
// between unmarked tails of the same colour. Empty J is set to zero
// on a non-monochromatic non-transversal (P_6 has no proper module).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int bit(int i,int j){if(i>j)swap(i,j);assert(i<j);return 1<<((j*(j-1)/2)+i);}
bool adj(int i,int j){return abs(i-j)==5|| (i/5==j/5 && (abs(i-j)==1||abs(i-j)==4));}
int path6[1<<15], tern[1<<15],orderb[64], touched[1<<15];
int pairs[15][2];
uint8_t partial[14348907];
int perm(int J,int *P){
 int h=0;for(int e=J;e;e&=e-1){int k=__builtin_ctz(e);h|=bit(P[pairs[k][0]],P[pairs[k][1]]);}
 return h;
}

void init(){
 int P[]{0,1,2,3,4,5};
 do{int g=0;for(int i=0;i<5;i++)g|=bit(P[i],P[i+1]);path6[g]=1;}while(next_permutation(P,P+6));
 assert(accumulate(path6,path6+(1<<15),0)==360);
 for(int j=1;j<6;j++)for(int i=0;i<j;i++){
  int k=__builtin_ctz(bit(i,j));pairs[k][0]=i;pairs[k][1]=j;
  for(int s=0;s<64;s++)if((s>>i&1)&&(s>>j&1))orderb[s]|=bit(i,j);
 }
 for(int g=1;g<32768;g++){
   for(int i=14;i>=0;i--)tern[g]=3*tern[g]+(g>>i&1);
   int i=__builtin_ctz(g);
   touched[g]=touched[g&(g-1)]|(1<<pairs[i][0])|(1<<pairs[i][1]);
 }
 for(int i=0;i<32768;i++)if(path6[i])
   for(int j=0;j<32768;j++)partial[tern[i&~j]+2*tern[j]]=1;
}
struct Measure{
 int J,n,covered,k,low,nmatch;
 vector<int>tr,edge;
 Measure(int j):J(j){
  n=__builtin_popcount(touched[J]);covered=touched[J];k=__builtin_popcount(J);low=k;nmatch=0;
  assert(covered==(1<<n)-1);
  for(int h=J;h;h=(h-1)&J)if(touched[h]==touched[J]){
    int l=__builtin_popcount(h);
    if(l<low)low=l,nmatch=0;
    if(l==low)nmatch++;
  }
  for(int h=J;h;h&=h-1)edge.push_back(h&-h);
  for(int m=0;m<(1<<n);m++)if(__builtin_popcount(m)==3&&__builtin_popcount(J&orderb[m])>=2)
    tr.push_back(J&orderb[m]);
 }
 inline int calc(int M,int Any)const{
  // M has the original (correct) template cross edges, and actual same-cell edges.
  auto U=[&](int J0){
    int free=Any&orderb[touched[J0]^63];
    return int(partial[tern[(M^J0)&~free]+2*tern[free]]);
  };
  int f0=Any?0:path6[M], edgevals[16];
  int out=U(J)-f0;
  for(int e:edge){
   int d=U(e)-f0;
   edgevals[__builtin_ctz(e)]=d;
   out-=d;
  }
  out*=4;
  for(int h:tr){
    int d=U(h)-f0;
    for(int v=h;v;v&=v-1)d-=edgevals[__builtin_ctz(v)];
    out-=max(d*4,d*3);
  }
  return max(out,0);
 }
};
// Cost caps per minimum cover. For m=6 use the sum over all four listed shapes.
int cap(int H,int m){
 int d[6]{};int k=__builtin_popcount(H);
 for(int q=H;q;q&=q-1){
  auto &p=pairs[__builtin_ctz(q)];d[p[0]]++;d[p[1]]++;
 }
 assert(*min_element(d,d+m)>=1);
 int dm=*max_element(d,d+m);
 if(m==4){
  if(k==2)return 20; // 2K2
  assert(k==3&&dm==3);return 14;
 }
 if(m==5){
  if(k==3){assert(dm==2);return 11;} // P3+K2
  assert(k==4&&dm==4);return 23;
 }
 assert(m==6);
 if(k==3)return 10; // 3K2
 if(k==4&&dm==3)return 16; // K13+K2
 if(k==4&&dm==2){
  for(int i=1;i<m;i++)for(int j=0;j<i;j++)if(d[i]==2&&d[j]==2&&(H&bit(i,j)))return 0;
  return 8; // two disjoint 2-edge stars
 }
 if(k==5&&dm==5)return 16; // K15
 return 0;
}
int main(){
 init();
 for(int n=4;n<=5;n++){
  int orbits=0;
  for(int J=0;J<(1<<(n*(n-1)/2));J++){
   if(touched[J]!=(1<<n)-1)continue;
   int P[]={0,1,2,3,4,5};
   bool rep=true;do{if(perm(J,P)<J){rep=false;break;}}while(next_permutation(P,P+n));
   if(!rep)continue;
   orbits++;
   Measure pr(J);
   int allowance=0;
   for(int h=J;h;h=(h-1)&J)
    if(touched[h]==touched[J]&&__builtin_popcount(h)==pr.low)allowance+=cap(h,n);
   int pref=1;for(int i=1;i<n;i++)pref*=10;
   int maximum=0;
   #pragma omp parallel for schedule(dynamic,8) reduction(max:maximum)
   for(int r=0;r<pref;r++){
    // Transitivity fixes the first label at 0.
    int l[6]={};int a=0,any=0,t=r;
    for(int i=1;i<n;i++){
     l[i]=t%10;t/=10;
     for(int j=0;j<i;j++){
      if(l[j]==l[i])any|=bit(i,j);
      if(adj(l[j],l[i]))a|=bit(i,j);
     }
    }
    if(any&J)continue;
    for(int b=any;;b=(b-1)&any){
     int charge=0;
     for(int i=0;i<10;i++)for(int j=i;j<(n==5?i+1:10);j++){
      l[n]=i;if(n==4)l[n+1]=j;
      int g=a|b,same=any;
      for(int u=n;u<6;u++)for(int v=0;v<u;v++){
       if(adj(l[u],l[v]))g|=bit(u,v);
       if(l[u]==l[v])same|=bit(u,v);
      }
      int free=same^any,peak=0;
      for(int e=free;;e=(e-1)&free){
       peak=max(peak,pr.calc(g|e,same));
       if(!e)break;
      }
      charge+=peak*(n==4&&i==j?1:2);
     }
     maximum=max(maximum,charge);
     if(!b)break;
    }
   }
   assert(maximum<=8*allowance);
   cout<<"m="<<n<<" code="<<J<<" covers="<<pr.nmatch<<" peak="<<maximum<<"/8 cap="<<allowance<<"\n";
  }
  assert(orbits==(n==4?7:23));
 }
 int total=0;
 for(int J=0;J<32768;J++)if(touched[J]==63){
  total++;Measure a(J);
  int nb[15]{},s=1,v=a.k;
  for(int T:a.tr){
   v-=__builtin_popcount(T)-1;
   for(int e=T;e;e&=e-1)nb[__builtin_ctz(e)]++;
  }
  for(int e:a.edge)s+=max(0,nb[__builtin_ctz(e)]-1);
  int lim=0;
  for(int h=J;h;h=(h-1)&J)if(touched[h]==63&&__builtin_popcount(h)<=5)lim+=cap(h,6);
  assert(lim>=max(v,s));
 }
 cout<<"PASS remainders on 7 + 23 orbits and "<<total<<" labelled graphs without isolated vertices.\n";
}
