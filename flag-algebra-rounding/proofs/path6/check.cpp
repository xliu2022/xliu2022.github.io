// An independent verifier for oriented-path inequalities. No generated tables.
// It tests one-vertex extensions of ALL order-six representatives. It only
// skips an extension when some deletion (possibly after reversal) has
// strictly smaller canonical six-word, retaining all ties.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using I=__int128_t;
using L=long long;
using T=array<int,7>;
const L K=1LL<<36, A=1LL<<46;
const I QQ=I(K)*K, SCALE=QQ/A;
const int den=2801;
int powers[16];
string out(I x){
 if(x<0)return "-"+out(-x);
 if(x<10)return string(1,char('0'+x));
 return out(x/10)+char('0'+x%10);
}
void yes(bool v){if(!v)throw runtime_error("invalid certificate or catalogue");}
struct Graph{
 int a[7][7]={};
 Graph(int w=0,int n=6){
   for(int j=1;j<n;j++)for(int i=0;i<j;i++){a[i][j]=w%3;w/=3;a[j][i]=(3-a[i][j])%3;}
 }
 void extend(int w){for(int i=0;i<6;i++){a[i][6]=w%3;w/=3;a[6][i]=(3-a[i][6])%3;}}
 int word(const T&p,int n,int start=1)const{
    int s=0;
    for(int j=n-1;j>=start;j--)for(int i=j-1;i>=0;i--)s=3*s+a[p[i]][p[j]];
    return s;
 }
 Graph transpose()const{Graph b;for(int i=0;i<7;i++)for(int j=0;j<7;j++)b.a[i][j]=a[j][i];return b;}
};
T id={0,1,2,3,4,5,6};
struct Orbit{
 vector<int> codes,keys;vector<T> back;
 vector<vector<T>> order;
 void setup(int n,int s=0){
   int skip=s*(s-1)/2;int h=powers[n*(n-1)/2-skip];keys.assign(h,-1);
   if(s==0&&n<=5)order.resize(h);
   for(int i=0;i<h;i++)if(keys[i]<0){
      int b=codes.size();codes.push_back(i);Graph g(i*powers[skip],n);T p=id;
      do{
        int w=g.word(p,n,max(s,1));
        yes(keys[w]==-1||keys[w]==b);
        keys[w]=b;
        if(!order.empty()){
          T x=id;for(int j=0;j<n;j++)x[p[j]]=j;
          order[w].push_back(x);
        }
      }while(next_permutation(p.begin()+s,p.begin()+n));
   }
 }
};
Orbit catalog[7],extra[7],two;
struct Block{
 int d=0;vector<I> g;
 void init(int j,int n){
    int ix,b,r;cin>>ix>>b>>r;yes(cin.good() && ix==j && b==n && r>=0 && r<=n+16);
    d=b;if(!r)return;
    vector<L> f(d*r);
    for(L &u:f){cin>>u;yes(cin.good()&&u>=-32*K&&u<=32*K);}
    g.assign(d*d,0);
    for(int a=0;a<d;a++)for(int b=0;b<=a;b++){
       I t=0;
       for(int k=0;k<r;k++)t+=I(f[a*r+k])*f[b*r+k];
       if(a==b)yes(t<=1024*QQ);
       g[a*d+b]=g[b*d+a]=t;
    }
 }
 I at(int i,int j)const{return g.empty()?I(0):g[i*d+j];}
};
Block G[635];
vector<I> V;
vector<int> back6;vector<I> six;vector<bool> path6;
struct Step{T roots;vector<T> pairs;};
vector<Step> choices[7];
int offset[7]={0,45,0,46,0,53,0};
vector<L> coeff;
bool isPath(const Graph&g,int n,T&p){
 int f[7]={},d[7]={},next[7];
 fill(next,next+7,-1);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(g.a[i][j]==1){
    if(++f[i]>1||++d[j]>1)return false;
    next[i]=j;
 }
 int x=find(d,d+n,0)-d;if(x==n)return false;
 for(int i=0;i<n;i++){if(x==-1)return false;p[i]=x;x=next[x];}
 return x==-1;
}
vector<T> path5;
void prepare(){
 powers[0]=1;for(int i=1;i<16;i++)powers[i]=powers[i-1]*3;
 for(int i=1;i<=6;i++)catalog[i].setup(i);
 yes(catalog[6].codes.size()==21480&&catalog[5].codes.size()==582);
 two.setup(4,2);
 for(int r:{1,3,5}){
   int k=(7-r)/2;extra[r].setup(k+r,r);
   for(int mask=1;mask<128;mask++)if(__builtin_popcount(mask)==r){
      Step z;T u=id;
      int x=0,y=0;
      for(int j=0;j<7;j++)if(mask>>j&1)z.roots[x++]=j;else u[y++]=j;
      // Anchor the first non-root in the first extension.
      for(int sp=1;sp<(1<<y);sp+=2)if(__builtin_popcount(sp)==k){
        T v=id;int h=r,j=r+k;
        for(int l=0;l<y;l++)if(sp>>l&1)v[h++]=u[l];else v[j++]=u[l];
        z.pairs.push_back(v);
      }
      choices[r].push_back(z);
   }
 }
 path5.resize(powers[10]);
 for(int z=0;z<powers[10];z++){
    T p=id;if(!isPath(Graph(z,5),5,p))p[0]=-1;path5[z]=p;
 }
 L Q,D;int n;cin>>Q>>D>>n;yes(cin.good()&&Q==K&&D==A&&n==4);
 coeff.resize(n);for(L&v:coeff){cin>>v;yes(cin.good()&&v>=-A&&v<=A);}
 yes(coeff==vector<L>{17684962451404LL,18392360949LL,413579334314LL,-24282575707LL});
 for(int b=0;b<45;b++)G[b].init(b,b==0?7:b<3?126:81);
 for(int r:{1,3,5})for(int j=0;j<int(catalog[r].codes.size());j++){
   int k=offset[r]+j;G[k].init(k,extra[r].codes.size());
 }
 string end;yes(!(cin>>end));
 int n6=catalog[6].codes.size();back6.resize(n6);six.resize(n6);
 path6.resize(n6);
 for(int i=0;i<n6;i++){
   Graph g(catalog[6].codes[i]);T p=id;
   back6[i]=catalog[6].keys[g.transpose().word(id,6)];
   path6[i]=isPath(g,6,p);
 }
 #pragma omp parallel for schedule(dynamic,32)
 for(int i=0;i<n6;i++){
   Graph g(catalog[6].codes[i]);I z=0;T p=id;
   do{
      T tail={p[3],p[4],p[5],0,0,0,0};
      z+=G[0].at(catalog[3].keys[g.word(p,3)],catalog[3].keys[g.word(tail,3)]);
      int w=g.word(p,4);
      if(w%3<2){
         T other={p[0],p[1],p[4],p[5],0,0,0};
         z+=G[1+w%3].at(two.keys[w/3],two.keys[g.word(other,4,2)]);
      }
      int f=catalog[4].keys[w];
      if(catalog[4].codes[f]==w){
         T q=p;swap(q[4],q[5]);
         z+=G[3+f].at(g.word(p,5,4),g.word(q,5,4));
      }
   }while(next_permutation(p.begin(),p.begin()+6));
   six[i]=z;
 }
}
inline int edge(int i,int j){
 int d=(j-i+7)%7;
 return int(d==1)+2*int(d==6);
}
int part(const Graph&g,const T&p,int y){
 if(g.a[y][p[0]]==g.a[y][p[1]]&&g.a[y][p[0]]==g.a[y][p[2]]&&g.a[y][p[0]]==g.a[y][p[3]]&&g.a[y][p[0]]==g.a[y][p[4]])return 7+g.a[y][p[0]];
 int a=-1;
 for(int i=0;i<7;i++){
    int j=0;for(;j<5;j++)if(i!=j && g.a[y][p[j]]!=edge(i,j))break;
    if(j==5){yes(a<0);a=i;}
 }
 return a;
}
I seven(const Graph&g){
 I cost=0;
 for(int r:{1,3,5}){
   int l=(7-r)/2,n=r+l;
   for(auto&z:choices[r]){
     int root=g.word(z.roots,r);
     auto&orders=catalog[r].order[root];
     int block=offset[r]+catalog[r].keys[root];
     if(G[block].g.empty())continue;
     I acc=0;
     for(const T&t:orders){
        T u=id;for(int i=0;i<r;i++)u[i]=z.roots[t[i]];
        for(auto&h:z.pairs){
           for(int j=r;j<n;j++)u[j]=h[j];
           int a=extra[r].keys[g.word(u,n,r)];
           for(int j=r;j<n;j++)u[j]=h[j+l];
           int b=extra[r].keys[g.word(u,n,r)];
           acc+=G[block].at(a,b);
        }
     }
     int d=choices[r].size()*z.pairs.size()*orders.size();
     yes(5040%d==0);
     cost+=acc*(5040/d);
   }
 }
 return cost;
}
I scores(const Graph&g,const int*cards){
 // Score in units of 1/(2 * 5040 * 2801 * 1000 * K^2), doubled for reversal-invariant terms.
 int e=0,f=0,m=0;
 I gram=0;
 for(int i=0;i<7;i++){
   int d=0;for(int j=0;j<7;j++)d+=g.a[i][j]!=0;
   e+=d;
   if(path6[cards[i]]){f++;m+=d;}
   gram+=six[cards[i]]+six[back6[cards[i]]];
 }
 gram+=seven(g)+seven(g.transpose());
 int n=0,loss=0,imb=0;
 for(auto&z:choices[5]){
   T p=path5[g.word(z.roots,5)];if(p[0]<0)continue;
   for(int i=0;i<5;i++)p[i]=z.roots[p[i]];
   int x=z.pairs[0][5],y=z.pairs[0][6];int i=part(g,p,x),j=part(g,p,y);
   for(int rep=0;rep<2;rep++){
     n++;bool ok=i>=0&&i<7,h=j>=0&&j<7;
     if(i<0)loss+=80;
     if(i>=7){loss+=4;if(h&&i-7!=g.a[x][y])loss+=1020;}
     if(ok&&h){
        if(i!=j&&g.a[x][y]!=edge(i,j))loss+=1000;
        imb+=7*(i==j)-1;
     }
     swap(x,y);swap(i,j);
   }
 }
 const int d=2801;
 I stat=I(d)*120*m-I(120)*120*e-I(240)*d*f+I(1680)*120;
 I h=I(coeff[0])*loss+1000*(I(coeff[2])*imb-I(coeff[1])*n);
 return (gram+QQ*1440*f)*(1000*d)+SCALE*2*(h*120*d+stat*coeff[3]*1000);
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 prepare();
 L tests=0; I best=-QQ*1000000000000LL;
 int ib=-1,ext=-1;
 #pragma omp parallel reduction(+:tests)
 {
  I cur=-QQ*1000000000000LL;int jmax=-1,emax=-1;
  #pragma omp for schedule(dynamic,4)
  for(int i=0;i<21480;i++)if(i<=back6[i]){
   Graph g(catalog[6].codes[i]);
   for(int s=0;s<729;s++){
     g.extend(s);
     int card[7];card[6]=i;bool use=true;
     for(int j=0;j<6;j++){
        T p=id;p[j]=6;int t=catalog[6].keys[g.word(p,6)];
        card[j]=t;
        if(t<i||back6[t]<i){use=false;break;}
     }
     if(!use)continue;
     tests++;
     I r=scores(g,card);
     if(r>cur){cur=r;jmax=i;emax=s;}
   }
  }
  #pragma omp critical
  {if(cur>best){best=cur;ib=jmax;ext=emax;}}
 }
 yes(ib>=0&&tests>=1077370);
 I D=QQ*10080*1000*den;
 yes(best<QQ*10080*1000*120);
 cout<<"HOSTS_WITH_TIES "<<tests<<" MAX_AT "<<ib<<" "<<ext<<"\n";
 cout<<"SCORE "<<out(best)<<" "<<out(D)<<"\n";
}
