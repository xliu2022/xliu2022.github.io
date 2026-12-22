#include <bits/stdc++.h>
#include <omp.h>
#ifdef NDEBUG
#error Need assertions
#endif
using namespace std;
using Perm=array<int,6>;using Aut=array<int,7>;
int pw[]={1,7,49,343,2401,16807,117649},dim[]={0,0,0,1,4,10,20};
int sub[64],tr[20],bitno[64],pairt[6][6][6],kind[7][7][7],xy[64][64],ng[1<<20],good5[1024];
vector<int> legal,small5;
vector<Aut> aut;
vector<Perm> perm;
Perm color[117649];
int bits(int m){return __builtin_popcount(m);}
int ct(int m){return __builtin_ctz(m);}
int tp(int c,int e){auto&a=color[c];int m=tr[e],i=ct(m);m&=m-1;int j=ct(m);return kind[a[i]][a[j]][a[ct(m&(m-1))]];}
// 0 within, 1 missing if absent, 2 repeated if present, 3 wrong distinct if present
bool def(int c,int g,int e){int w=tp(c,e);return w&&((w==1)!=bool(g&(1<<e)));}
bool valid(int g){
 for(int m=0;m<64;m++)if(bits(m)==4||bits(m)==5)if(bits(g&sub[m])>2*bits(m)-6)return false;
 return true;
}
int image(int g,const Perm&p){
 int h=0;
 for(int w=g;w;w&=w-1){
    int m=tr[ct(w)],i=ct(m);m&=m-1;int j=ct(m),k=ct(m&(m-1));
    h|=1<<pairt[p[i]][p[j]][p[k]];
 }
 return h;
}
int change(int c,const Perm&p,const Aut&q,int n){
 int d=0;for(int i=0;i<n;i++)d+=pw[p[i]]*q[color[c][i]];return d;
}
vector<int> ps[7][7];
int permA[720][2][1024];
int fast(int g,int pi){return permA[pi][0][g&1023]|permA[pi][1][g>>10];}
int swapmask[64];
void init(){
 int t=0;
 for(int k=2;k<6;k++)for(int j=1;j<k;j++)for(int i=0;i<j;i++){
   int m=1<<i|1<<j|1<<k;
   bitno[m]=t;tr[t]=m;
   for(int u=0;u<64;u++)if((u&m)==m)sub[u]|=1<<t;
   ++t;
 }
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)for(int k=0;k<6;k++)pairt[i][j][k]=bitno[1<<i|1<<j|1<<k];
 for(int g=0;g<(1<<20);g++)if(valid(g)){
   ng[g]=legal.size();legal.push_back(g);if(g<1024){good5[g]=1;small5.push_back(g);}
 }
 assert(legal.size()==29128);
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++)
    kind[i][j][k]=(i==j&&i==k)?0:(i==j||i==k||j==k)?2:3;
 for(string e:{"124","137","156","235","267","346","457","126","134","157","237","245","356","467"})
 do{kind[e[0]-49][e[1]-49][e[2]-49]=1;}while(next_permutation(e.begin(),e.end()));
 Aut q={0,1,2,3,4,5,6};
 do{
   bool ok=true;for(int k=2;k<7;k++)for(int j=1;j<k;j++)for(int i=0;i<j;i++)
     if(kind[i][j][k]!=kind[q[i]][q[j]][q[k]])ok=false;
   if(ok)aut.push_back(q);
 }while(next_permutation(q.begin(),q.end()));
 assert(aut.size()==42);
 Perm p={0,1,2,3,4,5};
 do{
   int id=perm.size();
   for(int i=0;i<1024;i++)for(int j=0;j<2;j++)permA[id][j][i]=image(i<<(10*j),p);
   for(int a=0;a<=6;a++)for(int b=a;b<=6;b++){
      bool ok=true;
      for(int i=0;i<6;i++)if((i<a||i>=b)&&p[i]!=i)ok=false;
      if(ok)ps[a][b].push_back(id);
   }
   perm.push_back(p);
 }while(next_permutation(p.begin(),p.end()));
 for(int c=0;c<pw[6];c++)for(int i=0;i<6;i++)color[c][i]=c/pw[i]%7;
 for(int m=0;m<64;m++){
    Perm a{};int h=0;
    for(int k=1;k>=0;k--)for(int j=0;j<6;j++)if((m>>j&1)==k)a[j]=h++;
    swapmask[m]=lower_bound(perm.begin(),perm.end(),a)-perm.begin();
 }
}
struct Host{int c,g,n[4],t[4];};
vector<Host> rows;
void generate(){
 vector<char> used(pw[6]);
 vector<int> lst;
 vector<vector<int>> stab;
 long long total=0,skipped=0;
 for(int c=0;c<pw[6];c++)if(!used[c]){
    lst.push_back(c);vector<int> a;
    for(int i=0;i<720;i++)for(auto&q:aut){
       int d=change(c,perm[i],q,6);used[d]=1;
       if(d==c)a.push_back(i);
    }
    sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());stab.push_back(a);
 }
 vector<vector<Host>> lines(lst.size());
 #pragma omp parallel for schedule(dynamic) reduction(+:total,skipped)
 for(int j=0;j<int(lst.size());j++){
    int c=lst[j];vector<char> vis(1<<20);
    for(int g:legal)if(!vis[g]){
       for(int p:stab[j])vis[fast(g,p)]=1;
       total++;
       Host h={c,g};
       for(int z=0;z<20;z++){
          int v=tp(c,z),k=bitno[63^tr[z]];
          if(def(c,g,z)){h.n[v]++;h.t[v]+=(tp(c,k)==1&&(g>>k&1));}
          if(v==1&&(g>>z&1))h.n[0]++;
       }
       if(h.n[1]+h.n[2]+h.n[3])lines[j].push_back(h);
       else skipped++;
    }
    for(int g:legal)assert(vis[g]);
 }
 for(auto&l:lines)rows.insert(rows.end(),l.begin(),l.end());
 cerr<<"color multisets "<<lst.size()<<" classes "<<total<<" clean "<<skipped<<" active "<<rows.size()<<endl;
}
template<class T>void dump(string file,const vector<T>&d){ofstream f(file,ios::binary);f.write((char*)d.data(),d.size()*sizeof(T));assert(f);}
