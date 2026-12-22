// Independent subset evaluation. Builds legal graphs by extending one vertex
// at a time, tests forbidden copies directly, uses seven colour profiles.
// No tables from exact.cpp. All integer factors follow Proof.pdf.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error enable assertions
#endif
using Z=__int128;
using L=long long;
using A=array<int,6>;
using V=vector<int>;
const L u=900000, D=10000000;
const Z U=Z(u)*u;
const L G=225567, P=124371, lower=260928, upper=341640, k=1042380;
const L t=184500, h=197100;
const int lim=248832;
int choose3(int i){return i*(i-1)*(i-2)/6;}
int edge(int i,int j,int l){
 if(i>j)swap(i,j);
 if(j>l)swap(j,l);
 if(i>j)swap(i,j);
 assert(i<j && j<l);
 return 1<<(i+j*(j-1)/2+choose3(l));
}
string str(Z x){
 string s;bool neg=x<0;if(neg)x=-x;
 do{s=char('0'+x%10)+s;x/=10;}while(x);
 return (neg?"-":"")+s;
}
// The low bits encode triples, least significant trit is the first vertex.
int projection(int g,const A& col,const V& vertices){
 int w=0,r=0;
 for(int i=(int)vertices.size()-1;i>=0;i--){
    w=3*w+col[vertices[i]];
    for(int j=i+1;j<(int)vertices.size();j++)for(int l=j+1;l<(int)vertices.size();l++)
     if(g&edge(vertices[i],vertices[j],vertices[l]))r|=edge(i,j,l);
 }
 return r+(w<<choose3(vertices.size()));
}
V initial(int n){V v(n);iota(v.begin(),v.end(),0);return v;}
V vertices(int m){V a;for(int i=0;i<6;i++)if(m>>i&1)a.push_back(i);return a;}
int sz(int m){return __builtin_popcount(m);}
vector<int> graphs(){
 V list{0};
 for(int n=3;n<=6;n++){
    set<int> banned;
    V p=initial(n);
    do{
       if(n>=4)banned.insert(edge(p[0],p[1],p[2])|edge(p[0],p[1],p[3])|edge(p[0],p[2],p[3]));
       if(n>=5){
         int c=0;for(int i=0;i<5;i++)c|=edge(p[i],p[(i+1)%5],p[(i+2)%5]);banned.insert(c);
       }
    }while(next_permutation(p.begin(),p.end()));
    V next;
    for(int g:list)for(int j=g;j<(1<<choose3(n));j+=1<<choose3(n-1)){
       bool ok=true;for(int f:banned)if((j&f)==f){ok=false;break;}
       if(ok)next.push_back(j);
    }
    list.swap(next);
    cout<<"order "<<n<<" directly avoiding both graphs "<<list.size()<<endl;
 }
 assert(list.size()==29128);sort(list.begin(),list.end());
 return list;
}
// Instead of canonicalising every sample, expand each table entry when read.
set<int> images(int key,int n,int fixed,bool flip){
 int g=key% (1<<choose3(n)),w=key>>choose3(n);assert(key>=0);
 A c{};for(int j=0;j<n;j++){c[j]=w%3;w/=3;}assert(w==0);
 set<int> res;
 for(int turn=0;turn<=int(flip);turn++){
    V p=initial(n);
    do{res.insert(projection(g,c,p));}while(next_permutation(p.begin()+fixed,p.end()));
    for(int &i:c)if(i)i=3-i;
 }
 assert(key==*res.begin());
 return res;
}
L cf[4][lim],b[10];
int row[3][lim];
vector<vector<L>> vecs(1);
vector<int> grp(1);
void load(string file){
 ifstream in(file);
 auto value=[&](){L x=0;in>>x;assert(in);return x;};
 assert(value()==D);
 int used=0;
 for(int a=0;a<4;a++){
    int count=value();assert(count>=0&&count<=500);
    while(count--){
       int id=value();L coeff=value();assert(coeff>0);
       for(int key:images(id,a<2?4:5,a<2?1:0,a>=2)){
         assert(0<=key&&key<lim&&!cf[a][key]);cf[a][key]=coeff;
       }
       used++;
    }
 }
 for(L& x:b){x=value();assert(x>0);used++;}
 assert(used==65);
 int coords=0;
 for(int j=1;j<=21;j++){
   int r=value(),root=value(),count=value(),dim=value();
   assert((r==0||r==2||r==4)&&count>0&&count<200&&dim>=0&&dim<200);
   int n=(r+6)/2;
   for(int i=0;i<count;i++){
     int key=value();
     for(int q:images(key,n,r,false)){
        assert(q>=0&&q<lim&&!row[r/2][q]);
        row[r/2][q]=vecs.size();
        A c{};int z=q>>choose3(n);for(int l=0;l<n;l++){c[l]=z%3;z/=3;}
        assert(projection(q,c,initial(r))==root);
     }
     vector<L> v(dim);for(L &x:v)x=value();
     vecs.push_back(v);grp.push_back(j);coords+=dim;
   }
 }
 string junk;assert(!(in>>junk));assert(coords==58653);
 cout<<used<<" positive coefficients and "<<coords<<" vector coordinates"<<endl;
}
struct Row {
 L Z0,S,Y,T,B,M,N,K,loss;
 int singleton=-1;
 Row(int g,const A& c,int mask){
   V p=vertices(mask);assert(p.size()==3);
   Z0=(g&edge(p[0],p[1],p[2]))?u:0;
   int f[3]={};for(int i:p)f[c[i]]++;
   int z=count(f,f+3,0);
   S=(z==2)*u;Y=(z==0)*u;
   T=(z==0)*Z0;M=Y-T;B=(z==1)*Z0;N=(z==1)*(u-Z0);
   K=T+B-(u-S)/4;
   loss=B-M-138000+69*(Y/100);
   if(B)singleton=find(f,f+3,1)-f;
 }
};
struct Wing{V a,b;int r;L fac;};
vector<Wing> wings;
void plan(){
 for(int r:{0,2,4})for(int s=0;s<64;s++)if(sz(s)==r){
    V x=vertices(s);
    do{
       for(int y=1;y<64;y++)if(!(s&y)&&sz(y)==3-r/2){
         V left=x,right=x;
         for(int a:vertices(y))left.push_back(a);
         for(int a:vertices(63^s^y))right.push_back(a);
         wings.push_back({left,right,r/2,(r==0?36:r==2?4:1)});
       }
    }while(next_permutation(x.begin(),x.end()));
 }
 assert(wings.size()==920);
}
Z score(int g,const A& c){
 Z total=0;
 // Ordered pairs of disjoint triples, each triple internally unordered.
 for(int s=1;s<64;s++)if(sz(s)==3){
    Row x(g,c,s),y(g,c,63-s);
    Z p=0;
    if(x.B){
      int a=0;for(int i:vertices(63-s))a+=c[i]==x.singleton;
      L J=(a==3)*u;
      p+=Z(b[0])*(a*(u/3)-J)*(y.Z0-u/4)+Z(b[1])*J*(G-y.Z0);
    }
    p+=Z(b[2])*(x.Z0-u/4)*u+Z(b[3])*(x.T-t)*(h-y.T);
    p+=Z(b[4])*(x.T-t)*y.K+Z(b[5])*(h-x.T)*(y.Z0-u/4);
    p+=Z(b[6])*(k*(x.M/u)-x.B)*y.K;
    p+=(Z(b[7])*x.loss+Z(b[8])*x.K)*(y.S/u)*(y.Z0-P);
    p+=Z(b[9])*x.N*y.K;
    total+=p*1080*D;
 }
 V names=initial(3);
 do{
   A a{};for(int j=0;j<6;j++)a[j]=names[c[j]];
   // Choose a distinguished vertex and an unordered pair for its degree test.
   for(int i=0;i<6;i++){
     int rest=63^(1<<i);
     int key=projection(g,a,vertices(rest));
     L y=a[i]==0?u:0;
     total+=(Z(cf[2][key])*(y-lower)+Z(cf[3][key])*(upper-y))*1080*u*D;
     if(a[i]!=0)continue;
     for(int j=0;j<6;j++)if(j!=i)for(int l=j+1;l<6;l++)if(l!=i){
       V f=vertices(rest^(1<<j)^(1<<l));f.insert(f.begin(),i);
       int id=projection(g,a,f);
       L z=(g&edge(i,j,l))?u:0;
       int m=(1<<a[j])|(1<<a[l]);
       total+=(Z(cf[0][id])*(z-u/4)+Z(cf[1][id])*z*((m==6)-(m==5)))*1620*u*D;
     }
   }
   // Ordered roots, choose the left wing as a subset. Take dot products directly.
   for(const auto &w:wings){
      int i=row[w.r][projection(g,a,w.a)],j=row[w.r][projection(g,a,w.b)];
      if(!i||!j||grp[i]!=grp[j])continue;
      Z product=0;
      for(size_t l=0;l<vecs[i].size();l++)product+=Z(vecs[i][l])*vecs[j][l];
      total+=product*w.fac*90*U;
   }
 }while(next_permutation(names.begin(),names.end()));
 return total;
}
int main(int argc,char **argv){
 assert(argc==3);load(argv[1]);plan();
 V list=graphs();ofstream out(argv[2]);assert(out);
 int count0=0,profiles=0; Z best=0;
 for(int x=6;x>=2;x--)for(int y=0;y<=x;y++){
    int z=6-x-y;if(z<0||z>y)continue;
    A c{};for(int i=0;i<6;i++)c[i]=(i>=x)+(i>=x+y);
    vector<V> acts;V p=initial(6);
    do{
       bool ok=true;
       for(int i=0;i<6;i++)for(int j=0;j<i;j++)
          if((c[i]==c[j])!=(c[p[i]]==c[p[j]]))ok=false;
       if(ok)acts.push_back(p);
    }while(next_permutation(p.begin(),p.end()));
    vector<bool> used(1<<20);
    int count1=0;profiles++;
    for(int g:list)if(!used[g]){
       for(auto &a:acts)used[projection(g,A{},a)]=true;
       Z n=score(g,c);assert(n<0);
       if(!count0||n>best)best=n;
       out<<g<<" "<<x<<y<<z<<" "<<str(n)<<"\n";
       count0++;count1++;
    }
    cout<<x<<y<<z<<" "<<count1<<" classes"<<endl;
 }
 out.close();assert(out&&profiles==7&&count0==6062);
 cout<<count0<<" class scores, max "<<str(best)<<endl;
}
