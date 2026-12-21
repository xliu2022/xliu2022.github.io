// Second check by unordered root sets, with a lookup for each symmetry orbit.
// The first verifier uses all 5040 permutations in every row.
#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;
using I=int64_t;
using U=uint64_t;
void require(bool b){if(!b)throw logic_error("independent check");}
string show(Z x){if(x<0)return "-"+show(-x);return x>=10?show(x/10)+to_string(int(x%10)):to_string(int(x));}
int sizeOf(int s){return __builtin_popcount(s);}
int low(int s){return s&-s;}
int fact[]={1,1,2,6,24,120};
int ch(int n,int k){return n<k?0:fact[n]/(fact[k]*fact[n-k]);}
int id4[128];
I cut[72];Z K[6][6][1024][1024];
int addFlag(int k,int code,vector<int>const&p){
 if(k<=2)return code;
 if(k==3){
  int a=0;for(int j:p)a=2*a+((code>>(4-j))&1);
  return 4*a+code%4;
 }
 if(k==4){
  int a=code>>4;for(int j:p)a=2*a+((code>>(3-j))&1);
  return a;
 }
 int a=0,h=9,val[5][5]={};
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)val[i][j]=val[j][i]=(code>>h--)&1;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)a=2*a+val[p[i]][p[j]];
 return a;
}
struct Split{int root,x,y,k;};
vector<Split> pairs;
int main(int argc,char**argv){
 require(argc==5);
 int L=stoi(argv[1]);require(L==6||L==7);
 I ub=stoll(argv[3]);require(ub>=500000000&&ub<600000000);
 ifstream file(argv[2]);int N,B;file>>N>>B;require(N==10000000&&B>=1&&B<12);
 Z den=Z(8)*5040*N*N;
 int idx=0;
 for(int j=0;j<128;j++)if(sizeOf(j)==4)id4[j]=idx++;
 for(int j=0;j<B;j++){
  int k,r,m,d;file>>k>>r>>m>>d;
  require(file&&k>=1&&k<=5&&r>=0&&r<=5&&m>=1&&m<=1024&&d>=1&&d<=1024);
  vector<int>flags(m);vector<vector<int>>v(m,vector<int>(d));
  for(int h=0;h<m;h++){
   file>>flags[h];require(flags[h]>=0&&flags[h]<1024&&(!h||flags[h-1]<flags[h]));
   for(int&x:v[h]){file>>x;require(file&&abs(I(x))<=2000000000LL);}
  }
  vector<int>p(k);iota(p.begin(),p.end(),0);
  vector<vector<int>>rename;
  do{
   if(k==5&&any_of(p.begin(),p.begin()+r,[&](int x){return x>=r;}))continue;
   vector<int>im;for(auto c:flags)im.push_back(addFlag(k,c,p));rename.push_back(im);
  }while(next_permutation(p.begin(),p.end()));
  int terms[]={0,70,315,105,105,21};
  int mult=5040/(terms[k]*int(rename.size()));
  require(mult*terms[k]*rename.size()==5040);
  #pragma omp parallel for schedule(dynamic,12)
  for(int a=0;a<m;a++)for(int b=0;b<=a;b++){
   Z dot=0;
   for(int h=0;h<d;h++)dot+=I(v[a][h])*v[b][h];
   require(dot>=-3000000000000000000LL&&dot<=3000000000000000000LL);
   // Distinct threads write different slots of this scratch array.
   K[0][0][flags[a]][flags[b]]=K[0][0][flags[b]][flags[a]]=dot*mult*8;
  }
  for(auto &u:rename)for(int a=0;a<m;a++)for(int b=0;b<m;b++)
   K[k][r][u[a]][u[b]]+=K[0][0][flags[a]][flags[b]];
 }
 if(L==6){
  I v[2];file>>v[0]>>v[1];require(v[0]>=0&&v[1]>=0);
  for(int k=1;k<=2;k++)for(int h=0;h<2;h++)for(int j=0;j<2;j++)
   K[k][0][h][j]+=(h==j?Z(1):-Z(1))*v[k-1]*(k==1?72:16);
  for(I&v:cut){file>>v;require(file&&v>=0&&v<=2000000000LL);}
 }
 file>>ws;require(file.eof());
 for(int R=1;R<127;R++){
  int k=sizeOf(R);if(k>5)continue;
  int q=(7-k)/2;
  for(int x=1;x<128;x++)if(!(x&R)&&sizeOf(x)==q)
   for(int y=1;y<x;y++)if(!(y&(x|R))&&sizeOf(y)==q)pairs.push_back({R,x,y,k});
 }
 require(pairs.size()==616);
 ifstream fi("hosts.csv");string line;getline(fi,line);vector<U> graph;
 while(getline(fi,line))graph.push_back(stoull(line));
 require(graph.size()==size_t(L==6?1175070:3117369));
 vector<Z> score(graph.size());vector<int> parity(graph.size());
 #pragma omp parallel for schedule(dynamic,512)
 for(int row=0;row<int(graph.size());row++){
  U g=graph[row];int h[128]={};
  for(int S=0;S<128;S++)if(sizeOf(S)==4)h[S]=g>>id4[S]&1;
  int colors=0;
  for(int l=8;l<=64;l*=2)if(h[7+l])colors|=l;
  for(int l=1;l<=4;l*=2)if(h[l|56]!=(sizeOf(colors&56)&1))colors|=l;
  bool good=true;
  for(int S=0;S<128;S++)if(sizeOf(S)==4&&h[S]!=(sizeOf(S&colors)&1))good=false;
  parity[row]=good;
  Z z=den/35*__builtin_popcountll(g);
  for(auto [R,x,y,k]:pairs){
   if(k<=2){z+=K[k][0][h[R|x]][h[R|y]];continue;}
   if(k==3||k==4){
    auto A=[&](int t){
     int a=k==4?h[R]:0;
     for(int b=R;b;b^=low(b))a=2*a+h[(R^low(b))|t];
     if(k==3)a=4*a+h[R|low(t)]+h[R|(t^low(t))];
     return a;
    };
    z+=K[k][k==4?h[R]:0][A(x)][A(y)];continue;
   }
   int F=0;
   for(int b=R;b;b^=low(b))if(h[R^low(b)])F|=low(b);
   int order[5],s=0;
   for(int S:{F,R^F})for(;S;S^=low(S))order[s++]=low(S);
   int a=0,b=0,err[2]={};
   for(int i=1;i<5;i++)for(int j=0;j<i;j++){
    int t=R^(order[i]|order[j]);
    err[0]+=h[t|x]!=(sizeOf(F&t)&1);err[1]+=h[t|y]!=(sizeOf(F&t)&1);
   }
   for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
    int t=R^(order[i]|order[j]);
    a=2*a+h[t|x];b=2*b+h[t|y];
   }
   int r=sizeOf(F);z+=K[5][r][a][b];
   if(L!=6||!(r==2||r==4))continue;
   for(int P:{F,R^F}){
    int W=R^P;
    int t=r==4?2:int(P==F);
    for(int B=P;B;B^=low(B))for(int C=B^low(B);C;C^=low(C)){
     int u=low(B),v=low(C),cnt=0;
     for(int D=W;D;D^=low(D))cnt+=h[u|low(D)|x|y]*h[v|low(D)|x|y];
     for(int m=1;m<=sizeOf(W);m++){
      int w=ch(sizeOf(W)-cnt,m)-h[u|v|x|y]*ch(cnt,m);
      for(int color=0;color<=1;color++){
       int d=color?10-min(err[0],err[1]):max(err[0],err[1]);
       for(int l=d;l<=3;l++)z+=Z(240)*8*N*w*cut[24*t+12*color+4*(m-1)+l];
      }
     }
    }
   }
  }
  score[row]=z;
 }
 Z mx=-den*5000,other=mx;int cnt=0;
 for(size_t i=0;i<score.size();i++){
  mx=max(mx,score[i]);if(!parity[i])other=max(other,score[i]);else cnt++;
  if(L==6)require(parity[i]?score[i]*2==den:score[i]*10000<den*4999);
  else require(score[i]*1000000000<=den*ub);
 }
 require(cnt==4);
 // The direct C6 evaluator includes the extra factor 8 in its denominator.
 if(L==7)for(Z &v:score){require(v%8==0);v/=8;}
 ofstream o(argv[4],ios::binary);o.write((char*)score.data(),score.size()*sizeof(Z));require(o.good());
 cout<<"regroup L="<<L<<" hosts "<<graph.size()<<" maximum "<<show(mx)<<"/"<<show(den)<<" outside parity "<<show(other)<<"/"<<show(den)<<" parity "<<cnt<<" passed\n";
}
