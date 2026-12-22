// Independent regrouping of the two flag inequalities. Compare every numerator.
// Common denominator 5040*N*N. This program never iterates over the 7! orders.
#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;
using I=int64_t;
constexpr I N=10000000;
void check(bool b){if(!b)throw runtime_error("regrouped score check failed");}
using Mat=vector<vector<Z>>;
Mat readGram(istream& f,int n){
 Mat a(n,vector<Z>(n)),g=a;
 for(auto &r:a)for(auto &x:r){I y;f>>y;check(f.good()&&abs(y)<500000000);x=y;}
 for(int i=0;i<n;++i)for(int k=0;k<n;++k)for(int j=0;j<n;++j)g[i][j]+=a[i][k]*a[j][k];
 return g;
}
int cnt(int x){return __builtin_popcount(x);}
vector<int> bysize[8],points[128]; int pos[128];
Z ordinary[5][2][32][32];
Z five[6][1024][1024];
I w[2][32768];
Mat extra[2][3];
void check_weights(){
 // Adjacent transpositions generate S_3 x S_3.
 for(int i:{0,1,3,4}){
  int ix[15];
  for(int j=0;j<15;j++){
   int s=bysize[4][j];
   check(s<64);
   if(((s>>i)^(s>>(i+1)))&1)s^=3<<i;
   ix[j]=pos[s];
  }
  for(int x=0;x<32768;x++){
   int y=0;
   for(int j=0;j<15;++j)if(x>>j&1)y|=1<<ix[j];
   for(int k=0;k<2;k++)check(w[k][x]==w[k][y]);
  }
 }
}
Z parse(string s){
 check(s.size()>=2&&s[0]=='-'&&s.size()<35);Z v=0;
 for(size_t i=1;i<s.size();++i){check(isdigit(s[i]));v=v*10+s[i]-'0';}
 return -v;
}
int main(int argc,char**argv){
 check(argc==2);
 string file=argv[1];ifstream f(file);
 for(int s=0;s<128;s++){
  pos[s]=bysize[cnt(s)].size();bysize[cnt(s)].push_back(s);
  for(int j=0;j<7;j++)if(s>>j&1)points[s].push_back(1<<j);
 }
 I mode,scale,m,blocks,beta,u;
 f>>mode>>scale>>m>>blocks>>beta>>u;
 bool cut=(file=="cut.dat");
 check((cut?mode==3:mode==-1)&&scale==N&&blocks==19&&m>=0&&beta>=0&&u==430);
 if(!cut)check(m==0&&beta==0);
 for(int t=0;t<blocks;t++){
  int k,r,d,n;f>>k>>r>>d>>n;
  check(k>0&&k<=5&&r>=0&&r<=(k==5?5:1)&&n<=1024&&d>0&&d<300);
  map<int,int> idx;
  for(int j=0;j<n;j++){
   int x,y;f>>x>>y;check(x>=0&&x<(k==5?1024:32)&&0<=y&&y<d&&!idx.count(x));idx[x]=y;
  }
  Mat a=readGram(f,d);
  for(auto [i,x]:idx)for(auto [j,y]:idx){
   if(k==5)five[r][i][j]+=a[x][y];else ordinary[k][r][i][j]+=a[x][y];
  }
 }
 if(cut){
  for(int j=0;j<2;j++){
   for(auto &x:w[j]){f>>x;check(x>=0&&x<10000000000LL);}
   for(int k=0;k<3;k++)extra[j][k]=readGram(f,k?16:24);
  }
  check_weights();
 }
 string line;check(!(f>>line));ifstream ref(file+".scores"),in("hosts.csv");getline(in,line);
 vector<I> graph;vector<Z> expected;
 while(getline(in,line)){
  graph.push_back(stoll(line));check(bool(ref>>line));expected.push_back(parse(line));
 }
 check(graph.size()==100349&&!(ref>>line));
 int choose[6]={1,5,10,10,5,1};
 #pragma omp parallel for schedule(dynamic,16)
 for(int i=0;i<(int)graph.size();i++){
  I mask=graph[i];int H[128]={};
  for(int s:bysize[4])H[s]=(mask>>pos[s])&1;
  Z ans=cut?Z(m)*N*144*(__builtin_popcountll(mask)-15):0;
  if(!cut)ans=Z(N)*N*(144*__builtin_popcountll(mask)*100-43*5040)/100;
  // One root: ordered division of six points into two unordered triples.
  for(int r:bysize[1])for(int E:bysize[4])if(E&r)
   ans+=36*ordinary[1][0][H[E]][H[(127^E)|r]];
  // Two roots: two unordered pairs from the remaining five, plus an unused point.
  for(int r:bysize[2])for(int p:bysize[2])if(!(p&r))for(int omit:points[127^r^p])
   ans+=8*ordinary[2][0][H[r|p]][H[127^p^omit]];
  for(int t:bysize[3]){
   int E=127^t,j4=0;for(int p:points[E])j4+=H[t|p];
   Z side[2]={};
   if(cut){
    if(j4==4)ans+=Z(beta)*(N/1000)*144*(430-1000*H[E]);
    side[0]=Z(N)*N*144*(36-100*(j4==2)*H[E])/100;
    for(int omit:points[E]){
     // One representative suffices by the transposition checks.
     int b[6],q=0;
     for(int p:points[t])b[q++]=p;
     for(int p:points[E^omit])b[q++]=p;
     int g=0;
     for(int j=0;j<15;j++){
      int s=0;for(int l:points[bysize[4][j]])s|=b[__builtin_ctz(l)];
      g|=H[s]<<j;
     }
     for(int h=0;h<2;h++)side[h]+=Z(w[h][g])*(N/100)*36*(h?-1:1)*(100*H[t|omit]-36);
    }
   }
   auto P=points[t];
   do{
    int a=P[0],b=P[1],c=P[2];
    // Three roots: six ordered partitions into two unordered pairs.
    int F[128]={},A[128]={};
    for(int x:points[E])for(int y:points[E])if(x<y){
     int p=x|y,z=H[p|b|c],s=H[p|a|c],v=H[p|a|b],h=H[t|x]+H[t|y];
     F[p]=h+16*z+8*s+4*v;
     A[p]=h+3*z+6*s+12*v;
    }
    for(int x:points[E])for(int y:points[E])if(x<y){
     int p=x|y;
     ans+=4*ordinary[3][0][F[p]][F[E^p]];
     if(cut)for(int h=0;h<2;h++)side[h]+=4*extra[h][0][A[p]][A[E^p]];
    }
    // Add the fourth root d. Choose the two expansion points without order.
    for(int d:points[E]){
     int l=H[t|d];
     auto idx=[&](int x){return H[t|x]+2*H[a|b|d|x]+4*H[a|c|d|x]+8*H[b|c|d|x]+16*l;};
     auto tag=[&](int x){return H[t|x]+8*H[a|b|d|x]+4*H[a|c|d|x]+2*H[b|c|d|x];};
     for(int x:points[E^d])for(int y:points[E^d])if(x<y){
      ans+=2*ordinary[4][l][idx(x)][idx(y)];
      if(cut)for(int h=0;h<2;h++)side[h]+=2*extra[h][l+1][tag(x)][tag(y)];
     }
    }
   }while(next_permutation(P.begin(),P.end()));
   ans+=max(side[0],side[1]);
  }
  for(int S:bysize[5]){
   vector<int> yes,no;
   for(int x:points[S])(H[S^x]?yes:no).push_back(x);
   int r=yes.size();
   do{do{
    int a=0,b=0;
    auto P=yes;P.insert(P.end(),no.begin(),no.end());
    for(int x=0;x<5;x++)for(int y=x+1;y<5;y++){
     int g=S^P[x]^P[y];a=(a<<1)+H[g|points[127^S][0]];b=(b<<1)+H[g|points[127^S][1]];
    }
    ans+=2*choose[r]*five[r][a][b];
   }while(next_permutation(no.begin(),no.end()));}while(next_permutation(yes.begin(),yes.end()));
  }
  check(ans==expected[i]&&ans<0);
 }
 cout<<file<<" by subsets: "<<graph.size()<<" exact scores match"<<endl;
}
