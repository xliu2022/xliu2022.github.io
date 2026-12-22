// Enumerate every seven-set with one distinguished position x and six free colors.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
void ck(bool t){if(!t)throw runtime_error("projection failure");}
int pc(int x){return __builtin_popcount(unsigned(x));}
int choose(int n,int k){
 if(k<0||n<k)return 0;
 int t=1;for(int i=1;i<=k;i++)t=t*(n+1-i)/i;return t;
}
enum {ONE,L,P,U,J,A,O};
int key(int op,int a=0,int b=0,int c=0,int d=0,int e=0){
 return (((((op*6+a)*6+b)*6+c)*6+d)*6+e);
}
constexpr int width=256, D=720;
int main(){
 ifstream f("hosts.csv");string line;vector<I>graphs;
 getline(f,line);while(getline(f,line))graphs.push_back(stoll(line));
 ck(graphs.size()==100349);
 ifstream r("root.dat");int R,K,scale;r>>R>>K>>scale;
 ck(0<R&&R<=width&&K<=200&&scale==100000000);
 vector<array<int,6>>vars(K);
 map<string,int>tags={{"one",ONE},{"l",L},{"p",P},{"u",U},{"joint",J},{"a",A},{"o",O}};
 for(auto &z:vars){
  string s;r>>s;replace(s.begin(),s.end(),'+',' ');
  istringstream in(s);string code;in>>code;z[0]=tags.at(code);
  for(int i=1;i<=5;i++)if(in>>z[i])ck(z[i]>=0&&z[i]<=5);
 }
 vector<int> e[8];int id[128]={};
 for(int s=0;s<128;s++){id[s]=e[pc(s)].size();e[pc(s)].push_back(s);}
 int mx6=0;
 for(I g:graphs)for(int x:e[1])for(int w:e[1])if(x!=w){
  int n=0;for(int v:e[4])if((v&x)&&!(v&w))n+=g>>id[v]&1;
  mx6=max(n,mx6);
 }
 cout<<"maximum link on five other positions "<<mx6<<endl;ck(mx6<=7);
 ofstream out("maxima.txt");
 long long tests=0;
 for(int t=0;t<=6;t++){
  int u,n;r>>u>>n;ck(u==t&&n<=100&&n>=1);
  vector<int> col(n),den(n);
  vector<int> where(7*7776,0);
  for(int l=0;l<n;l++){
   int j;r>>j;ck(j>=0&&j<K);col[l]=j;
   auto [op,i,a,b,c,d]=vars[j];
   int idx=key(op,i,a,b,c,d);ck(!where[idx]);where[idx]=l+1;
   auto take=[&](int m,int k){return choose(t,k)*choose(6-t,m-k);};
   switch(op){
    case ONE: den[l]=1;break;
    case L:ck(i<=3);den[l]=take(3,i);break;
    case P:ck(i<=a && a<=3 && i+a==t);den[l]=take(3,i);break;
    case J:ck(i<=1 && a>=i && a<=2+i && b<=3 && a+b==t);den[l]=take(3,a)*(i?a:3-a);break;
    case U:ck(i<=4);den[l]=take(4,i);break;
    case A:ck((i==4||i==5)&&a<=i&&b<=a&&c<=i-a&&d<=(i==4?1:0));den[l]=take(i,a);break;
    case O:ck(i<=1&&a<=2&&b<=2);den[l]=take(2,a)*choose(t-a,i)*choose(4-t+a,1-i)
                     *choose(t-a-i,b)*choose(3-t+a+i,2-b);break;
   }
   ck(den[l]>0&&D%den[l]==0);
  }
  vector<array<I,width>> mat(n+1);
  for(int h=0;h<R;h++)for(int l=0;l<n;l++){
   I v;r>>v;ck(bool(r)&&abs(v)<=200000000);mat[l+1][h]=v*(D/den[l]);
  }
  vector<I>best(R,LLONG_MIN);
  #pragma omp parallel
  {
   vector<I>local(R,LLONG_MIN);
   #pragma omp for reduction(+:tests) schedule(dynamic,32)
   for(I i=0;i<(I)graphs.size();i++){
    int edge[128]={};for(int s:e[4])edge[s]=graphs[i]>>id[s]&1;
    for(int x:e[1]){
     int rest=127-x;
     int triple[20],quad[15],five[6],nt=0,nq=0,nf=0;
     for(int s:e[3])if(!(s&x)&&edge[s|x])triple[nt++]=s;
     for(int s:e[4])if(!(s&x))quad[nq++]=s;
     for(int s:e[5])if(!(s&x))five[nf++]=s;
     for(int m:e[t])if(!(m&x)){
      tests++;int count[101]={};
      auto add=[&](int k){count[where[k]]++;};
      add(key(ONE));
      for(int v=0;v<nt;v++){
       int s=triple[v],a=pc(s&m),opp=rest-s;
       add(key(L,a));
       if(a<=t-a&&edge[opp|x])add(key(P,a,t-a));
       for(int q=s;q;q&=q-1){
        int y=q&-q;if(edge[opp|y])add(key(J,!!(m&y),a,t-a));
       }
       for(int l=0;l<nq;l++){
        int z=quad[l];if(!edge[z]||pc(z&s)!=2)continue;
        int k=pc(m&z&s);add(key(O,a-k,k,pc(z&m)-k));
       }
      }
      for(int k:{4,5})for(int h=0;h<(k==4?nq:nf);h++){
       int s=(k==4?quad[h]:five[h]),i=pc(m&s),a=0,b=0;
       if(k==4&&edge[s])add(key(U,i));
       for(int q=s;q;q&=q-1){
        int y=q&-q;
        if(edge[(s-y)|(k==4?x:0)])(m&y?a:b)++;
       }
       add(key(A,k,i,a,b,k==4?edge[s]:0));
      }
      alignas(64) I sum[width]={};
      for(int l=1;l<=n;l++)if(count[l]){
       ck(count[l]<=den[l-1]);
       #pragma omp simd
       for(int h=0;h<R;h++)sum[h]+=mat[l][h]*count[l];
      }
      for(int h=0;h<R;h++)local[h]=max(local[h],sum[h]);
     }
    }
   }
   #pragma omp critical
   for(int h=0;h<R;h++)best[h]=max(best[h],local[h]);
  }
  for(I x:best)out<<x<<' ';out<<'\n';
 }
 ck(tests==100349LL*7*64);cout<<"rooted tests "<<tests<<" functionals "<<R<<endl;
}
