#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;using I=long long;
void ck(bool b){if(!b)throw runtime_error("verification failed");}
string number(Z x){if(x<0)return "-"+number(-x);if(x<10)return string(1,'0'+x);return number(x/10)+char('0'+x%10);}
static I K[6][6][1024][1024];
int main(int argc,char**argv){
 ck(argc==2);
 ifstream f(argv[1]);I h,N,m,count;I beta,U; f>>h>>N>>m>>count>>beta>>U;ck(f.good()&&beta>=0&&beta<=1000000000&&U>=429&&U<=430);
 int bound=h<0 ? 430000000:360000000; ck((h==-1||h==3)&&N==10000000&&m>=0&&m<=1000000000&&count>=1&&count<=30&&(h>0||!m));
 ck(U==430 && (h>0||beta==0)); ck((h<0 && string(argv[1])=="ordinary.dat")||(h==3 && string(argv[1])=="cut.dat"));
 for(int l=0;l<count;l++){
   int k,r,d,n;f>>k>>r>>d>>n;ck(k>0&&k<=5&&r>=0&&r<=5&&n<=1024&&d>0&&d<=250);
   vector<int>idx(1024,-1),vals;
   for(int q=0;q<n;q++){
     int i,j;f>>i>>j;ck(0<=i&&i<1024&&0<=j&&j<d&&idx[i]<0);idx[i]=j;vals.push_back(i);
   }
   vector<vector<I>> X(d,vector<I>(d)),G=X;
   for(auto &row:X)for(auto &x:row){f>>x;ck(f.good()&&x>=-100000000&&x<=100000000);}
   for(int i=0;i<d;i++)for(int j=0;j<d;j++)G[i][j]=inner_product(X[i].begin(),X[i].end(),X[j].begin(),0LL);
   for(int i:vals)for(int j:vals){
     I &entry=K[k][r][i][j];entry+=G[idx[i]][idx[j]];ck(abs(entry)<1000000000000000000LL);
   }
 }
 I flags[2][32768]={},sq[2][3][24][24]={};
 if(h==3)for(int i=0;i<2;i++){
   for(I &x:flags[i]){f>>x;ck(f.good()&&x>=0&&x<=10000000000LL);}
   for(int k=0;k<3;k++){
     int n=k==0?24:16;
     vector<vector<I>> A(n,vector<I>(n));
     for(auto &row:A)for(I &x:row){f>>x;ck(f.good()&&abs(x)<=400000000);}
     for(int a=0;a<n;a++)for(int b=0;b<n;b++)
       sq[i][k][a][b]=inner_product(A[a].begin(),A[a].end(),A[b].begin(),0LL);
   }
 }
 string extra;ck(!(f>>extra));
 int id[128]={},c=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)id[s]=c++;
 ifstream src("hosts.csv");string line;getline(src,line);vector<I> hosts;
 while(getline(src,line))hosts.push_back(stoll(line));ck(hosts.size()==100349);
 vector<Z> scores(hosts.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int row=0;row<int(hosts.size());row++){
  int H[128]={};I g=hosts[row];for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)H[s]=g>>id[s]&1;
  int p[7]={1,2,4,8,16,32,64};
  Z err=0,total=0,bonus=0;int top=0;
  Z parts[128][2]={};Z totalcut=0;
  do{
   int a=p[0],b=p[1],c=p[2],d=p[3],e=p[4],u=p[5],v=p[6];
   int t=a+b+c,R=t+d,S=R+e;
   int l=H[R];
   total+=K[1][0][l][H[a+e+u+v]]+K[2][0][l][H[a+b+e+u]];
   auto A=[&](int x,int y){return 16*H[b+c+x+y]+8*H[a+c+x+y]+4*H[a+b+x+y]+H[t+x]+H[t+y];};
   total+=K[3][0][A(d,e)][A(u,v)];
   auto B=[&](int x){return 8*H[R-a+x]+4*H[R-b+x]+2*H[R-c+x]+H[t+x];};
   int br=B(e),bs=B(u);
   total+=K[4][l][16*l+br][16*l+bs];
   int r=0;while(r<5&&H[S-p[r]])r++;
   bool sorted=true;for(int i=r;i<5;i++)if(H[S-p[i]])sorted=false;
   if(sorted){
    ck(r<=5);
    int j=0,k=0;
    for(int i=0;i<5;i++)for(int z=i+1;z<5;z++){
      int base=S-p[i]-p[z];j=2*j+H[base+u];k=2*k+H[base+v];
    }
    int scale[]={1,5,10,10,5,1};total+=(Z)scale[r]*K[5][r][j][k];
   }
   int j4=H[t+d]+H[t+e]+H[t+u]+H[t+v];
   if(j4==4){top++;bonus+=U-1000*H[d+e+u+v];}
   if(h<0)err+=1000000000LL*l-bound;
   if(h==3){
    // Six-set on a,b,c,d,e,u in increasing mask order, held-out vertex v.
    int code=0;int mapset[64]={};
    for(int s=1;s<64;s++){
      mapset[s]=mapset[s&(s-1)]+p[__builtin_ctz(s)];
      if(__builtin_popcount(s)==4)code|=H[mapset[s]]<<id[s];
    }
    auto key=[&](int x,int y){return H[b+c+x+y]+2*H[a+c+x+y]+4*H[a+b+x+y];};
    auto k3=[&](int x,int y){return H[t+x]+H[t+y]+3*key(x,y);};
    auto k4=[&](int y){return H[t+y]+2*key(d,y);};
    for(int i=0;i<2;i++){
     Z prod=(Z)sq[i][0][k3(d,e)][k3(u,v)]+sq[i][1+l][k4(e)][k4(u)];
     parts[t][i]+=1000000000LL*prod+(Z)N*flags[i][code]*(100*H[t+v]-36)*(1-2*i)*10000000;
    }
    parts[t][0]+=(Z)N*N*(bound-1000000000LL*(j4==2)*H[d+e+u+v]);
   }
  }while(next_permutation(p,p+7));
  ck(top<=6*144);
  if(h==3)for(int mask=0;mask<128;mask++)totalcut+=max(parts[mask][0],parts[mask][1]);
  scores[row]=totalcut+(Z)beta*N*1000000*bonus+1000000000LL*total+err*N*N+(Z)m*N*1000000000LL*144*(__builtin_popcountll(g)-15);
 }
 Z den=(Z)5040*1000000000LL*N*N;
 auto mx=*max_element(scores.begin(),scores.end());
 cout<<"h "<<h<<" entries "<<hosts.size()<<" max "<<number(mx)<<"/"<<number(den)<<" = "<<(double)mx/(double)den<<" nonnegative "<<count_if(scores.begin(),scores.end(),[](Z z){return z>=0;})<<endl;
 ck(mx<0);
 ofstream out(string(argv[1])+".scores");
 for(Z z:scores){ck(z%1000000000==0);out<<number(z/1000000000)<<"\n";}
 ck(out.good());
}
