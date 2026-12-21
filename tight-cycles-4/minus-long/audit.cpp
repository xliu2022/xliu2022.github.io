#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;using I=long long;
void ck(bool b){if(!b)throw runtime_error("verification failed");}
string number(Z x){if(x<0)return "-"+number(-x);if(x<10)return string(1,'0'+x);return number(x/10)+char('0'+x%10);}
static I K[6][4][1024][1024];
int main(int argc,char**argv){
 ck(argc==3);
 ifstream f(argv[1]);I h,N,m,count;f>>h>>N>>m>>count;
 ck(h==stoi(argv[2]));ck((h==-1||h==1)&&N==1000000&&m>=0&&m<=20000000&&count>=1&&count<=30&&(h==1||!m));
 for(int l=0;l<count;l++){
   int k,r,d,n;f>>k>>r>>d>>n;ck(k>0&&k<=5&&r>=0&&r<=3&&n<=1024&&d>0&&d<=100);
   vector<int>idx(1024,-1),vals;
   for(int q=0;q<n;q++){
     int i,j;f>>i>>j;ck(0<=i&&i<1024&&0<=j&&j<d&&idx[i]<0);idx[i]=j;vals.push_back(i);
   }
   vector<vector<I>> X(d,vector<I>(d)),G=X;
   for(auto &row:X)for(auto &x:row){f>>x;ck(f.good()&&x>=-5000000&&x<=5000000);}
   for(int i=0;i<d;i++)for(int j=0;j<d;j++)G[i][j]=inner_product(X[i].begin(),X[i].end(),X[j].begin(),0LL);
   for(int i:vals)for(int j:vals)K[k][r][i][j]+=G[idx[i]][idx[j]];
 }
 int id[128]={},c=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)id[s]=c++;
 ifstream src("hosts.csv");string line;getline(src,line);vector<I> hosts;
 while(getline(src,line))hosts.push_back(stoll(line));ck(hosts.size()==11839);
 vector<Z> scores(hosts.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int row=0;row<int(hosts.size());row++){
  int H[128]={};I g=hosts[row];for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)H[s]=g>>id[s]&1;
  int p[7]={1,2,4,8,16,32,64};
  Z err=0,total=0;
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
    ck(r<=3);
    int j=0,k=0;
    for(int i=0;i<5;i++)for(int z=i+1;z<5;z++){
      int base=S-p[i]-p[z];j=2*j+H[base+u];k=2*k+H[base+v];
    }
    int scale[]={1,5,10,10};total+=(Z)scale[r]*K[5][r][j][k];
   }
   if(h<0)err+=1000000*l-430000;
   if(h>0){
    int j=H[t+d]+H[t+e]+H[t+u]+H[t+v];int L[]={149224,-524960,2566826,-3505149,5923939};
    err+=L[j]-1000000*(j==2)*H[d+e+u+v];
   }
  }while(next_permutation(p,p+7));
  scores[row]=1000000*total+err*N*N+(Z)m*N*1000000*144*(__builtin_popcountll(g)-15);
 }
 Z den=(Z)5040*1000000*N*N;
 auto mx=*max_element(scores.begin(),scores.end());
 cout<<"h "<<h<<" entries "<<hosts.size()<<" max "<<number(mx)<<"/"<<number(den)<<" = "<<(double)mx/(double)den<<" nonnegative "<<count_if(scores.begin(),scores.end(),[](Z z){return z>=0;})<<endl;
 ck(mx<0);
}
