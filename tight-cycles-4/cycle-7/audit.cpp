#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;using I=long long;
void ck(bool b){if(!b)throw runtime_error("verification failed");}
string number(Z x){if(x<0)return "-"+number(-x);if(x<10)return string(1,'0'+x);return number(x/10)+char('0'+x%10);}
static I K[6][6][1024][1024];
int main(int argc,char**argv){
 ck(argc==5);
 int L=stoi(argv[1]);ck(L==6||L==7);
 ifstream f(argv[2]);I N,count; f>>N>>count;
 ck(f&&N==10000000&&count>0&&count<=100);
 for(int a=0;a<count;a++){
  int k,r,n,d;f>>k>>r>>n>>d;
  ck(1<=k&&k<=5&&0<=r&&r<=(k==5?5:k==4?1:0)&&n>0&&n<=1024&&d>0&&d<=1024);
  vector<int> vals(n);vector<vector<I>> X(n,vector<I>(d));
  for(int j=0;j<n;j++){
   f>>vals[j];ck(f&&vals[j]>=0&&vals[j]<1024&&(!j||vals[j]>vals[j-1]));
   for(I &x:X[j]){f>>x;ck(f&&x>=-2000000000&&x<=2000000000);}
  }
  #pragma omp parallel for schedule(dynamic,8)
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
   Z z=K[k][r][vals[i]][vals[j]];
   for(int m=0;m<d;m++)z+=(Z)X[i][m]*X[j][m];
   ck(z>=-3000000000000000000LL && z<=3000000000000000000LL);
   K[k][r][vals[i]][vals[j]]=K[k][r][vals[j]][vals[i]]=I(z);
  }
 }
 string extra;ck(!(f>>extra));
 int id[128]={},c=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)id[s]=c++;
 ifstream src("hosts.csv");string line;getline(src,line);vector<I> hosts;
 while(getline(src,line))hosts.push_back(stoll(line));ck(hosts.size()==(L==6?1175070:3117369));
 vector<Z> scores(hosts.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int row=0;row<int(hosts.size());row++){
  int H[128]={};I g=hosts[row];for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)H[s]=g>>id[s]&1;
  int p[7]={1,2,4,8,16,32,64};
  Z total=(Z)144*N*N*__builtin_popcountll(g);

  do{
   int a=p[0],b=p[1],c=p[2],d=p[3],e=p[4],u=p[5],v=p[6];
   int t=a+b+c,R=t+d,S=R+e;
   int l=H[R];
   total+=(Z)K[1][0][l][H[a+e+u+v]]+K[2][0][l][H[a+b+e+u]];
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
  }while(next_permutation(p,p+7));
  scores[row]=total;
 }
 Z den=(Z)5040*N*N;
 auto it=max_element(scores.begin(),scores.end());
 cout<<"L "<<L<<" hosts "<<hosts.size()<<" max "<<number(*it)<<"/"<<number(den)<<" = "<<setprecision(16)<<(double)*it/(double)den<<" worst "<<hosts[it-scores.begin()]<<" above 1/2 "<<count_if(scores.begin(),scores.end(),[&](Z x){return 2*x>den;})<<endl;
 ofstream o(argv[4],ios::binary);o.write((char*)scores.data(),scores.size()*sizeof(Z));ck(o.good());
 I U=stoll(argv[3]);ck(0<=U&&U<=1000000000&&*it*1000000000<=den*U);
}
