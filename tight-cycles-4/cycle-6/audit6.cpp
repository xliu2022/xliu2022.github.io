#include <bits/stdc++.h>
using namespace std;
using Z=__int128_t;using I=long long;
void ck(bool b){if(!b)throw runtime_error("verification failed");}
string number(Z x){if(x<0)return "-"+number(-x);if(x<10)return string(1,'0'+x);return number(x/10)+char('0'+x%10);}
static I K[6][6][1024][1024];
int main(int argc,char**argv){
 ck(argc==3);
 int L=6;
 ifstream f(argv[1]);I N,count; f>>N>>count;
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
 I b1,b2,cuts[72];f>>b1>>b2;
 ck(f&&b1>=0&&b2>=0);
 for(I &x:cuts){f>>x;ck(f&&x>=0&&x<=2000000000LL);}
 string extra;ck(!(f>>extra));
 int id[128]={},c=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)id[s]=c++;
 ifstream src("hosts.csv");string line;getline(src,line);vector<I> hosts;
 while(getline(src,line))hosts.push_back(stoll(line));ck(hosts.size()==1175070);
 vector<Z> scores(hosts.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int row=0;row<int(hosts.size());row++){
  int H[128]={};I g=hosts[row];for(int s=0;s<128;s++)if(__builtin_popcount(s)==4)H[s]=g>>id[s]&1;
  int p[7]={1,2,4,8,16,32,64};
  Z total=(Z)144*N*N*__builtin_popcountll(g),side=0;

  do{
   int a=p[0],b=p[1],c=p[2],d=p[3],e=p[4],u=p[5],v=p[6];
   int t=a+b+c,R=t+d,S=R+e;
   int l=H[R];
   total+=(Z)K[1][0][l][H[a+e+u+v]]+K[2][0][l][H[a+b+e+u]];
   side+= (Z)b1*(1-2*l)*(1-2*H[a+e+u+v]) + (Z)b2*(1-2*l)*(1-2*H[a+b+e+u]);
   // Positions a,b form the fixed pair. Choose the first m of c,d,e
   // as the extra anchors. u,v are the two sampled vertices.
   int f0=H[S-a],f1=H[S-b],w=f0+f1+H[S-c]+H[S-d]+H[S-e];
   if(f0==f1&&(w==2||w==4)&&H[S-c]!=f0){
    int type=w==2?f0:2;
    int errX=0,errY=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
     int pred=H[S-p[i]]^H[S-p[j]],base=S-p[i]-p[j];
     errX+=pred^H[base+u];errY+=pred^H[base+v];
    }
    bool all=true,none=true;
    for(int m=1;m<=3;m++){
     int z=p[m+1];if(H[S-z]==f0)break;
     bool ok=H[a+z+u+v]&&H[b+z+u+v];
     all&=ok;none&=!ok;
     int sign=int(none)-int(all)*H[a+b+u+v];
     if(!sign)continue;
     int weight=(m==3?10:30)*sign;
     for(int color=0;color<=1;color++){
      int err=color?10-min(errX,errY):max(errX,errY);
      for(int j=err;j<4;j++){
       int key=((type*2+color)*3+(m-1))*4+j;
       side+=(Z)8*N*weight*cuts[key];
      }
     }
    }
   }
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
  scores[row]=8*total+side;
 }
 Z den=(Z)5040*8*N*N;
 Z mx=-den*100,other=-den*100;int failed=0,equal=0;
 for(size_t i=0;i<hosts.size();i++){
   Z v=scores[i];mx=max(mx,v);
   bool par=hosts[i]==0||hosts[i]==34359705600LL||hosts[i]==2146959870LL||hosts[i]==32212746750LL;
   if(!par)other=max(other,v);
   equal+=v*2==den;
   failed+=par?v*2!=den:v*2>=den;
 }
 cout<<"hosts "<<hosts.size()<<" max "<<number(mx)<<"/"<<number(den)<<" other "<<number(other)<<"/"<<number(den)<<" = "<<setprecision(17)<<(double)other/(double)den<<" equal "<<equal<<" failed "<<failed<<endl;
 ck(mx*2==den&&other*10000<den*4999&&failed==0&&equal==4);
 ofstream out(argv[2],ios::binary);
 out.write(reinterpret_cast<const char*>(scores.data()),scores.size()*sizeof(Z));
 out.close();
 ck(out.good());
}
