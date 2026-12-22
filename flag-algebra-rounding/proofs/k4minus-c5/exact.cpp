// Direct integer calculation on every labelled and coloured six-position sample.
// Usage: ./exact six.cert [scores.tsv]
#include <bits/stdc++.h>
#ifdef NDEBUG
#error requires assertions
#endif
using namespace std;
using I=int64_t;
using H=__int128_t;
using Order=array<int,6>;
using Colors=array<int,6>;
constexpr I D=10000000,U=900000;
constexpr H R=H(U)*U, unit=1080*R*D*D;
constexpr I lo=9*28992,hi=9*37960,G=9*25063,P=9*13819,t=9*20500,h=9*21900,k=9*115820;
int cnt[]={0,0,0,1,4,10,20},pow3[]={1,3,9,27,81,243,729};
int tri[6][6][6],subset[64];Colors digits[729];vector<Order> perms;
int bit(int a){return 1<<a;}
int pc(int a){return __builtin_popcount(a);}
int mask(int n){return bit(cnt[n])-1;}
int code(int n,int g,int c){return (g&mask(n))|((c%pow3[n])<<cnt[n]);}
string num(H x){
 if(x<0)return "-"+num(-x);
 if(x<10)return to_string((int)x);
 return num(x/10)+char('0'+int(x%10));
}
bool legal(int g,int n){
 for(int s=0;s<bit(n);s++)if((pc(s)==4||pc(s)==5)&&pc(g&subset[s])>2*pc(s)-6)return false;
 return true;
}
void init(){
 int l=0;
 for(int z=2;z<6;z++)for(int y=1;y<z;y++)for(int x=0;x<y;x++){
  array<int,3>a{x,y,z};
  do{tri[a[0]][a[1]][a[2]]=bit(l);}while(next_permutation(a.begin(),a.end()));
  for(int m=0;m<64;m++)if((m>>x&1)&&(m>>y&1)&&(m>>z&1))subset[m]|=bit(l);
  l++;
 }
 for(int c=0;c<729;c++)for(int j=0;j<6;j++)digits[c][j]=c/pow3[j]%3;
 Order seq{0,1,2,3,4,5};do{perms.push_back(seq);}while(next_permutation(seq.begin(),seq.end()));
}
int view(int n,int g,const Order&p){
 int x=0;
 for(int i=2;i<n;i++)for(int j=1;j<i;j++)for(int l=0;l<j;l++)
    if(g&tri[p[l]][p[j]][p[i]])x|=tri[l][j][i];
 return x;
}
int colview(int n,int c,const Order&p,bool swap12=false){
 int x=0;
 for(int i=0;i<n;i++){
   int a=digits[c][p[i]];
   x+=pow3[i]*(swap12&&a?3-a:a);
 }
 return x;
}
int canon(int n,int fixed,int g,int c,bool swap12=false){
 int m=INT_MAX;
 Order p{0,1,2,3,4,5};
 do{
   int r=view(n,g,p);
   m=min(m,code(n,r,colview(n,c,p)));
   if(swap12)m=min(m,code(n,r,colview(n,c,p,true)));
 }while(next_permutation(p.begin()+fixed,p.begin()+n));
 return m;
}
I linear[4][248832],extra[10];
int block[3][248832],vecid[3][248832];
vector<vector<vector<H>>> gram;
void readcert(string path){
 ifstream in(path);I den;in>>den;assert(in&&den==D);
 auto coeff=[&](){I x;in>>x;assert(in&&x>=0&&x<=1000*D);return x;};
 for(int i=0;i<4;i++){
    int n=i<2?4:5,z;in>>z;assert(in&&0<=z&&z<=500);
    for(int j=0;j<z;j++){
      int id;in>>id;assert(in&&id>=0&&id<pow3[n]*bit(cnt[n]));
      assert(linear[i][id]==0);linear[i][id]=coeff();
    }
 }
 for(I &v:extra)v=coeff();
 gram.resize(22);int used=0;
 for(int l=1;l<=21;l++){
   int r,b,n,m;in>>r>>b>>n>>m;assert(in&&(r==0||r==2||r==4)&&n>0&&n<140&&0<=m&&m<=140);
   int f=3+r/2;
   vector<vector<I>>V(n,vector<I>(m));
   for(int i=0;i<n;i++){
     int key;in>>key;assert(in&&key>=0&&key<pow3[f]*bit(cnt[f]));
     assert(code(r,key&mask(f),key>>cnt[f])==b);
     assert(!block[r/2][key]);block[r/2][key]=l;vecid[r/2][key]=i;
     for(I &x:V[i]){in>>x;assert(in&&-100*D<=x&&x<=100*D);}
   }
   gram[l].assign(n,vector<H>(n));
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int u=0;u<m;u++)gram[l][i][j]+=H(V[i][u])*V[j][u];
   used+=n*m;
 }
 string junk;assert(!(in>>junk));cout<<"vector coordinates "<<used<<"\n";
}
int wkey[248832],flag[3][248832],marked[1296];
void prep(){
 for(int n:{3,4,5})for(int g=0;g<=mask(n);g++)if(legal(g,n))for(int c=0;c<pow3[n];c++){
   int id=code(n,g,c);
   flag[n-3][id]=canon(n,2*n-6,g,c);
   if(n==4)marked[id]=canon(n,1,g,c);
   if(n==5)wkey[id]=canon(n,0,g,c,true);
 }
}
struct Triple {
 I S,T,B,M,K,N,Z;
 Triple(int g,int c,int i) {
    int s=bit(digits[c][i])|bit(digits[c][i+1])|bit(digits[c][i+2]);
    Z=(g&tri[i][i+1][i+2])!=0;
    S=pc(s)==1; T=(pc(s)==3)*Z; M=(pc(s)==3)*(1-Z);
    B=(pc(s)==2)*Z;N=(pc(s)==2)*(1-Z);
    K=(B+T)*U-(1-S)*(U/4);
 }
};
H products(int g,int c){
 Triple a(g,c,0),b(g,c,3);
 I x=a.T*U-t,y=h-a.T*U;
 H v=H(extra[2])*(a.Z*U-U/4)*U;
 v+=H(extra[3])*x*(h-b.T*U);
 v+=H(extra[4])*x*b.K;
 v+=H(extra[5])*y*(b.Z*U-U/4);
 v+=H(extra[6])*(k*a.M-U*a.B)*b.K;
 v+=H(extra[7])*((a.B-a.M)*U-69*(2*U/9-(a.M+a.T)*U)/100)*(b.S*(b.Z*U-P));
 v+=H(extra[8])*a.K*(b.S*(b.Z*U-P));
 v+=H(extra[9])*a.N*U*b.K;
 return v*(1080/216)*D;
}
int rightg[3][1<<20],rightc[3][729];
void wings(){
 for(int j=0;j<3;j++){
   Order p{0,1,2,3,4,5};rotate(p.begin()+2*j,p.begin()+3+j,p.end());
   for(int g=0;g<bit(20);g++)rightg[j][g]=view(3+j,g,p);
   for(int c=0;c<729;c++)rightc[j][c]=colview(3+j,c,p);
 }
}
// Contributions below are summed over all 720 position orders and six colour orders.
H ordered(int g,int c){
 H w=products(g,c);
 int id=wkey[code(5,g,c)];const auto&a=digits[c];
 w+=H(1080/120)*D*U*(H(linear[2][id])*(U*(a[5]==0)-lo)+H(linear[3][id])*(hi-U*(a[5]==0)));
 if(a[0]==0){
   int key=marked[code(4,g,c)];
   int z=!!(g&tri[0][4][5]);
   int move=((a[4]==1&&a[5]==2)||(a[4]==2&&a[5]==1))-((a[4]==0&&a[5]==2)||(a[4]==2&&a[5]==0));
   w+=H(1080/8)*D*U*(H(linear[0][key])*(z*U-U/4)+H(linear[1][key])*z*U*move);
 }
 if(c%27==9&&(g&1)){
    int hit=!!(g&tri[3][4][5]),a1=a[3]==1,s1=a1&&(a[4]==1)&&(a[5]==1);
    w+=H(1080/12)*D*U*(H(extra[0])*(a1-s1)*(hit*U-U/4)+H(extra[1])*s1*(G-hit*U));
 }
 for(int j=0;j<3;j++){
   int l=flag[j][code(3+j,g,c)],r=flag[j][code(3+j,rightg[j][g],rightc[j][c])];
   int k0=block[j][l];assert(k0==block[j][r]);
   if(k0)w+=H(1080/12)*R*gram[k0][vecid[j][l]][vecid[j][r]];
 }
 return w;
}
int main(int argc,char**argv){
 assert(argc==2||argc==3);init();readcert(argv[1]);prep();wings();
 vector<int> graphs;vector<int>id(bit(20),-1);
 for(int g=0;g<bit(20);g++)if(legal(g,6)){id[g]=graphs.size();graphs.push_back(g);}
 assert(graphs.size()==29128);
 vector<unsigned char> seen(graphs.size()*729);
 vector<array<int,6>> qset;
 for(auto p:perms)if(p[3]==3&&p[4]==4&&p[5]==5)qset.push_back(p);
 assert(qset.size()==6);
 vector<int>clr(729*4320);
 for(int c=0;c<729;c++){
    int j=0;
    for(auto p:perms)for(auto q:qset){
       int a=0;for(int i=0;i<6;i++)a+=q[digits[c][p[i]]]*pow3[i];
       clr[4320*c+j++]=a;
    }
 }
 ofstream out;if(argc==3)out.open(argv[2]);
 H best=-(H(1)<<126);int gw=-1,cw=-1,types=0,clean=0;
 for(int g:graphs)for(int c=0;c<729;c++){
    if(seen[729*id[g]+c])continue;
    H sum=0;int j=0;
    for(auto p:perms){
      int v=view(6,g,p);assert(id[v]>=0);
      for(int q=0;q<6;q++){
        int u=clr[4320*c+j++];
        seen[729*id[v]+u]=1;
        sum+=ordered(v,u);
      }
    }
    bool perfect=true;
    for(int z=2;z<6;z++)for(int y=1;y<z;y++)for(int x=0;x<y;x++){
       int k=pc(bit(digits[c][x])|bit(digits[c][y])|bit(digits[c][z]));
       if(k>1&&int(!!(g&tri[x][y][z]))!=(k==3))perfect=false;
    }
    clean+=perfect;types++;
    if(sum>best){best=sum;gw=g;cw=c;}
    if(out)out<<g<<" "<<c<<" "<<num(sum)<<"\n";
 }
 assert(count(seen.begin(),seen.end(),1)==29128LL*729);
 cout<<"labelled "<<graphs.size()*729<<" classes "<<types<<" clean "<<clean<<" max "<<num(best)<<" / "<<num(unit)<<" at "<<gw<<" "<<cw<<endl;
 assert(types==6062&&clean==114&&best<0);
}
