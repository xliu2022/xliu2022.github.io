// Integer certificate for a maximum 3-cut. The small generator writes
// hosts, flag products, and defect-rooted ordered samples as int32 records.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
using I=long long;using H=__int128;
const int N=5948,F=100000;
const H D=100000000,UNIT=36*8*F;
H score[N];int m[N],b[N];vector<I> d;
vector<vector<vector<H>>> gr;
string number(H a){if(a<0)return "-"+number(-a);return (a>=10?number(a/10):"")+char('0'+a%10);}
template<size_t K,class T> void records(string fn,T fun){
 ifstream f(fn,ios::binary);assert(f);array<int,K> r;
 while(f.read((char*)r.data(),4*K)){assert(r[0]>=0&&r[0]<N);fun(r);}
 assert(f.eof()&&!f.gcount());
}
int main(int argc,char**argv){
 assert(sizeof(int)==4&&argc==3);
 string label=argv[2];
 bool base=label=="base",tight=label=="tight",fine=label=="fine";
 bool r2=label=="round2",r3=label=="round3";
 assert(base||tight||fine||r2||r3);
 bool strong=r2||r3;
 int lo=r2?32600:r3?32900:28500, hi=r2?34100:r3?33800:38500;
 int G=r2?25007:r3?25002:25063,TAU=(fine||strong)?22000:20500;
 ifstream f(argv[1]);int n;f>>n;assert(f&&n==(base?426:strong?1206:1200));
 d.resize(n);for(auto &x:d){f>>x;assert(f&&x>=0&&x<=1000*D);}
 // Set the target eta directly, ignoring the solver objective.
 d[0]=base?91000000:tight?92670000:fine?98745000:r2?99728000:100280000;
 if(fine)assert(d[1]>=1580000000);if(r2)assert(d[1]>=856000000);
 ifstream g("blocks.txt");int dims[23];
 for(int i=0;i<21;i++){g>>dims[i];assert(g&&dims[i]>0&&dims[i]<=150);}
 int a;g>>a;assert(g&&a==56);dims[21]=21;dims[22]=12;
 for(int e:dims){
    int k;f>>k;assert(f&&k==e);
    vector<vector<I>> v(k,vector<I>(k));
    for(auto&r:v)for(auto&x:r){f>>x;assert(f&&x>=-50*D&&x<=50*D);}
    vector<vector<H>> h(k,vector<H>(k));
    for(int i=0;i<k;i++)for(int j=0;j<=i;j++){
       H t=0;for(int l=0;l<k;l++)t+=H(v[i][l])*v[j][l];
       h[i][j]=h[j][i]=t;
    }
    gr.push_back(move(h));
 }
 string tail;assert(!(f>>tail));
 ifstream ho("hosts.bin",ios::binary);array<int,7> r;
 for(int i=0;i<N;i++){
    ho.read((char*)r.data(),28);assert(ho);
    b[i]=r[2];m[i]=r[3];assert(b[i]+m[i]>0);
    score[i]=(D*d[0]*(b[i]+m[i])-2*D*D*m[i])*UNIT;
    score[i]+=D*36*8*(d[1]*(r[5]*F-TAU*b[i])+d[2]*(r[6]*F-TAU*m[i]));
 }
 assert(!ho.read((char*)r.data(),1));
 records<5>("matrix.bin",[&](auto v){
    auto [i,k,l,j,w]=v;
    if(k>=0){
       assert(k<21&&l>=0&&j>=0&&j<dims[k]&&l<dims[k]);
       score[i]+=H(w)*gr[k][l][j]*(UNIT/12);
    }else{
       assert(k==-1&&l>=0&&l<56&&1<=j&&j<=3);
       H t=j==1?(-H(d[3+l])*25000+H(d[59+l])*G):j==2?H(d[3+l]-d[59+l])*F:H(d[115+l])*F;
       score[i]+=36*D*w*t;
    }
 });
 int occurrences[N][2]{};
 records<6>("defmarks.bin",[&](auto v){
    auto [i,bad,u,y,w,e]=v;assert(bad==0||bad==1);
    ++occurrences[i][bad];
    int p=bad?4:7,z=3*p,k=bad?(strong?330:327):171;
    assert(u>=0&&y>=0&&w>=0&&max({u,y,w})<z&&(e==0||e==1));
    int c=u/p,h=y/p,l=w/p,prob=e*F;
    H sum=0;
    for(int j=0;j<3;j++){
       int t=(c==j)*F;
       sum+=H(d[k+2*j*z+y])*(t-22500)+H(d[k+(2*j+1)*z+y])*(45000-t);
    }
    k+=6*z;
    auto plus=[&](int x){sum+=H(d[k++])*x;};
    plus((c!=h&&c!=l&&h!=l)*(prob-TAU*9/2));
    plus((c!=h||c!=l)*(prob-25000));
    for(int j=0;j<3;j++){
       bool same=c==j&&h==j&&l==j;
       plus(((c==j)-same)*(prob-25000));
       plus(same*(G-prob));if(strong)plus(same*(prob-(r2?24825:24962)));plus((c!=j&&h!=j&&l!=j)*(G-prob));
       plus((c==j)*F-22500);plus(45000-(c==j)*F);
    }
    for(int j=0;j<3;j++)for(int a:{1,0}){
       auto in=[&](int v){return int(((v%p)>>j)&1)==a;};
       plus((in(u)&&in(y)&&in(w))*(G-prob));
    }
    for(int j=0;j<p;j++)plus((u%p==j&&y%p==j&&w%p==j)*(G-prob));
    assert(k==(bad?(strong?432:426):(strong?330:327)));
    score[i]+=(D*sum+gr[21+bad][u][y]*(G-prob))*(bad?24:8);
 });
 if(!base)records<3>("size.bin",[&](auto v){
    auto [i,j,x]=v;assert(j>=0&&j<387&&(x==0||x==1));
    score[i]+=D*36*8*(d[n-774+j]*(x*F-lo)+d[n-387+j]*(hi-x*F));
 });
 int top=0;
 for(int i=0;i<N;i++){
    assert(occurrences[i][0]==36*m[i]&&occurrences[i][1]==12*b[i]);
    if(score[i]>score[top])top=i;
 }
 cout<<"colored rows "<<N<<" worst "<<top<<" max "<<number(score[top])<<" / "<<number(UNIT*D*D)<<" eta "<<d[0]<<endl;
 assert(score[top]<0);
}
