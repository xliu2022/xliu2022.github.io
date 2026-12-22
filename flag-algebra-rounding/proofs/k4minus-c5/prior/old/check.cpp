// Exact check. Input regenerated locally by linear.cpp and gram.cpp.
// Each unit of a certificate vector is 10^-8. Keep all denominators.
#include "basic.hpp"
using I=__int128_t; using L=int64_t;
constexpr int H=120841,N=14820,F=8004;
constexpr L P=100000000, D=100000000, U=49*P;
struct Term{int r,x,y,w;};
template<class T>vector<T> rd(string stem,long size=-1){
 ifstream f(stem+".bin",ios::binary|ios::ate);
 assert(f);long m=f.tellg();assert(m>0&&m%sizeof(T)==0);
 vector<T> v(m/sizeof(T)); if(size>=0)assert(long(v.size())==size);
 f.seekg(0);f.read((char*)v.data(),m);assert(f);return v;
}
string num(I a){if(a<0)return "-"+num(-a); if(a<10)return string(1,char('0'+a));return num(a/10)+char('0'+a%10);}
int main(int argc,char**argv){
 assert(argc>=2);
 init();generate();assert(rows.size()==H);
 auto d=rd<int>("degree",H*60),m=rd<int>("move",H*360),s=rd<int>("size",H*42);
 auto gram=rd<Term>("gram");auto fid=rd<int>("flags",F);
 vector<int> st(H+1);
 int last=-1;
 for(auto a:gram){
   assert(a.r>=last&&a.r>=0&&a.r<H&&a.x>=0&&a.y>=0&&a.x<F&&a.y<F);
   assert(a.w>0&&a.w<=60*1008&&fid[a.x]==fid[a.y]);
   st[a.r+1]++;last=a.r;
 }
 for(int j=0;j<H;j++)st[j+1]+=st[j];
 for(int z=1;z<argc;z++){
   ifstream f(argv[z]);assert(f);
   L tau,r,goal,p1;int rank;f>>tau>>r>>goal>>p1>>rank;
   assert(f&&tau>=0&&tau<=P/4&&0<=r&&r<=P&&goal>0&&goal<=2*P&&P/4<=p1&&p1<=P/3+1);
   assert(rank==4||rank==8);
   vector<L> a(N+rank*F);
   for(int j=0;j<int(a.size());j++){
     f>>a[j];assert(f&&a[j]>=-40*D&&a[j]<=40*D);
     if(j<892)assert(a[j]>=0);
     if(12<=j&&j<236)assert(a[j]<=5*D);
     if(7856<=j&&j<N)assert(a[j]==0);
   }
   string trl;assert(!(f>>trl));
   // Each five-type has seven possible sixth colours, with possible ties.
   // Compute the Euclidean penalty once per type. Keep all weights integral.
   vector<L> penalty(995,-1);
   vector<array<int,7>> orbit(995);
   for(int v=0;v<H*42;v+=7)if(s[v]){
     int group=(abs(s[v])-1)/7;assert(group>=0&&group<995);
     array<int,7> ord;
     for(int h=0;h<7;h++){
        ord[h]=abs(s[v+h])-1;assert(ord[h]>=0&&ord[h]<6964&&ord[h]/7==group);
     }
     sort(ord.begin(),ord.end());
     if(penalty[group]>=0){assert(ord==orbit[group]);continue;}
     orbit[group]=ord;
     I sum=0,norm=0;
     for(int k:ord)sum+=a[892+k];
     for(int k:ord){I b=7*a[892+k]-sum;norm+=b*b;}
     L left=-1,right=10000*D;assert(I(right)*right>=norm);
     while(left+1<right){
        L mid=(left+right)/2;
        if(I(mid)*mid>=norm)right=mid;else left=mid;
     }
     penalty[group]=right;
   }
   for(auto p:penalty)assert(p>=0);
   vector<I> sc(H);
   #pragma omp parallel for schedule(static)
   for(int i=0;i<H;i++){
     auto h=rows[i];const int c=h.c,g=h.g;
     I total=I(D)*(49*goal*(h.n[2]+h.n[3])-U*h.n[1]);
     int miss[4]={},bad[4]={};
     for(int j=0;j<20;j++)if(def(c,g,j)){
        int l=bitno[63^tr[j]];
        if(def(c,g,l)){
          if(tp(c,l)==1)miss[tp(c,j)]++;
          else bad[tp(c,j)]++;
        }
     }
     for(int j=0;j<3;j++){
        int n=h.n[j+1],t=h.t[j+1],b=bad[j+1],e=miss[j+1];
        total+=I(a[j])*(U*t-49*tau*n);
        total+=I(a[j+3])*((12*P-49*tau)*n-U*e);
        total+=I(a[j+6])*(49*(p1-tau)*n-U*b);
        total+=I(a[j+9])*((49*p1-U/4)*n+U*(b-e));
     }
     for(int j=0;j<60;j++)if(int v=d[i*60+j]){
        int k=abs(v)-1;assert(k<112);L y=U*(v>0);
        total+=I(a[12+k])*(y-U/4)+I(a[124+k])*(49*p1-y);
     }
     for(int j=0;j<360;j++)if(int v=m[i*360+j]){
        assert(abs(v)<=656);total+=I(a[235+abs(v)])*(v>0?U:-U);
     }
     for(int j=0;j<42;j++)if(int v=s[i*42+j]){
        int k=abs(v)-1;assert(k<6964);L y=U*(v>0);
        total+=I(a[892+k])*(y-7*P);
        if(v>0)total+=I(penalty[k/7])*7*r;
     }
     I dot=0;long wsum=0;
     for(int j=st[i];j<st[i+1];j++){
       auto u=gram[j];I b=0;wsum+=u.w;
       for(int l=0;l<rank;l++)b+=I(a[N+rank*u.x+l])*a[N+rank*u.y+l];
       dot+=u.w*b;
     }
     assert(wsum<=1008*60);
     sc[i]=1008*I(D)*total+U*dot;
     assert(sc[i]<=-(1008*I(D)*D*U/10000)*(h.n[1]+h.n[2]+h.n[3]));
   }
   int k=max_element(sc.begin(),sc.end())-sc.begin();
   int bad=count_if(sc.begin(),sc.end(),[](I x){return x>=0;});
   cout<<argv[z]<<" tau="<<tau<<" radius="<<r<<" goal="<<goal<<" p1="<<p1<<" rank="<<rank<<" checked="<<H
       <<" failures="<<bad<<" max="<<num(sc[k])<<"/"<<num(1008*I(D)*D*U)
       <<" worst row="<<k<<" colour="<<rows[k].c<<" mask="<<rows[k].g<<endl;
   assert(!bad);
 }
}
