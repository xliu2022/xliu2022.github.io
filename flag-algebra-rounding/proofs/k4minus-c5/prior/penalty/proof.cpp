#include "basic.hpp"

using L=int64_t;using I=__int128_t;using Big=I;
string num(I a){if(a<0)return "-"+num(-a); if(a<10)return string(1,48+a);return num(a/10)+char(48+a%10);}
constexpr int H=120988,F=8246,N=1053,R=4;
constexpr L P=1000000,D=100000000,U=441*900*P*P;
struct Term {int r,x,y,w;};
template<class T>vector<T> rd(string stem,long size=-1){
 ifstream f(stem+".bin",ios::binary|ios::ate);
 assert(f);long m=f.tellg();assert(m>0&&m%sizeof(T)==0);
 vector<T> v(m/sizeof(T)); if(size>=0)assert(long(v.size())==size);
 f.seekg(0);f.read((char*)v.data(),m);assert(f);return v;
}
int main(int argc,char**argv){
 assert(argc>1);
 init();generate();assert(rows.size()==H);
 auto dg=rd<int>("degree",H*60),mv=rd<int>("move",H*360),lft=rd<int>("left",H*360),rgt=rd<int>("right",H*360);
 auto gram=rd<Term>("gram");auto fid=rd<int>("flags",F);
 vector<int> off(H+1);int last=-1;
 for(auto f:gram){
  assert(f.r>=last&&f.r<H&&f.r>=0&&f.x>=0&&f.x<F&&f.y>=0&&f.y<F&&f.w>0&&f.w<=60480&&fid[f.x]==fid[f.y]);last=f.r;off[f.r+1]++;
 }
 for(int j=1;j<=H;j++)off[j]+=off[j-1];
 for(int a=1;a<argc;a++){
    ifstream cert(argv[a]);assert(cert);
    L q0,tau,K,r2;cert>>q0>>tau>>K>>r2;
    constexpr L q1=77000,p1=250630,hi=225000;
    assert(q0>=0&&q0<=q1&&tau>0&&tau<=hi&&K>0&&K<=2*P&&r2>=0&&r2<=P&&K*r2>=(hi-tau)*P);
    vector<L> x(N+R*F);
    for(int j=0;j<N+R*F;j++){cert>>x[j];assert(cert&&x[j]>=-2000*D&&x[j]<=2000*D&&(j>=N||x[j]>=0));}
    string garbage;assert(!(cert>>garbage));
    vector<Big> scores(H);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<H;i++){
       auto h=rows[i];int c=h.c,g=h.g;
       auto &cl=color[c];
       I sc=0;
       auto add=[&](int k,I numer,L denom){
          assert(U%denom==0);I z=numer*(U/denom);assert(-100*I(U)<z&&z<100*I(U));
          sc+=z*(k<0?D:x[k]);
       };
       int Q[2]={},pairs=0,same4=0;
       for(int a=0;a<6;a++)for(int b=0;b<a;b++){
           pairs+=cl[a]==cl[b];
           int s=63^(1<<a)^(1<<b);
           for(int j=s;j;j=(j-1)&s)if(bits(j)==2){
               int y=ct(j),z=ct(j&(j-1)),oth=s^j;
               int same=cl[ct(oth)]==cl[ct(oth&(oth-1))];
               Q[same]+=((g>>pairt[a][b][y])&(g>>pairt[a][b][z])&1);
               same4+=int(cl[a]==cl[b])*int(cl[y]==cl[z]);
           }
       }
       for(int l=0;l<2;l++){
         L m=6*(l?pairs:15-pairs);
         add(2*l,Q[l]*P-q0*m,90*P);
         add(2*l+1,q1*m-Q[l]*P,90*P);
       }
       // Raw pair equality S in [a0/(7P),a1/(7P)].
       L a0=P,a1=P+7*r2,u=7*P;
       add(4,pairs*u-15*a0,15*u);add(5,15*a1-pairs*u,15*u);
       add(6,same4*u-6*a0*pairs,90*u);add(7,6*a1*pairs-same4*u,90*u);
       add(8,(a0+a1)*u*(6*pairs)-u*u*same4-90*a0*a1,90*u*u);
       int T[20],e[20];L V[20],Z[20];
       for(int j=0;j<20;j++){
          int m=tr[j],a=ct(m);m&=m-1;int b=ct(m),d=ct(m&(m-1));
          int t=(cl[a]==cl[b])+(cl[a]==cl[d])+(cl[b]==cl[d]);
          V[j]=7*t-3;
          T[j]=tp(c,j)==1&&(g>>j&1);
          e[j]=def(c,g,j)?tp(c,j):0;
          Z[j]=21*P*T[j]-K*V[j];
       }
       for(int j=0;j<20;j++){
          int k=bitno[63^tr[j]];
          add(-1,Z[j]-21*tau,21*P);
          add(9,(T[j]*P-tau)*(hi-T[k]*P),20*P*P);
          add(10,hi-T[j]*P,20*P);
          add(11,(Z[j]-21*tau)*(21*hi-Z[k]),20*441*P*P);
          add(12,Z[j]-21*tau,20*21*P);
          add(16,V[j]*(21*r2-P*V[k]),20*441*P);
          if(!e[j])continue;
          int t=e[j]-1,miss=e[k]==1,bad=e[k]>=2;
          add(13+t,Z[k]-21*tau,21*P);
          add(17+t,T[k]*P-tau,P);
          add(20+t,12*P-49*tau-49*P*miss,49*P);
          add(23+t,p1-tau-bad*P,P);
          add(26+t,p1-P/4+P*(bad-miss),P);
       }
       for(int j=0;j<60;j++){
          int v=dg[60*i+j],k=abs(v)-1;assert(k>=0&&k<134);
          L z=I(v>0)*P;
          add(29+k,z-P/4,P);add(163+k,p1-z,P);
       }
       for(int j=360*i;j<360*i+360;j++){
          int t=0;
          for(int v:{mv[j],lft[j],rgt[j]})if(v){assert(!t||t==abs(v));t=abs(v);}
          if(!t)continue;
          assert(t<=756);
          auto sign=[](int v){return (v>0)-(v<0);};
          add(296+t,3*P*sign(mv[j])+K*(sign(lft[j])+sign(rgt[j])),3*P);
       }
       I dot=0;int wt=0;
       for(int j=off[i];j<off[i+1];j++){
          auto f=gram[j];wt+=f.w;
          for(int l=0;l<R;l++)dot+=I(f.w)*x[N+R*f.x+l]*x[N+R*f.y+l];
       }
       assert(wt==60480);
       constexpr L gg=gcd(1008*D,U); static_assert(U/gg<100000000&&D*1008/gg<100); scores[i]=sc*(D*1008/gg)+dot*(U/gg);
    }
    int k=max_element(scores.begin(),scores.end())-scores.begin();
    int bad=count_if(scores.begin(),scores.end(),[](Big z){return z>=0;});
    Big den=Big(D)*U*(D*1008/gcd(D*1008,U));
    cout<<argv[a]<<" q0="<<q0<<" tau="<<tau<<" K="<<K<<" r2="<<r2<<" checked="<<H<<" failed="<<bad<<" worst="<<k<<" score="<<num(scores[k])<<"/"<<num(den)<<endl;
    assert(!bad);
 }
}
