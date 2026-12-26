
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using N=int64_t; using I=__int128_t;
constexpr N L=10000000000LL;
N down(I a,N b){assert(b>0);I s=a>=0?a/b:-((-a+b-1)/b);assert(-I(1LL<<60)<s&&s<I(1LL<<60));return N(s);}
N up(I a,N b){return -down(-a,b);}
struct F{
 N l,r;
 F():l(0),r(0){}
 F(int x):l(x*L),r(x*L){}
 F(N a,N b):l(a),r(b){assert(l<=r);}
 F low()const{return {l,l};}
 F high()const{return {r,r};}
};
F point(N a){return {a,a};}
F operator+(F a,F b){return {a.l+b.l,a.r+b.r};}
F operator-(F a,F b){return {a.l-b.r,a.r-b.l};}
F operator*(F a,F b){
 if(a.l>=0&&b.l>=0)return {down(I(a.l)*b.l,L),up(I(a.r)*b.r,L)};
 I x=I(a.l)*b.l,y=I(a.l)*b.r,u=I(a.r)*b.l,v=I(a.r)*b.r;
 return {down(min({x,y,u,v}),L),up(max({x,y,u,v}),L)};
}
F operator/(F a,F b){
 assert(b.l>0);
 return {down(I(a.l)*L,a.l>=0?b.r:b.l),up(I(a.r)*L,a.r>=0?b.l:b.r)};
}
F operator/(F a,int b){return {down(a.l,b),up(a.r,b)};}
F Q(int a,int b=1000){return F(a)/b;}
F mn(F a,F b){return {min(a.l,b.l),min(a.r,b.r)};}
F mx(F a,F b){return {max(a.l,b.l),max(a.r,b.r)};}
F pos(F a){return mx(0,a);}
F sq(F a){F y=a*a;return pos(y);}
F powr(F a,int j){return j==1?a:j%2?powr(a,j-1)*a:sq(powr(a,j/2));}
F rootup(F a){
 assert(a.r>=0);I t=I(a.r)*L;
 N s=N(sqrt((long double)t));
 while(I(s)*s<t)s++;
 assert(s>=0&&I(s)*s>=t);
 return point(s);
}
using Row=array<int,3>;
vector<Row>table[16][16][2];
vector<N> B,T;
int load(){
 int n=0,x,y,z;
 for(auto col:{&B,&T})for(int j=0;j<16;j++){assert(cin>>x);col->push_back(x*(L/100));}
 for(auto col:{&B,&T})for(int j=1;j<16;j++)assert(col->at(j)>col->at(j-1));
 for(int i=0;i<16;i++)for(int j=0;j<16;j++)for(int k=0;k<2;k++){
  int h;assert(cin>>h);assert(h>=1&&h<1000);
  for(int l=0;l<h;l++){assert(cin>>x>>y>>z);assert(min({x,y,z})>=0);table[i][j][k].push_back({x,y,z});n++;}
 }
 string rest;assert(!(cin>>rest));return n;
}
int step(const vector<N>& a,N x){int j=lower_bound(a.begin(),a.end(),x)-a.begin();assert(j<16&&x>=a.front());return max(j,1);}
struct Joint{
 int i,j;
 F b,t;
 Joint(F s,F tau){
  i=step(B,s.r);j=step(T,tau.r);
  b=point(s.r-B[i-1])/point(B[i]-B[i-1]);t=point(tau.r-T[j-1])/point(T[j]-T[j-1]);
 }
 F cap(bool legal,F x,F y,F z){
  auto v=[&](int a,int b){
    I best=0;
    for(auto [u,v,w]:table[a][b][legal])best=max(best,I(x.r)*u+I(y.r)*v+I(z.r)*w);
    return point(up(best,10000));
  };
  return ((1-b)*((1-t)*v(i-1,j-1)+t*v(i-1,j))+b*((1-t)*v(i,j-1)+t*v(i,j))).high();
 }
};
F half=Q(500),s1=Q(943),s2=Q(624),b=Q(1200),target=Q(9,1)/(9+Q(180));
F cost=Q(1727,10000);
struct Box{
 F z,s,w,theta,r,A,tau,Bmax,P,K,base,error,pen,R;
 F D[2];
 int pieces;
 // Average endpoint mass = w + y. The pair charge is concave as a function of the reciprocal product.
 F factor(F y,F d){
  F h=pos(theta-b*y)/R*(half+(w+y)*K);
  F upper=sq(w+y);
  F lower=mx(sq(w-s2*s),upper-pos(sq(s)-Q(18,7)*sq(y))/2);
  auto loss=[&](F p){return (1-h)/p-Q(375)*d/sq(p);};
  return mn(loss(upper.high()),loss(lower.low()));
 }
 bool clear(N l,N u,N g,N h,int depth){
  z=F(l,u);s=F(g,h);w=1-z/9;theta=Q(245)+z/4;
  D[0]=pos(Q(398,10000)-Q(230)*z).low();
  D[1]=(cost-Q(245)*z-sq(z)/8-Q(600)*sq(s)).high();
  if(D[0].l>D[1].r)return true;
  tau=theta+b*s1*s;r=w-s1*s;A=w+mn(theta/b,s1*s);
  assert(r.l>0);
  K=(half+sq(tau/r)/32)/r;
  R=r;
  if(s.r<=(Q(400)*w).l){
    assert((tau/r).r<=2*L);
    R=w-s2*s;
  }
  F X=sq(s)/(2*sq(w)+Q(4,3)*w*s1*s);
  P=powr(w,9)/(1+X+sq(X)/2);
  Bmax=powr(w+s1*s/8,8).high();
  F internal=Q(9009)*powr(A/9,8);
  F shift=internal*(1+9*z)+Q(573)*sq(z);
  F be=s/w,tt=tau/w;
  if(tt.r>T.back()||be.r>B.back())return false;
  Joint M(be,tt);
  pieces=depth<9?8:depth<14?24:depth<18?64:depth<23?160:depth<29?440:1400;
  F wy=point((s2*s).r),ex=point((s1*s).r);
  F diff=(2*wy)/pieces,dy=(ex+mn(ex,theta/b).high())/pieces;
  for(F d:D){
   F H=F(10);
   for(int j=0;j<pieces;j++){
    F y=F(j*L,(j+1)*L)*diff-wy;
    H=mn(H,factor(y,d));
   }
   F zero=P*pos(1-H*d)+2*d*powr(A,7)/5040+powr(d,3)*(Q(4500)+Q(3375)*z);
   F base=(zero+shift).high();
   F x=sq(d)*powr(w,5)/2,y=z*d*powr(w,6),q=z*sq(d)*powr(w,4)/2;
   F bad=M.cap(0,x,y,q),good=M.cap(1,x,y,q);
   F zz=z.high();
   // If ell>=.6 use u>=.42. Also covers the endpoint u=1 in the short case.
   F other=mx(bad,Q(580)*(good+zz*Bmax)+Q(420)*bad);
   if((base+other).r>=target.l)return false;
   for(int j=0;j<pieces;j++){
     F t=F(j*L,(j+1)*L)*dy-ex;
     F m=w-t/8,ss=pos(sq(s)-Q(9,8)*sq(t));
     F AA=mn(A,m+rootup(Q(7,8)*ss));
     F low=mn(Q(600),pos(theta-b*t)/AA).low();
     F J=mn(Bmax,powr(m,8)/(1+ss/(2*sq(m)+Q(4,3)*m*s1*s))).high();
     F u0=low*(1-low/2),f=sq(low)/4+powr(low,4)/64;
     F bound=(1-u0)*(good+zz*J)+u0*bad+zz*(Bmax-J)*f;
     if((base+bound).r>=target.l)return false;
   }
  }
  return true;
 }
};
N totals[60]={};
N failed=0;
void test(N l,N u,N g,N h,int d){
 #pragma omp atomic
 totals[d]++;
 Box z;
 if(z.clear(l,u,g,h,d))return;
 if(d>=32){
  N id;
  #pragma omp atomic capture
  id=failed++;
  if(id<5)cerr<<"unresolved scaled box: "<<l<<" "<<u<<" "<<g<<" "<<h<<" D "<<z.D[0].l<<" "<<z.D[1].r<<"\n";
  return;
 }
 if(2*(u-l)>h-g){
  N x=(l+u)/2;
  test(l,x,g,h,d+1);test(x,u,g,h,d+1);
 }else{
  N x=(g+h)/2;
  test(l,u,g,x,d+1);test(l,u,x,h,d+1);
 }
}
int main(int argc,char**argv){
 cout<<"rows "<<load()<<endl;
 N U=Q(600).r,V=Q(540).r;
 assert((Q(245)*point(U)+sq(point(U))/8).l>cost.r && (Q(600)*sq(point(V))).l>cost.r);
 #pragma omp parallel for schedule(dynamic,1)
 for(int x=0;x<60;x++)for(int y=0;y<54;y++)test(x*(L/100),(x+1)*(L/100),y*(L/100),(y+1)*(L/100),0);
 for(int i=0;i<60&&totals[i];i++)cout<<i<<" "<<totals[i]<<"\n";
 assert(!failed);
 cout<<"PASS all "<<accumulate(totals,totals+60,0LL)<<" boxes. C < 9/9.18"<<endl;
}

