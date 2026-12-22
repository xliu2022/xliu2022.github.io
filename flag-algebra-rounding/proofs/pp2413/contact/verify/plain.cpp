// Verify the endpoint bound given E <= 5e-8.
// Build with g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all plain.cpp
#include <algorithm>
#include <cassert>
#include <cstdio>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using I=long long;
using Z=__int128_t;
constexpr I Q=1000000;
constexpr Z Q2=Z(Q)*Q, Q3=Q2*Q, Q4=Q3*Q;
constexpr Z budget=Q4/20000000;
Z sq(Z x){return x*x;}
Z cu(Z x){return x*x*x;}
I up(Z x,Z y){assert(x>=0 && y>0);return (x+y-1)/y;}
struct Iv{I l,h;};
I boxes=0,verified=0;
// r=H-p solves r^2=4g(p+r)^3(B-r). RHS increases with B,p,g.
// The quotient r^2/[(p+r)^3(B-r)] increases for 0<r<=.035.
I rbound(I p,I B,I g,bool high){
    auto above=[=](I r){return sq(r)*Q3>=4*g*cu(p+r)*(B-r);};
    I lo=0,hi=35000;
    assert(!above(lo)&&above(hi));
    while(lo+1<hi){
        I r=(lo+hi)/2;
        if(above(r))hi=r;else lo=r;
    }
    return high?hi:lo;
}
bool solve(Iv p,Iv B,Iv s,Iv q){
    // s=a-p, q=(f(a)-F(a))_+, f(a)=s/(B-s), B=U-p.
    I rl=rbound(p.l,B.l,4363,false),rh=rbound(p.h,B.h,4365,true);
    I delta=max<I>(0,s.l-rh);
    I u=sq(B.l-s.h)/B.l;
    I e=min<I>(delta,u*q.l/Q);
    // E >= integral_0^q min(delta,u*y)^2 dy, compared without division.
    if(sq(e)*(3*Z(q.l)*u-2*Z(e)*Q)*Q>3*u*budget)return true;
    I y=s.l*Q/(B.h-s.l)-q.h; // lower bound on F(a)
    I a=p.h+s.h,t=s.h-rl+9000,m=p.h+rh-9000; // upper bounds a,a-m,m
    I c=y-up(budget,sq(9000)*Q)-up(54*sq(min<I>(t,120000)),100*Q);
    if(c<=0 || c*(Q-m)<=t*m)return false;
    I k=a+2*t;
    // R(k)/4 < c follows from (k+4c)^2 < 16c in real units.
    return k<Q && sq(k+4*c)<16*Z(c)*Q;
}
void rec(Iv p,Iv B,Iv s,Iv q){
    ++boxes;
    s.l=max(s.l,12*p.l/100);s.h=min(s.h,up(625*p.h,1000));
    if(s.l>s.h)return;
    if(solve(p,B,s,q)){++verified;return;}
    I dp=3*(p.h-p.l),db=(B.h-B.l)/9,ds=3*(s.h-s.l),dq=4*(q.h-q.l);
    I w=max({dp,db,ds,dq});
    assert(w>4);
    if(w==dp){I x=(p.l+p.h)/2;rec({p.l,x},B,s,q);rec({x,p.h},B,s,q);}
    else if(w==db){I x=(B.l+B.h)/2;rec(p,{B.l,x},s,q);rec(p,{x,B.h},s,q);}
    else if(w==ds){I x=(s.l+s.h)/2;rec(p,B,{s.l,x},q);rec(p,B,{x,s.h},q);}
    else {I x=(q.l+q.h)/2;rec(p,B,s,{q.l,x});rec(p,B,s,{x,q.h});}
}
int main(){
    // q <= f(a) <= .190625/(1.673-.190625) < .13.
    assert(190625*Q<130000*(1673000-190625LL));
    rec({289000,305000},{1673000,1731000},{34680,190625},{0,130000});
    printf("Endpoint E <= 5/10^8 PASS: %lld boxes, %lld verified terminal boxes.\n",boxes,verified);
}
