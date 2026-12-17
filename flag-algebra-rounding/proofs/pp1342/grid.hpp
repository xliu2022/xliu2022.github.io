#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
using namespace std;
using Z=int64_t;
using W=__int128_t;
constexpr Z s=Z(1)<<46;
Z floorq(W a, Z b=s) {
 assert(b>0&&a<W(b)*s*100000 && a>-W(b)*s*100000);
 if (b==s) return a>>46; // GCC, arithmetic shift
 return a/b-(a%b<0);
}
struct I{
 Z l,h;
 I(int a=0):l(a*s),h(a*s){}
 I(Z a,Z b):l(a),h(b){}
 bool trim(I v){l=max(v.l,l);h=min(v.h,h);return l<=h;}
};
I rat(Z a,Z b){return {floorq(W(a)*s,b),-floorq(-W(a)*s,b)};}
I range(I a,I b){return {a.l,b.h};}
I lo(I a){return {a.l,a.l};}
I hi(I a){return {a.h,a.h};}
I mid(I a){return {(a.l+a.h)/2,(a.l+a.h)/2};}
I operator+(I x,I y){return {x.l+y.l,x.h+y.h};}
I operator-(I x,I y){return {x.l-y.h,x.h-y.l};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
 W a=W(x.l)*y.l,b=W(x.h)*y.l,c=W(x.l)*y.h,d=W(x.h)*y.h;
 return {floorq(min({a,b,c,d})),-floorq(-max({a,b,c,d}))};
}
I operator*(int x,I y){return x>=0?I(x*y.l,x*y.h):I(x*y.h,x*y.l);}
I operator/(I x,I y){
 if(y.h<0)return (-x)/(-y);
 assert(y.l>0);
 return {floorq(W(x.l)*s,x.l<0?y.l:y.h),-floorq(-W(x.h)*s,x.h<0?y.h:y.l)};
}
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I pos(I a){return mx(a,0);}
bool lt(I a,I b){return a.h<b.l;}
I sq(I x){return pos(x*x);}
I cub(I x){return sq(x)*x;}
I fourth(I x){return sq(sq(x));}
Z sqrtq(Z a){
 assert(a>=0);
 Z t=sqrt(double(a)*s);
 while(W(t)*t>W(a)*s)--t;
 while(W(t+1)*(t+1)<=W(a)*s)++t;
 return t;
}
I root(I x){return {sqrtq(x.l),sqrtq(x.h)+1};}
ostream &operator<<(ostream&f,I x){return f<<'['<<double(x.l)/s<<','<<double(x.h)/s<<']';}
