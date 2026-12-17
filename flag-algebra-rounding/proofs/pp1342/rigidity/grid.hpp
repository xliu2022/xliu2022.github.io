// All intervals are closed and rounded outwards on a fixed integer grid.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
using namespace std;
using L=int64_t;
using Wide=__int128_t;
constexpr L M=L(1)<<46;
L down(Wide x){assert(x>-(Wide(1)<<106)&&x<(Wide(1)<<106));return (x-(x<0?M-1:0))/M;}
struct I{
 L l,h;
 I(int a=0):l(M*a),h(M*a){}
 I(L a,L b):l(a),h(b){}
 I operator-()const{return I(-h,-l);}
 bool trim(I a){l=max(a.l,l);h=min(a.h,h);return l<=h;}
};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return a+-b;}
I operator*(I a,I b){
 auto p=minmax({Wide(a.l)*b.l,Wide(a.l)*b.h,Wide(a.h)*b.l,Wide(a.h)*b.h});return {down(p.first),-down(-p.second)};
}
I ratio(I a,I b){
 assert(a.l>=0&&b.l>0);return {L(Wide(a.l)*M/b.h),L((Wide(a.h)*M+b.l-1)/b.l)};
}
I R(int a,int b){return I(Wide(a)*M/b,(Wide(a)*M+b-1)/b);}
I root(I a){L f=sqrt(double(a.l)*M);while(Wide(f)*f>Wide(a.l)*M)--f;while(Wide(f+1)*(f+1)<=Wide(a.l)*M)++f;return I(f,f);}
I half=R(1,2),pos(0,M*2);
