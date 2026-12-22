// Dyadic subdivision for the unrestricted side lengths of the frame family.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <array>
#include <vector>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error Keep assertions
#endif
using I=int64_t;
using Z=__int128_t;
constexpr I W=1<<17, M=2*W*W, N=I(1)<<37, H=I(1)<<44;
constexpr I goal=1117226*N/1000000;
I table[1025];
I lm(I x,I y,int len){ // log(x/y), x>=y, via the arctanh series, rounded down
    I t=Z(x-y)*H/(x+y),p=t,w=Z(t)*t/H,v=0;
    for(int j=0;j<len;j++){v+=p/(2*j+1);p=Z(p)*w/H;}
    return 2*v;
}
I loglo(I p,I d){
    int n=0;
    while(p>=2*d){d*=2;n++;}
    I k=p*1024/d;
    return n*table[1024]+table[k-1024]+lm(p*1024,k*d,2);
}
I J(I p,I d){ // inputs in units 1/M, result floor in units 1/N, one-sided error below 700 on the domain
    if(!d)return 0;
    if(p<=d)return ((4*Z(d)-p)*p) >> 34;
    I v=loglo(p,d);
    return (Z(d)*d*(H+H/2+v))>>77;
}
I rect(I l,I t,I r,I b,I s){
    I d=b*(t+l)+t*r+s*W;
    return J(2*(t+l)*(b+r),d)-J(2*t*(b+r),d)-J(2*(t+l)*b,d)+J(2*t*b,d);
}
I B(I l,I t,I r,I s){
    I b=4*W-l-t-r;assert(b>=0);
    return (Z(l)*t*r*b>>31)-4*s*s+rect(l,t,r,b,s)+rect(t,r,b,l,s)+4096;
}
struct stats {
    I cnt=0,leaves=0,inside=0,failed=0,maxdepth=0;
    I lo[6],hi[6];
    stats(){fill(lo,lo+6,10*W);fill(hi,hi+6,-10*W);}
    void upd(int i,I a,I b){lo[i]=min(lo[i],a);hi[i]=max(hi[i],b);}
    void add(stats o){
        cnt+=o.cnt;leaves+=o.leaves;inside+=o.inside;failed+=o.failed;
        maxdepth=max(maxdepth,o.maxdepth);
        if(o.inside+o.failed)for(int i=0;i<6;i++)upd(i,o.lo[i],o.hi[i]);
    }
};
struct Iv{I a,b;};
I quart(I p){return (Z(p)*p*p*p>>31)+1;}
I cap(I l){I u=min(l,(102*W+99)/100);return (Z(l)*u*u*u>>31)+1;}
struct corner{Iv U,V,D,P;};
struct Box{
    I l,t,r,s,h;
    Iv x[4];corner C[4];
    bool cut(stats& o){
        o.cnt++;o.maxdepth=max(o.maxdepth,W/h);
        I b=4*W-l-t-r;
        if(b<W || b<max({l,t,r}) || s>(l+h)*(r+h)/W+(t+h)*b/W+1)return true;
        // b is maximal. dyadic initial h<=W/4
        I w=4*h;
        I K=b<=13*W/10 && s+w<=W ?16:48;
        I bonus=0;
        x[0]={l,l+h};x[1]={t,t+h};x[2]={r,r+h};x[3]={b-3*h,b};
        for(int j=0;j<4;j++)bonus+=cap(x[j].b);
        I ub=-100*N;
        for(int j=0;j<16;j++)
            ub=max(ub,B(l+(j&1)*h,t+((j>>1)&1)*h,r+((j>>2)&1)*h,s+(j>>3)*w));
        ub+=(3*K+16)*h*h;
        if(ub+(7*bonus+1599)/1600<goal)return true; // 2 gamma <.004375=7/1600
        bonus=0;
        bool near=s*1000>=390*W && (s+w)*1000<=424*W;
        for(int j=0;j<4;j++){
            Iv a=x[j],f=x[(j+1)%4],g=x[(j+2)%4],v=x[(j+3)%4];
            I A=a.a+f.a,U=a.b+f.b;
            I d=(v.a*A+f.a*g.a+s*W)/2;
            I D=(v.b*U+f.b*g.b+(s+w)*W+1)/2;
            // horizontal runs, low side f, high side f+a
            I m=U?I(Z(d)*d/(Z(U)*U*U)):0;
            I m1=D?I(Z(v.a)*v.a*v.a/D):0;
            // choose the bigger lower bound
            I right=v.b?max<I>(0,U-d/v.b):0;
            I left=v.a+g.a?max<I>(0,(D+v.a+g.a-1)/(v.a+g.a)-f.a):a.b;
            // When there is one inactive end at most, use the stronger flat estimate.
            I add=cap(a.b);m1=max(m,m1);
            if(!(left&&right) && 100*m1>=22*W){
                I p=min(a.b,left+right);
                int M=(10*m1>=18*p)?16:(10*m1>=15*p)?17:m1>=p?19:4*m1>=3*p?22:2*m1>=p?28:10*m1>=4*p?34:10*m1>=3*p?48:10*m1>=2*p?85:160;
                add=min(add,(quart(p)*M+9)/10);
            }
            bonus+=add;
            I lo=v.a?A-(D+v.a-1)/v.a:-10*W;
            C[j]={{A,U},v,{d/W,(D+W-1)/W},{lo,right}};
            near&=a.a*1000>=986*W && a.b*1000<=1014*W &&
                  lo*1000>=276*W && right*1000<=318*W;
        }
        if(ub+(7*bonus+1599)/1600<goal)return true;
        near &= b*1000<=1014*W && l*1000>=986*W && t*1000>=986*W && r*1000>=986*W;
        for(auto c:C) near &= c.U.a*1000>=1984*W && c.U.b*1000<=2017*W &&
                              c.D.a*1000>=1682*W && c.D.b*1000<=1724*W;
        if(!near&&h>8)return false;
        if(!near){
            if(o.failed<1)printf("unresolved %lld %lld %lld %lld / %lld h %lld\n",(long long)l,(long long)t,(long long)r,(long long)s,(long long)W,(long long)h);
            o.failed++;
        } else o.inside++;
        for(int j=0;j<4;j++){
            auto c=C[j];
            o.upd(0,x[j].a,x[j].b);o.upd(1,s,s+w);o.upd(2,c.U.a,c.U.b);
            o.upd(3,c.D.a,c.D.b);o.upd(4,c.P.a,c.P.b);
            o.upd(5,c.U.a-c.V.b,c.U.b-c.V.a);
        }
        return true;
    }
    void rec(stats&o){
        if(cut(o)){o.leaves++;return;}
        I g=h/2;
        for(int j=0;j<16;j++){
            Box sub={l+(j&1)*g,t+((j>>1)&1)*g,r+((j>>2)&1)*g,s+(j>>3)*4*g,g};
            sub.rec(o);
        }
    }
};
int main(){
    for(I k=0;k<=1024;k++)table[k]=lm(1024+k,1024,18);
    stats o;
    #pragma omp parallel
    {
        stats t;
        #pragma omp for schedule(dynamic,1)
        for(int i=0;i<32*32*32*8;i++){
            I h=W/8;
            Box x={i%32*h,i/32%32*h,i/1024%32*h,i/32768*4*h,h};
            x.rec(t);
        }
        #pragma omp critical
        o.add(t);
    }
    printf("boxes %ld leaves %ld inside %ld failed %ld deepest %ld\n",o.cnt,o.leaves,o.inside,o.failed,o.maxdepth);
    for(int i=0;i<6;i++)printf("%d  %ld %ld /%ld   %.8f %.8f\n",i,o.lo[i],o.hi[i],W,double(o.lo[i])/W,double(o.hi[i])/W);
    assert(o.failed==0);
    return 0;
}
