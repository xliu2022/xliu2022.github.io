// Dyadic enclosure for arbitrary maximizers. The area upper bound is from the preceding paper.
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
constexpr I goal=Z(104739955)*32*N/(3*1000000000LL);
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

        x[0]={l,l+h};x[1]={t,t+h};x[2]={r,r+h};x[3]={b-3*h,b};


        I ub=-100*N;
        for(int j=0;j<16;j++)
            ub=max(ub,B(l+(j&1)*h,t+((j>>1)&1)*h,r+((j>>2)&1)*h,s+(j>>3)*w));
        ub+=(3*K+16)*h*h;


        I total=0,cost[4],ideal[4],j1[4];
        for(int j=0;j<4;j++){
            Iv a=x[j],f=x[(j+1)%4],g=x[(j+2)%4],v=x[(j+3)%4];
            if(a.b*1000<980*W || a.a*1000>1020*W)return true;
            I A=a.a+f.a,U=a.b+f.b;
            I d=(v.a*A+f.a*g.a+s*W)/2;
            I D=(v.b*U+f.b*g.b+(s+w)*W+1)/2;
            I right=(U-(f.a*g.a+s*W)/v.b+1)/2;
            I lo=(A-(f.b*g.b+(s+w)*W+v.a-1)/v.a-1)/2;
            if(U*1000<1979*W||A*1000>2022*W||lo*1000>325*W||right*1000<269*W)return true;
            C[j]={{A,U},v,{d/W,(D+W-1)/W},{lo,right}};
            I q=max<I>(0,lo),r0=32*W/1000;
            ideal[j]=436*(quart(q+r0)-1)/100000-(Z(r0)*r0*r0*v.b*v.b/(3*(A-q-r0))>>31)-1;
            cost[j]=(6139*quart(right)+999999)/1000000;
            j1[j]=(6470*quart(right)+999999)/1000000;
            total+=cost[j];
        }
        if(ub+total<goal)return true;

        bool near=Z(ub+total)*3*10000000 <= Z(1047413)*N*32;
        for(int j=0;j<4;j++){
            int d=j^2;
            I budget=max<I>(ideal[j]+ideal[d],goal-ub-cost[j^1]-cost[d^1]);
            I val=(Z(j1[j]+cost[d]-budget)*1000000000000LL/(N*554))+1;
            I val2=Z(j1[j]+j1[d]-budget)*1000000000000LL/(N*554)+1;
            auto c=C[j];
            near &= val2<=26500 && val<=22500;
            near &= x[j].a*1000>=991*W && x[j].b*1000<=1009*W && c.D.a*1000>=1692*W && c.D.b*1000<=1714*W;
            near &= c.P.a*1000>=286*W && c.P.b*1000<=308*W;
            near &= c.P.b*1000<=307*c.V.a && c.P.a*1000>=285*c.V.b;
            near &= Z(c.D.b)*1000*W <= Z(1731)*c.V.a*c.V.a && Z(c.D.a)*1000*W>=Z(1673)*c.V.b*c.V.b;
        }
        if(!near && h>W/16384)return false;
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


    assert(o.failed==0&&o.inside>0);
    return 0;
}
