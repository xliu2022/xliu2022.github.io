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

struct corner{Iv U,V,D,P;};


struct Cert {I a,c,t,b,m;};
vector<Cert> proofs;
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

        for(int j=0;j<4;j++) bonus+=quart(x[j].b);
        I ub=-100*N;
        for(int j=0;j<16;j++)
            ub=max(ub,B(l+(j&1)*h,t+((j>>1)&1)*h,r+((j>>2)&1)*h,s+(j>>3)*w));
        ub+=(3*K+16)*h*h;

        // In any direction a fixed opposite point breaking the ranks at X
        // allows extra contribution <= (l-X)*(X-b)_+^2 / 4.

        I add=0;
        for(int j=0;j<4;j++){
            Iv a=x[j],f=x[(j+1)%4],g=x[(j+2)%4],v=x[(j+3)%4];
            if(a.b*1000<720*W || a.a*1000>1120*W) return true;

            I h=max<I>(0,a.b-v.a);
            add+=(Z(g.b)*h*h*h>>31)/27+1;
            I A=a.a+f.a,U=a.b+f.b;
            I d=(v.a*A+f.a*g.a+s*W)/2;
            I D=(v.b*U+f.b*g.b+(s+w)*W+1)/2;
            I right=v.b?(U-(f.a*g.a+s*W)/v.b+1)/2:0;
            I lo=v.a?(A-(f.b*g.b+(s+w)*W+v.a-1)/v.a-1)/2:-10*W;
            C[j]={{A,U},v,{d/W,(D+W-1)/W},{lo,right}};
        }
        if(ub+(7*bonus+1599)/1600+add<goal)return true;

        struct value{I v,h,w;};
        value z[4][128];int nz[4]={};
        I bonus4[4],ideal[4];
        I answer=0;
        bool near=true;
        for(int j=0;j<4;j++){
            Iv a=x[j],f=x[(j+1)%4],g=x[(j+2)%4],v=x[(j+3)%4];
            I d=v.a*(a.a+f.a)+f.a*g.a+s*W;
            I D=v.b*(a.b+f.b)+f.b*g.b+(s+w)*W;
            I best=4375000;auto c=C[j];
            if(a.b*1000<980*W||a.a*1000>1020*W||c.U.b*1000<1979*W||c.U.a*1000>2022*W||c.P.a*1000>325*W||c.P.b*1000<269*W)return true;
            I q=max<I>(0,c.P.a);
            I diff=max<I>(0,a.b-v.a);
            I spoil=(Z(g.b)*diff*diff*diff>>31)/27+1;
            I r0=3*W/100;
            ideal[j]=436*(quart(q+r0)-1)/100000-(Z(r0)*r0*r0*1041*W>>31)/4800-1;
            for(auto k:proofs){
                if(k.b*a.b>1000*v.a)continue;
                I u=f.b*1000+(1000-k.a)*a.b;
                if((f.a*g.a+s*W)*1000<v.b*(f.b*1000+(1000-2*k.a)*(k.a<=500?a.b:a.a)))continue;
                if(D*1000>2*(f.a*1000+(1000-k.c)*a.a)*(v.a+g.a))continue;
                if(Z(d)*1000000000<2*Z(k.t)*u*u)continue;
                best=min(best,k.m);
                if(h<=W/256) {
                    I coeff=(Z(k.t)*k.b*a.b*c.D.b*1000)/1000000+1;
                    // coeff measured 1000*W^2. Need ratio 1000*tau*beta*l*D/v^3
                    I theta=Z(coeff)*W/(Z(v.a)*v.a*v.a)+1;
                    I umin=1470*W/1000;
                    I tail=Z(coeff)*W/(Z(umin)*umin*umin)+1;
                    // conservative if both axes >=.98 and uv>=1.55
                    I err=(Z(k.m)*quart(a.b)+999999999)/1000000000+spoil;
                    bool use=true;
                    for(int i=0;i<nz[j];i++)if(z[j][i].v<=err&&z[j][i].h<=theta&&z[j][i].w<=tail)use=false;
                    if(use)z[j][nz[j]++]={err,theta,tail};
                }
            }
            bonus4[j]=(Z(best)*quart(a.b)+999999999)/1000000000+spoil;
            answer+=bonus4[j];
        }
        if(ub+answer<goal)return true;
        if(h>W/256)return false;
        I pair[2];
        for(int j=0;j<2;j++){
            I budget=max<I>(ideal[j]+ideal[j+2],goal-ub-bonus4[j^1]-bonus4[(j^1)+2]);
            I val=150000;
            for(int i=0;i<nz[j];i++)for(int k=0;k<nz[j+2];k++){
                value a=z[j][i],v=z[j+2][k];
                I den=2000-max(a.h+v.w,v.h+a.w);
                I num=a.v+v.v-budget;
                if(num<0)return true;
                if(den>0)val=min<I>(val,Z(num)*1000000000000LL/(den*N)+1);
            }
            pair[j]=val;
        }
        near=max(pair[0],pair[1])<=53000;
        for(int i=0;i<4;i++){
            auto c=C[i];
            I b=c.V.a;
            bool hi=x[i].b*1000>1020*b;
            bool top=x[i].b*1000>1030*b;
            near &= x[i].b*1000<=1038*b && c.U.b*1000<=2050*b && c.P.b*1000<=(top?307:hi?312:316)*b;
            near &= Z(pair[i%2])*W*W*W*W<=Z(top?36000:56000)*b*b*b*b;
        }
        if(!near && h>W/8192)return false;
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
    Cert p;
    while(scanf("%ld%ld%ld%ld%ld",&p.a,&p.c,&p.t,&p.b,&p.m)==5){
        assert(p.a>=0&&p.a<p.c&&p.c<=1000&&p.m>0&&p.m<=4375000&&p.t>0&&p.b>0&&p.t<=1000&&p.b<=1000);
        proofs.push_back(p);
    }
    assert(proofs.size()==74);
    sort(proofs.begin(),proofs.end(),[](Cert l,Cert r){return l.m<r.m;});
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
