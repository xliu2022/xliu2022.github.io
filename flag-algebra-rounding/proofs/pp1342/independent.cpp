#include <cinttypes>
// Independent certificate. Decimal intervals, actual widths (d,v,j), centered
// secant forms. No files or numerical tolerances from the normalized check.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cmath>

namespace audit {
using L = int64_t;
using B = __int128_t;
constexpr L M=10000000000000LL;
L down(B a,L den=M) {
    assert(den>0);
    B res = a>=0 ? a/den : -((-a+den-1)/den);
    assert(res<800000*M && res>-800000*M);
    return L(res);
}
struct D {
    L a,b;
    D(int n=0):a(n*M),b(n*M){}
    D(L l,L h):a(l),b(h){assert(l<=h);}
    bool cut(const D& y){
        if(a>y.b || y.a>b) return false;
        a=std::max(a,y.a); b=std::min(b,y.b);return true;
    }
    D left()const{return D(a,a);}
    D right()const{return D(b,b);}
    D mid()const{return D((a+b)/2,(a+b)/2);}
};
D q(L u,L v=1000){return D(down(B(u)*M,v),-down(-B(u)*M,v));}
D interval(D a,D b){return D(a.a,b.b);}
D operator+(D x,D y){return {x.a+y.a,x.b+y.b};}
D operator-(D x,D y){return {x.a-y.b,x.b-y.a};}
D operator*(D x,D y){
    if(x.a>=0 && y.a>=0)return D(down(B(x.a)*y.a),-down(-B(x.b)*y.b));
    B p=B(x.a)*y.b,t=B(x.b)*y.a,u=B(x.a)*y.a,v=B(x.b)*y.b;
    return {down(std::min({p,t,u,v})),-down(-std::max({p,t,u,v}))};
}
D operator/(D x,D y){
    if(y.b<0){x=0-x;y=0-y;}
    assert(y.a>0);
    L l=down(B(x.a)*M,y.a), h=-down(-B(x.b)*M,y.a);
    return D(std::min(l,down(B(x.a)*M,y.b)),std::max(h,-down(-B(x.b)*M,y.b)));
}
D lower(D x,D y){return D(std::min(x.a,y.a),std::min(x.b,y.b));}
D upper(D x,D y){return D(std::max(x.a,y.a),std::max(x.b,y.b));}
D square(D x){return upper(0,x*x);}
D cube(D x){return x*square(x);}
D fourth(D x){return square(square(x));}
D sqrt_down(D x){
    assert(x.a>=0);
    L a=0,b=3*M;
    while(b-a>1){
        L z=a+(b-a)/2;
        if(B(z)*z<=B(M)*x.a)a=z;else b=z;
    }
    assert(B(a)*a<=B(M)*x.a&&B(a+1)*(a+1)>B(M)*x.a);
    return D(a,a);
}
// The invariant is f = c + sum_j slope[j]*(x_j - midpoint_j), f in box.
struct Form{
    D box,c;
    std::array<D,4> slope;
    Form(D x,int j=-1):box(x),c(j==-1?x:x.mid()),slope{}{
        if(j!=-1)slope[j]=1;
    }
    Form(int x):Form(D(x)){}
    D bound(const std::array<D,4> &u)const{
        D e=c;
        for(int i=0;i<4;++i)e=e+slope[i]*(u[i]-u[i].mid());
        bool ok=e.cut(box);assert(ok);
        return e;
    }
};
Form operator+(const Form& x,const Form& y){
    Form t(x.box+y.box); t.c=x.c+y.c;
    for(int i=0;i<4;++i)t.slope[i]=x.slope[i]+y.slope[i];
    return t;
}
Form operator-(const Form& x,const Form& y){
    Form t(x.box-y.box); t.c=x.c-y.c;
    for(int i=0;i<4;++i)t.slope[i]=x.slope[i]-y.slope[i];
    return t;
}
Form operator*(const Form& x,const Form& y){
    Form t(x.box*y.box); t.c=x.c*y.c;
    for(int i=0;i<4;++i)t.slope[i]=x.box*y.slope[i]+x.slope[i]*y.c;
    return t;
}
Form operator/(const Form& x,const Form& y){
    Form t(x.box/y.box); t.c=x.c/y.c;
    for(int i=0;i<4;++i)t.slope[i]=(x.slope[i]-t.c*y.slope[i])/y.box;
    return t;
}
const D a=q(1,6), minK=q(331394328379LL,M), maxK=q(331394934000LL,M),
        eta=q(4641016151378LL,M), half=q(500);
D deficit(D d0,D v0,D j0,D m0){
    Form d(d0,0),v(v0,1),j(j0,2),m(m0,3);
    Form r=1-d-d-j;
    Form l=half*d+(v*j+r*m)/d,b=d-l,u=l-v;
    Form C=half*l*d*d, P=half*(d+u)*(d+u)+b*u+half*b*b;
    Form score=b*C+j*v*P+r*m*(P+half*j*j+(1-r-v)*(v-m)+half*(v-m)*(v-m));
    Form diff=(minK*q(250))*(1-m*m*m*m)-score-(eta*a)*m*r*r*r;
    return diff.bound({d0,v0,j0,m0});
}
D EY(D d0,D v0,D j0){
    Form d(d0,0),v(v0,1),j(j0,2);
    Form A=d+half*d-v-v;
    Form Y=(v*(A*(d-j)+half*v*v)-q(250)*d*d*d)/(A-j);
    return Y.bound({d0,v0,j0,0});
}
bool crude(D v,D r,D m,D G){
    D Q=1-r-v;
    D w=lower(4*Q/square(v),2/upper(v-a,q(2)));
    D retained=lower(1,r*w);
    D slack=G-maxK*q(250)*(1-retained)*(fourth(v)-fourth(m));
    D c=Q-half*v-q(1500)*maxK*square(v)*w;
    if(r.a>q(1).b)c=upper(c,Q-half*v-q(1500)*maxK*square(v)/r);
    return c.a>0&&slack.a>0&&(12*c*slack-square(m)*cube(r)).a>0;
}
bool weighted(D v,D r,D m,D G,D alpha){
    const D R=q(366026,1000000);
    // Endpoint bounds, with H uniform over this box.
    D w=minK*square(m.left());
    D H=(1/r.left()+alpha*r.right()/w).right();
    D Q=(1-v-r).left();
    D dif=(v-m).right(), tot=(v+m).right();
    if((w-alpha*R*square(r)).a<=0||(16*Q-H*square(tot)).a<=0||(2-H*dif).a<=0)return false;
    D e=(v-a).right(), hi=lower(H,4*Q/square(v.right())).left();
    D base=lower(hi,2/e).left();
    if((r*base-1).a<=0)return false;
    D slope=lower((hi-base)/e,2/square(e)).left();
    D spare=(r*(base+(m-a)*slope)-1).left();
    if(spare.a<q(1).b)return false;
    D N=upper((r*H)/spare,1+square(alpha*square(r)/w)/3).right();
    D lip;
    if((H*e).b>=2*M){
        D t=(2+sqrt_down(4-2*dif*H))/H;
        lip=2/square(t);
    }
    if((H*square(v)-4*Q).b>=0)lip=upper(lip,2*H/(m+v));
    D t=upper(0,(alpha-w/square(r))/(1-R));
    D budget=Q-half*v-q(1500)*maxK*H*square(v)-q(433013,1000000)*m*N*square(t);
    if(alpha.b!=M){
        if(G.a<=0)return false;
        // Clear the denominator of the residual deficit term.
        D money=120000*G.left();
        D need=budget*money-10000*square(1-alpha)*square(m)*cube(r);
        return need.a>0 && (square(need)-N*square(money*maxK*cube(m)*lip)).a>0;
    }
    return budget.a>0&&(square(budget)-N*square(maxK*cube(m)*lip)).a>0;
}
using Cell=std::array<D,3>;
int certify(Cell box) {
    auto [d,v,j]=box;
    D r=1-2*d-j;
    if(v.b<a.a)return 0;
    if(!r.cut(interval(0,q(246))))return 0;
    D den=q(1500)*d-2*v-j;
    D Y=r*interval(a,v);
    if((den*Y-v*((q(1500)*d-2*v)*(d-j)+half*square(v))+q(250)*cube(d)).a>0 ||
       (den*Y-v*((q(1500)*d-2*v)*(d-j)+half*square(v))+q(250)*cube(d)).b<0)return 1;
    if((den.a>M/500||den.b<-M/500)&&!Y.cut(EY(d,v,j)))return 2;
    D m=interval(a,v);
    if(r.a>M/100000&&!m.cut(Y/r))return 3;
    D D1=Y+j*v,l=half*d+D1/d;
    if(l.b<v.a||!l.cut(interval(q(270),q(370)))||(d-l).a>q(200).b||(d-l).b<q(15).a)return 4;
    if((2*v*(d-v)-D1-Y).b<0)return 5;
    D C=(d+l-v)*(d+l-v)*half+(d-l)*(l-v)+(d-l)*(d-l)*half;
    if((v*C+Y*(v-m+j)-minK).b<0)return 6;
    if(v.b*3>=M)return -1;
    D G=deficit(d,v,j,m);
    if(crude(v,r,m,G))return 7;
    if(r.a<M/1000||v.a<=a.b+M/200)return -1;
    if(weighted(v,r,m,G,1))return 8;
    if(G.a<=0)return -1;
    for(int k:{930,820,700,550,400,250,230,210,190,170,970,880,770,660,600,500,450,350,300,270,240,220,200,180,160,150,140,120})
        if(weighted(v,r,m,G,q(k)))return 9;
    return -1;
}
thread_local L counts[10]={}, work=0;
thread_local int depth=0;
void visit(Cell box,int h){
    ++work;
    depth=std::max(depth,h);
    int code=certify(box);
    if(code>=0){++counts[code];return;}
    if(h>=99){
        std::fprintf(stderr,"unresolved d,v,j %" PRId64 " %" PRId64 " %" PRId64 " depth %d\n",box[0].a,box[1].a,box[2].a,h);
        std::exit(2);
    }
    int idx=0;
    const L weight[3]={5,3,1};
    for(int i=1;i<3;++i)if(weight[i]*(box[i].b-box[i].a)>weight[idx]*(box[idx].b-box[idx].a))idx=i;
    L mid=box[idx].a+(box[idx].b-box[idx].a)*49/100;
    assert(box[idx].a<mid&&mid<box[idx].b);
    Cell right=box;
    right[idx].a=mid;box[idx].b=mid;
    visit(right,h+1);visit(box,h+1);
}
} // namespace
int main(){
    using namespace audit;
    L total=0,stop[10]={};
    int max_h=0;
    #pragma omp parallel
    {
        #pragma omp for schedule(dynamic)
        for(int p=0;p<92*24*41;++p){
            int i=p%92,k=p/92%24,t=p/(92*24);
            visit({interval(q(377+i),q(378+i)),interval(q(166+k*9),q(175+k*9)),interval(q(6*t),q(6*t+6))},0);
        }
        #pragma omp critical
        {
            total+=work;max_h=std::max(max_h,depth);
            for(int i=0;i<10;i++)stop[i]+=counts[i];
        }
    }
    L leaves=0;
    for(int i=0;i<10;++i){std::printf("%d %" PRId64 "\n",i,stop[i]);leaves+=stop[i];}
    assert(2*leaves==total+92*24*41);
    std::printf("PASS unscaled widths: %" PRId64 " nodes; maximum additional depth %d\n",total,max_h);
}
