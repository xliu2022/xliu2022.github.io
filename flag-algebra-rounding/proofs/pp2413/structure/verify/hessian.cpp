// Interval verification for the ideal part, 4 variables. Exact integer bounds.
#include <cstdio>
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;
#ifdef NDEBUG
#error Do not use NDEBUG
#endif
using I=int64_t;
constexpr I T=100000000;
struct R{
    I l,h;
    R(I x=0):l(x*T),h(x*T){}
    R(I a,I b):l(a),h(b){}
};
R operator+(R a,R b){return {a.l+b.l,a.h+b.h};}
R operator-(R a){return {-a.h,-a.l};}
R operator-(R a,R b){return a+(-b);}
R operator*(R a,R b){
    assert(max(abs(a.l),abs(a.h))<=80*T && max(abs(b.l),abs(b.h))<=80*T);
    assert(max(abs(a.l),abs(a.h))<=9*T || max(abs(b.l),abs(b.h))<=9*T);
    I m=a.l*b.l,n=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {min({m,n,r,s})/T-1,max({m,n,r,s})/T+1};
}
R operator/(R a,R b){
    assert(b.l>0);
    return a*R(T*T/b.h,T*T/b.l+1);
}
R logbound(R x){
    R z=(x-1)/(x+1),p=z,w=z*z,v;
    assert(z.l>=0 && z.h<T/3);
    for(int k=0;k<9;k++){v=v+p/(2*k+1);p=p*w;}
    return 2*v+R(0,1); // 2*3^-19/(19*(1-1/9)) < 1e-8
}
using Vec=array<R,3>;
using Mat=array<Vec,3>;
void add(Mat &H,R d,R m,Vec u,Vec v,Mat r,Mat t){
    R f=logbound(d/m),g=d/m-1;
    R a=2*d*f-2*d+2*m,b=-g*g*m,c=2*f,e=-2*g,w=g*(g+2);
    for(int i=0;i<3;i++)for(int j=i;j<3;j++)
        H[i][j]=H[i][j]+a*r[i][j]+b*t[i][j]+c*u[i]*u[j]+e*(u[i]*v[j]+u[j]*v[i])+w*v[i]*v[j];
}
I check(R a,R p,R q,R s){
    R D=(3+s)/2,x=1-a,y=1+a;
    R A=x*x-q*q,B=y*y-p*p;
    Vec u={-2*x,0,-2*q},v={2*y,-2*p,0};
    Mat L={Vec{2,0,0},Vec{0,0,0},Vec{0,0,-2}};
    Mat M={Vec{2,0,0},Vec{0,-2,0},Vec{0,0,0}};
    Mat H{};
    for(int i=0;i<3;i++)for(int j=i;j<3;j++)H[i][j]=A*M[i][j]+B*L[i][j]+u[i]*v[j]+v[i]*u[j];
    Mat P={Vec{-1,0,0},Vec{0,0,-1},Vec{0,-1,-1}},
        Q={Vec{-1,0,0},Vec{0,-1,1},Vec{0,1,0}};
    add(H,D-a-(a*a+q*q)/2-p*q,A,{-1-a,-q,-q-p},u,P,L);
    add(H,D+a-(a*a+p*p)/2+p*q,B,{1-a,q-p,p},v,Q,M);
    // negative row-sums after positive diagonal rescaling
    I weight[]={4,1,1},ans=0;
    for(int i=0;i<3;i++){
        I val=H[i][i].h+(i==0?44:22)*(T/100);
        val*=weight[i];
        for(int j=0;j<3;j++)if(j!=i){
            R t=H[min(i,j)][max(i,j)];
            val+=weight[j]*max(t.h,-t.l);
        }
        ans=max(ans,val+1);
    }
    return ans;
}
int main(){
    I bad=0;
    constexpr I w=T/2000, d=T/500;
    #pragma omp parallel for collapse(2) reduction(+:bad)
    for(I i=-28;i<28;i++)for(I j=-28;j<28;j++)
      for(I k=-28;k<28;k++)for(I t=195;t<212;t++)
        bad+=check({i*w,(i+1)*w},{j*w,(j+1)*w},{k*w,(k+1)*w},{t*d,(t+1)*d})>0;
    printf("Hessian: %ld boxes, %ld failed\n",I(56*56*56*17),bad);
    assert(!bad);
}
