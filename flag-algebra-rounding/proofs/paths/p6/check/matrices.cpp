// Verify every reported bound on the nine-part simplex by a new construction
// of the matrix of entrywise lower bounds. Does not use the bisection method.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
using namespace std;
using I=int64_t;
using W=__int128;
using T=array<int32_t,14>;
using M=array<array<I,9>,9>;
using Table=array<M,73>;
const int Z[2][5]={{19477,1477,-8603,-8603,1477},{-9973,-5173,7547,7547,-5173}};

struct Curve {
    I f=0,p=0,q=0,r=0,s=0;
    Curve(const T&a,const T&b,const T&c,int percent) {
        array<I,14> u;
        for(int i=0;i<14;i++)
            u[i]=50*I(a[i])+50*I(b[i])+((i>=1&&i<=3)?percent:-percent)*I(c[i]);
        f=u[0];q=u[1];r=u[2];s=u[3];
        W t=0;
        for(int i=0;i<10;i++)for(int j=0;j<10;j++)
            t+=W(u[4+i])*u[4+j]*Z[(i<5)!=(j<5)][(10+i-j)%5];
        assert(t>=0);
        p=I(sqrtl((long double)t/60000));
        while(W(p)*p*60000<t)++p;
        assert(p>=0&&W(p)*p*60000>=t);
        // Each gradient coordinate error has absolute value <=100+percent
        // and every coordinate of y is <=0.57 rho.
        p+=6*(100+percent);
    }
    I radius(int j)const{
        // j/40, exact polynomial evaluation, without Horner's rule
        I err=64000*p*j+1600*q*j*j+40*r*j*j*j+s*j*j*j*j;
        assert(err>=0);
        return err/2560000+bool(err%2560000);
    }
};
vector<T> load(const string&file,size_t n){
    ifstream in(file,ios::binary);
    vector<T> r(n);
    in.read((char*)r.data(),n*sizeof(T));
    assert(in&&in.peek()==EOF);
    return r;
}
int main(int argc,char**argv) {
    assert(argc==2&&sizeof(T)==56);
    string p=string(argv[1])+"/";
    const auto A=load(p+"single.bin",9*13*13);
    const auto B=load(p+"triple_75.bin",81*2*13*13*13);
    const auto D=load(p+"diag_75.bin",9*13*8);
    ifstream in(p+"grid");
    array<array<I,73>,52> Y{};
    int n;
    for(int i=0;i<29;i++){
        int t;
        assert(in>>t);assert(t==(i?23+i:0));
        for(auto &u:Y[t])assert(in>>u);
    }
    string q;assert(!(in>>q));
    vector<Table> tables(28*13);
    #pragma omp parallel for schedule(dynamic)
    for(int id=0;id<28*13;id++){
        const int t=id/13+24;
        const int a=id%13;
        auto &v=tables[id];
        I huge=I(1)<<52;
        for(auto&m:v)for(auto&row:m)row.fill(huge);
        for(int j=0;j<9;j++){
            array<I,73> mon,rep;
            mon.fill(huge);rep.fill(-huge);
            for(int b=0;b<13;b++){
                const auto&g=A[j*169+a*13+b];Curve F(g,g,T{},0);
                for(int r=0;r<=72;r++){
                    I y=F.f-F.radius(r);
                    mon[r]=min(mon[r],y);
                    assert(y>=Y[0][r]);
                }
            }
            for(int b=0;b<8;b++){
                const auto&g=D[j*104+a*8+b];Curve F(g,g,T{},0);
                for(int r=0;r<=72;r++)rep[r]=max(rep[r],F.f+F.radius(r));
            }
            for(int r=0;r<=72;r++){
                I num=100*(mon[r]-Y[t][r])-t*rep[r];
                assert(num>=0);v[r][j][j]=num/100;
            }
            for(int k=j+1;k<9;k++){
                for(int x=0;x<169;x++)for(int h=0;h<2;h++){
                    auto &l=A[j*169+a*13+x/13];
                    auto &m=A[k*169+a*13+x%13];
                    auto &c=B[((j*9+k)*2+h)*2197+a*169+x];
                    Curve F(l,m,c,t);
                    for(int r=0;r<=72;r++)v[r][j][k]=min(v[r][j][k],F.f-F.radius(r)-Y[t][r]);
                }
                for(auto&m:v)m[k][j]=m[j][k];
            }
        }
    }
    ofstream out(p+"test_matrices",ios::binary);
    static_assert(sizeof(Table)==8*81*73);
    for(auto&t:tables)out.write((const char*)&t,sizeof(t));
    assert(out);
    cout<<"Rebuilt "<<tables.size()*73<<" shifted symmetric matrices."<<endl;
}
