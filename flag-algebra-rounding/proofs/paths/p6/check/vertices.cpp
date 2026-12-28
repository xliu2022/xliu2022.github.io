// Independent Bernstein bound computation. No domination screening.
// Use position counts, a Gray enumeration of all active binary parameters,
// a separate dense Taylor calculation and tensor-fibre degree elevation.
#include <array>
#include <algorithm>
#include <cassert>
#include <numeric>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdint>
#include <omp.h>

using namespace std;
using Long=int64_t;
using Int=__int128_t;
using Packet=array<Long,19>;
using Label=array<int,10>;
using Row=array<Long,10>;
using Mat=array<Row,10>;
const int z[][5]={{19477,1477,-8603,-8603,1477},{-9973,-5173,7547,7547,-5173}};
Mat Z{};
int H[10][10]={};
struct Functional {
    int tag,w;
    Label c,b;
    int rem2,rem3;
    vector<int> active;
};
vector<Functional> terms;
Long up(Int a,Int b=1){
    assert(0<=a&&b>0);
    Int x=a/b+(a%b!=0);
    assert(x<=(Int(1)<<62));
    return Long(x);
}
Long root(Int n,Int d){
    assert(n>=0&&d>0);
    Long a=static_cast<Long>(sqrtl(static_cast<long double>(n)/static_cast<long double>(d)));
    while(Int(a)*a*d<n)++a;
    while(a>0&&Int(a-1)*(a-1)*d>=n)--a;
    assert(Int(a)*a*d>=n);
    return a;
}
void init(const string&fname){
    for(int i=0;i<10;i++)for(int j=0;j<10;j++){
        Z[i][j]=z[(i<5)!=(j<5)][(i-j+10)%5];
        H[i][j]=(i%5==j%5&&i!=j)||
          ((i<5)==(j<5)&&((i-j+10)%5==1||(j-i+10)%5==1));
    }
    ifstream src(fname);Functional a{};
    while(src>>a.tag>>a.w){
        for(auto &x:a.c)src>>x;
        for(auto &x:a.b)src>>x;
        assert(src&&a.tag>=0&&a.tag<=20&&a.w>0);
        a.active.clear();
        for(int i=0;i<10;i++)if(a.c[i])a.active.push_back(i);
        int q=0,m=0;
        // Repeated occurrences of one label can take the same sign at the maximum.
        for(int s=0;s<(1<<a.active.size());s++){
            Label v=a.c;
            for(unsigned j=0;j<a.active.size();j++)if((s>>j)&1)v[a.active[j]]*=-1;
            Long val=0;
            for(int j:a.active)for(int k:a.active)val+=v[j]*Z[j][k]*v[k];
            assert(val>=0&&val<=25*19477);
            if(!s)q=val;
            m=max(m,(int)val);
        }
        a.rem2=up(53LL*q,60000);
        Long t=root(1000000LL*m,25*60000LL);
        Int b=Int(t)*t*t;
        // 100(10*h^3+ (9/4)*h^4+ (81/400)*h^5), h=t/1000
        a.rem3=up(4000000000LL*b+900000*b*t+81*b*t*t,400000000000000LL);
        terms.push_back(a);
    }
    assert(terms.size()==1130&&src.eof());
}
template<bool stdcase>struct Poly {
    Long v,rem;
    Row g;
    // Store the Hessian as a lower triangle including diagonal.
    array<Long,stdcase?55:0> h;
    void add(const Functional& a,Long scale){
        v+=scale;
        rem+=scale*(stdcase?a.rem3:a.rem2);
        for(int j:a.active){
            Long x=scale*a.c[j];g[j]+=x;
            if constexpr(stdcase)for(int k:a.active)if(k<=j)h[j*(j+1)/2+k]+=x*(a.c[k]-(k==j));
        }
    }
    void accum(const Poly& a,Long sign){
        v+=sign*a.v;rem+=sign*a.rem;
        for(int i=0;i<10;i++)g[i]+=sign*a.g[i];
        if constexpr(stdcase)for(int i=0;i<55;i++)h[i]+=sign*a.h[i];
    }
    void endpoint(Packet &out)const{
        Row v1{};Int square=0;
        for(int i=0;i<10;i++){
            Long x=inner_product(g.begin(),g.end(),Z[i].begin(),Long(0));
            v1[i]=x;square+=Int(x)*g[i];
        }
        assert(square>=0);
        if constexpr(!stdcase){
            Long slope=root(square,600);
            for(int j=0;j<19;j++){
                Long b=v*1000000+2500*j*slope+(25LL*j*j*rem+3)/4;
                out[j]=max(out[j],b);
            }
        }else{
            Int T=0,F=0;
            Mat m{};
            for(int i=0;i<10;i++)for(int j=0;j<=i;j++){
                Long a=h[i*(i+1)/2+j];
                if(!a)continue;
                T+=Int(v1[i])*v1[j]*a*(i==j?1:2);
                for(int k=0;k<10;k++){
                    m[k][j]+=Z[k][i]*a;
                    if(i!=j)m[k][i]+=Z[k][j]*a;
                }
            }
            for(int i=0;i<10;i++)for(int j=0;j<=i;j++)F+=Int(m[i][j])*m[j][i]*(i==j?1:2);
            Long hnorm=root(F,120000LL*120000);
            Long slope=root(square,60000);
            Long b2=(square&&T>0)?up(T,120000*square):0;
            assert(b2<=hnorm);
            for(int j=0;j<19;j++){
                Long chord=200*hnorm;
                if(slope>1)chord=min(chord,200*b2+up(Int(5*j)*hnorm*hnorm,slope-1));
                Long b=v*1000000+25000*j*slope+up(25LL*j*j*chord,8)+up(Int(j)*j*j*rem,64);
                out[j]=max(out[j],b);
            }
        }
    }
};
vector<int> boards(){
    vector<int> v;
    bool seen[1024]={};
    for(int mask=0;mask<1024;mask++){
        if(seen[mask])continue;
        int s=9;
        for(int j=0;j<10;j++){
            int d=0;
            for(int i=0;i<10;i++)if(i!=j)d+=H[j][i]!=((mask>>i)&1);
            s=min(s,d);
        }
        if(s==0)continue;
        v.push_back(mask);
        for(int a:{1,4})for(int b=0;b<5;b++)for(int c:{0,5}){
            int x=0;
            for(int j=0;j<10;j++)if((mask>>j)&1)x|=1<<(((a*j+b)%5)+(j<5?c:5-c));
            seen[x]=true;
        }
    }
    assert(v.size()==76);
    return v;
}
template<bool stdcase>Packet eval(int corner,int number,Long& count){
    Poly<stdcase> p[21]{};
    Label index{};
    for(int i=int(stdcase);i<10;i++){
        int bit=stdcase?H[0][i]:(corner>>i)&1;
        int c=number%3;number/=3;
        // Use the ascending order in [0,1/2] and [1/2,1], except
        // for a standard edge where the variable is mismatch.
        index[i]=stdcase&&bit?4-c:2*bit+c;
    }
    for(auto &w:terms){
        int k=w.active.size();
        Long weight=w.w<<(2*(5-k));
        if(stdcase&&!w.c[0])weight*=33;
        for(int i:w.active){
            int l=index[i],a;
            if(stdcase&&i==0){
                if(w.c[i]==1)a=11*(w.b[i]?corner:12-corner);
                else a=corner*(12-corner);
            }else if(w.c[i]>1)a=(l!=0&&l!=4);
            else a=w.b[i]?l:4-l;
            weight*=a;
            if(!weight)break;
        }
        if(weight)p[w.tag].add(w,weight);
    }
    auto v=p[0];
    vector<Poly<stdcase>> diff;
    for(int b=1;b<21;b+=2){
        if(p[b+1].v==0){v.accum(p[b],1);continue;}
        v.accum(p[b+1],1);
        if(p[b].v){
            auto d=p[b];
            d.accum(p[b+1],-1);diff.push_back(d);
        }
    }
    Packet ans{};
    int limit=1<<diff.size();
    v.endpoint(ans);
    for(int x=1;x<limit;x++){
        int j=__builtin_ctz((unsigned)x);
        int plus=!((x>>(j+1))&1);
        v.accum(diff[j],plus?1:-1);
        v.endpoint(ans);
    }
    count+=limit;
    return ans;
}
template<bool stdcase>Long board(int c,vector<Packet>&table){
    constexpr int dim=stdcase?9:10;
    int n=1;for(int d=0;d<dim;d++)n*=3;
    Long count=0;
    vector<Packet> a(n);
    for(int i=0;i<n;i++)a[i]=eval<stdcase>(c,i,count);
    // The first index is eliminated at each round, new index becomes
    // most significant. Work on all 19 radii in parallel.
    constexpr int r=stdcase?5:4;
    constexpr int w[5][3]={{6,0,0},{3,3,0},{1,4,1},{0,3,3},{0,0,6}};
    constexpr int z[4][3]={{3,0,0},{1,2,0},{0,2,1},{0,0,3}};
    for(int d=0;d<dim;d++){
        int m=a.size()/3;
        assert(a.size()==size_t(m)*3);
        vector<Packet> b(m*r);
        for(int k=0;k<r;k++)for(int i=0;i<m;i++){
            auto &v=b[m*k+i];
            for(int j=0;j<3;j++){
                int t=stdcase?w[k][j]:z[k][j];
                if(!t)continue;
                auto &src=a[i*3+j];
                for(int h=0;h<19;h++)v[h]+=t*src[h];
            }
            if(stdcase)for(auto &val:v)val=(val+5)/6;
        }
        a.swap(b);
    }
    for(int i=0;i<(int)a.size();i++){
        int group=0;
        if constexpr(stdcase)for(int x=i;x;x/=5)group+=x%5;
        for(int h=0;h<19;h++)table[group][h]=max(table[group][h],a[i][h]);
    }
    return count;
}
template<bool stdcase>void check(const vector<int>& cases,istream& in){
    const int groups=stdcase?37:1;
    vector<vector<Packet>> tables(cases.size(),vector<Packet>(groups));
    Long total=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
    for(int j=0;j<(int)cases.size();j++)total+=board<stdcase>(cases[j],tables[j]);
    int delta=0;
    for(int i=0;i<19;i++){
        int h=0;string label;
        in>>label>>h;assert(in&&h==i&&label==(stdcase?"standard":"other"));
        for(int k=0;k<groups;k++){
            Long high=0,target=0;in>>target;
            for(auto &T:tables)high=max(high,T[k][i]);
            if(high!=target)delta++;
            assert(high==target);
        }
    }
    cout<<"PASS "<<(stdcase?"standard":"other")<<" choices "<<total<<" deviations "<<delta<<endl;
    assert(total==(stdcase?46517185:731215600));
}
int main(int argc,char**argv){
    assert(argc==3);
    init(argv[1]);
    ifstream in(argv[2]);
    vector<int> heads(13);iota(heads.begin(),heads.end(),0);
    check<true>(heads,in);check<false>(boards(),in);
    string s;assert(!(in>>s));
}
