// Cover the ten-dimensional profile cube using ordered simplices modulo S5.
// Grid values are exact integer evaluations on d=1,...,5 lattices. Polarization
// supplies the coefficients of the degree-five Bernstein representation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <vector>
#include <string>
#include <stdexcept>
#include <omp.h>
using namespace std;using Z=int64_t;using W=__int128_t;using V=array<int,10>;using Grid=array<Z,2>;using Addr=array<int,5>;
constexpr Z unit=12000000000000LL;constexpr V labels{3,5,9,17,6,10,18,12,20,24};
vector<Grid> grid[6];vector<Addr> mon[6];map<Addr,int> dict[6];vector<V> sym,orders;
int mp[10][10],radius,eps,delta; Z lim0,minGain;int batch0,batch1,limit;
int bin[6][6]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1}};
struct Sub {int len,at,signed_count;};vector<vector<Sub>> sub;
struct Route{int len;array<int,6> ix;};vector<Route> routes[11][11];
Z floorDiv(Z a,int b){return a>=0?a/b:-((-a+b-1)/b);}
void initialize(){
    array<int,5> p{0,1,2,3,4};
    do{V g{};for(int j=0;j<10;j++){int mask=0;for(int i=0;i<5;i++)if(labels[j]&(1<<i))mask|=1<<p[i];
        g[j]=find(labels.begin(),labels.end(),mask)-labels.begin();}sym.push_back(g);
    }while(next_permutation(p.begin(),p.end()));
    for(int j=0;j<10;j++)for(auto g:sym)if(g[j]==0){copy(g.begin(),g.end(),mp[j]);break;}
    V ord{};auto gen=[&](auto&&r,int at,int used,const vector<V>&st)->void{
        if(at==10){orders.push_back(ord);return;}for(int j=0;j<10;j++)if(!(used>>j&1)){
            if(any_of(st.begin(),st.end(),[&](const V&g){return g[j]<j;}))continue;
            vector<V> nx;for(auto&g:st)if(g[j]==j)nx.push_back(g);ord[at]=j;r(r,at+1,used|(1<<j),nx);
        }
    };gen(gen,0,0,sym);if(orders.size()!=30240)throw runtime_error("symmetry count");
    for(int n=1;n<=5;n++){
        Addr a{};auto f=[&](auto&&r,int at,int lo)->void{
            if(at==n){dict[n][a]=mon[n].size();mon[n].push_back(a);return;}
            for(int k=lo;k<=10;k++){a[at]=k;r(r,at+1,k);}
        };f(f,0,0);
    }
    for(auto a:mon[5]){
        map<pair<int,int>,int> terms;
        for(int s=1;s<32;s++){Addr v{};int n=0;for(int k=0;k<5;k++)if(s>>k&1)v[n++]=a[k];
            terms[{n,dict[n].at(v)}]+=(n%2?1:-1);}
        vector<Sub> v;for(auto&[key,z]:terms)v.push_back({key.first,key.second,z});sub.push_back(v);
    }
    if(mon[5].size()!=3003)throw runtime_error("simplex size");
    for(int i=0;i<11;i++)for(int j=0;j<11;j++)if(i!=j)for(auto a:mon[5]){
        Route r{};r.len=count(a.begin(),a.end(),i);r.ix[0]=dict[5].at(a);
        for(int t=1;t<=r.len;t++){*find(a.begin(),a.end(),i)=j;sort(a.begin(),a.end());r.ix[t]=dict[5].at(a);}routes[i][j].push_back(r);
    }
}
vector<Z> polar(const V&order,int c){
    vector<Z> tab[6];
    for(int d=1;d<=5;d++){
        int mul[10],pref[11]={};mul[9]=1;for(int k=8;k>=0;k--)mul[k]=mul[k+1]*(d+1);
        for(int k=0;k<10;k++)pref[k+1]=pref[k]+mul[c<0?order[k]:mp[c][order[k]]];
        tab[d].reserve(mon[d].size());for(auto m:mon[d]){
            int id=0;for(int k=0;k<d;k++)id+=pref[m[k]];tab[d].push_back(grid[d][id][c>=0]);}
    }
    vector<Z> z;z.reserve(3003);
    for(auto&terms:sub){Z v=0;for(auto&t:terms)v+=t.signed_count*tab[t.len][t.at];z.push_back(c<0?lim0-v:v-minGain);}
    return z;
}
using Three=array<Z,3>;using Table=vector<Three>;using Shape=array<array<double,10>,11>;
struct Point{double x,y;};
bool closed(const Table&t){
    for(int j=0;j<3;j++)if(all_of(t.begin(),t.end(),[&](const Three&r){return r[j]>0;}))return true;
    // Compute a candidate nonnegative separating linear combination. Floats only propose it.
    vector<Point> poly{{1,0},{0,1},{0,0}},next;constexpr double margin=8000;
    for(auto&r:t){
        double a=r[0]-r[2],b=r[1]-r[2],c=r[2]-margin;
        auto eval=[&](Point q){return a*q.x+b*q.y+c;};bool ok=true;
        for(auto q:poly)if(eval(q)<0){ok=false;break;}if(ok)continue;
        next.clear();auto v=poly.back();double sv=eval(v);
        for(auto u:poly){double su=eval(u);if((su>0)!=(sv>0)){double k=sv/(sv-su);next.push_back({v.x+(u.x-v.x)*k,v.y+(u.y-v.y)*k});}
            if(su>=0)next.push_back(u);v=u;sv=su;}
        poly.swap(next);if(poly.empty())return false;
    }
    double vx=0,vy=0;for(auto p:poly){vx+=p.x;vy+=p.y;}constexpr Z den=1LL<<28;
    Z i=clamp((Z)llround(den*vx/poly.size()),Z(0),den),j=clamp((Z)llround(den*vy/poly.size()),Z(0),den-i),k=den-i-j;
    return all_of(t.begin(),t.end(),[&](const Three&r){return W(i)*r[0]+W(j)*r[1]+W(k)*r[2]>0;});
}
bool visit(const Table&z,const Shape&shape,int depth,int&nodes){
    ++nodes;if(closed(z))return true;
    if(nodes>limit||depth>=105)return false;
    int a=0,b=1;double longest=-1;
    for(int i=0;i<11;i++)for(int j=0;j<i;j++){
        double d=0;for(int k=0;k<10;k++){double u=shape[i][k]-shape[j][k];d+=u*u;}
        if(d>longest){a=i;b=j;longest=d;}
    }
    for(int side=0;side<2;side++){int i=side?a:b,j=side?b:a;auto outshape=shape;
        for(int k=0;k<10;k++)outshape[i][k]=(shape[i][k]+shape[j][k])/2;
        Table out(z.size());for(size_t h=0;h<out.size();h++){
            auto&r=routes[i][j][h];if(!r.len){out[h]=z[h];continue;}
            for(int cc=0;cc<3;cc++){Z v=0;for(int k=0;k<=r.len;k++)v+=bin[r.len][k]*z[r.ix[k]][cc];
                out[h][cc]=floorDiv(v,1<<r.len);}
        }
        if(!visit(out,outshape,depth+1,nodes))return false;
    }return true;
}
int run(int index,int&nodes){
    auto o=orders[index];auto U=polar(o,-1);
    if(*min_element(U.begin(),U.end())>0)return 1;
    int dist[10][11];Shape sh{};array<pair<int,int>,10> choice{};
    for(int j=0;j<10;j++)for(int h=0;h<=10;h++){
        if(h){sh[h]=sh[h-1];sh[h][o[h-1]]=1;}
        int d=0;for(int k=0;k<10;k++)if(o[k]!=j)d+=((k<h)!=(!(labels[j]&labels[o[k]])));
        dist[j][h]=d;
    }
    for(int j=0;j<10;j++){int val=100*(*min_element(dist[j],dist[j]+11))+dist[j][3]+dist[j][4];choice[j]={val,j};}sort(choice.begin(),choice.end());
    for(auto [v,j]:choice){
        if(v>choice[0].first+100)break;
        auto G=polar(o,j);Table tbl(3003);
        for(size_t n=0;n<tbl.size();n++){int d=0;for(int k:mon[5][n])d+=dist[j][k];
            tbl[n]={U[n],G[n],unit/1000000*delta-(unit/5000000)*(100000+radius)*d};}
        if(closed(tbl))return 2;
        int m=0;bool good=limit>0&&visit(tbl,sh,0,m);nodes+=m;if(good)return 3;
    }return 0;
}
int main(int argc,char**argv){
    if(argc!=8)return 1;eps=stoi(argv[2]);radius=stoi(argv[3]);delta=stoi(argv[4]);batch0=stoi(argv[5]);batch1=stoi(argv[6]);limit=stoi(argv[7]);
    // unit = 120 * 10^5 * 10^6. Floor the lower threshold.
    lim0=Z(W(unit)*480/11111)-unit/1000000*20*eps;minGain=unit/1000000*40*eps;
    initialize();for(int d=1;d<=5;d++){int n=1;for(int i=0;i<10;i++)n*=d+1;grid[d].resize(n);
        ifstream in(string(argv[1])+to_string(d),ios::binary);in.read((char*)grid[d].data(),n*sizeof(Grid));if(!in)throw runtime_error("bad grid");}
    array<int,4> counts{};Z total=0;vector<int> failed;
    #pragma omp parallel for schedule(dynamic,4)
    for(int n=batch0;n<min(batch1,30240);n++){int m=0,k=run(n,m);
        #pragma omp critical
        {++counts[k];total+=m;if(!k&&failed.size()<20)failed.push_back(n);}
    }
    cout<<"{\"range\":["<<batch0<<","<<min(batch1,30240)<<"],\"unresolved\":"<<counts[0]<<",\"U_only\":"<<counts[1]<<",\"linear_mixture\":"<<counts[2]<<",\"subdivision\":"<<counts[3]<<",\"nodes\":"<<total<<",\"first_unresolved\":[";
    for(size_t i=0;i<failed.size();i++)cout<<(i?",":"")<<failed[i];cout<<"]}\n";return counts[0]?2:0;
}
