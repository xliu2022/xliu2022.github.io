// Cover the nine-dimensional profile cube using ordered simplices modulo the rook group.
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
using namespace std;using Z=int64_t;using W=__int128_t;using V=array<int,9>;using Grid=array<Z,2>;using Addr=array<int,5>;
constexpr Z unit=120LL*59049*1000000;
bool linked(int i,int j){return i!=j&&(i/3==j/3||i%3==j%3);}
vector<Grid> grid[6];vector<Grid> extra[3][6];int massppm,taylor_error;vector<Addr> mon[6];map<Addr,int> dict[6];vector<V> sym,orders;
int mp[9][9],radius,eps,delta; Z lim0,minGain;int batch0,batch1,limit;
int bin[6][6]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1}};
struct Sub {int len,at,signed_count;};vector<vector<Sub>> sub;
struct Route{int len;array<int,6> ix;};vector<Route> routes[10][10];
Z floorDiv(Z a,int b){return a>=0?a/b:-((-a+b-1)/b);}
void initialize(){
    array<int,3> p{0,1,2};do{array<int,3> q{0,1,2};do{for(int s=0;s<2;s++){V g;for(int i=0;i<9;i++)g[i]=s?3*q[i%3]+p[i/3]:3*p[i/3]+q[i%3];sym.push_back(g);}}while(next_permutation(q.begin(),q.end()));}while(next_permutation(p.begin(),p.end()));
    for(int j=0;j<9;j++)for(auto g:sym)if(g[j]==0){copy(g.begin(),g.end(),mp[j]);break;}
    V ord{};auto gen=[&](auto&&r,int at,int used,const vector<V>&st)->void{
        if(at==9){orders.push_back(ord);return;}for(int j=0;j<9;j++)if(!(used>>j&1)){
            if(any_of(st.begin(),st.end(),[&](const V&g){return g[j]<j;}))continue;
            vector<V> nx;for(auto&g:st)if(g[j]==j)nx.push_back(g);ord[at]=j;r(r,at+1,used|(1<<j),nx);
        }
    };gen(gen,0,0,sym);if(orders.size()!=5040)throw runtime_error("symmetry count");
    for(int n=1;n<=5;n++){
        for(int k=1;k<n;k++)if(bin[n][k]!=bin[n-1][k-1]+bin[n-1][k])throw runtime_error("binomial subdivision");
        Addr a{};auto f=[&](auto&&r,int at,int lo)->void{
            if(at==n){dict[n][a]=mon[n].size();mon[n].push_back(a);return;}
            for(int k=lo;k<=9;k++){a[at]=k;r(r,at+1,k);}
        };f(f,0,0);
    }
    for(auto a:mon[5]){
        map<pair<int,int>,int> terms;
        for(int s=1;s<32;s++){Addr v{};int n=0;for(int k=0;k<5;k++)if(s>>k&1)v[n++]=a[k];
            terms[{n,dict[n].at(v)}]+=(n%2?1:-1);}
        vector<Sub> v;for(auto&[key,z]:terms)v.push_back({key.first,key.second,z});sub.push_back(v);
    }
    if(mon[5].size()!=2002)throw runtime_error("simplex size");
    for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(i!=j)for(auto a:mon[5]){
        Route r{};r.len=count(a.begin(),a.end(),i);r.ix[0]=dict[5].at(a);
        for(int t=1;t<=r.len;t++){*find(a.begin(),a.end(),i)=j;sort(a.begin(),a.end());r.ix[t]=dict[5].at(a);}routes[i][j].push_back(r);
    }
}
vector<Z> values(const V&order,const int* mapping,int channel,vector<Grid>* family){
    vector<Z> tab[6];
    for(int d=1;d<=5;d++){
        int mul[9],pref[10]={};mul[8]=1;for(int k=7;k>=0;k--)mul[k]=mul[k+1]*(d+1);
        for(int k=0;k<9;k++)pref[k+1]=pref[k]+mul[mapping?mapping[order[k]]:order[k]];
        tab[d].reserve(mon[d].size());for(auto m:mon[d]){
            int id=0;for(int k=0;k<d;k++)id+=pref[m[k]];tab[d].push_back(family[d][id][channel]);}
    }
    vector<Z> z;z.reserve(2002);
    for(auto&terms:sub){Z v=0;for(auto&t:terms)v+=t.signed_count*tab[t.len][t.at];z.push_back(v);}
    return z;
}
vector<Z> polar(const V&o,int c){
    auto a=values(o,c<0?nullptr:mp[c],c>=0,grid);
    for(Z&v:a)v=c<0?lim0-v:v-minGain;return a;
}
Z ceil_sqrt(W n){
    if(n<0)throw runtime_error("negative variance");
    Z t=(Z)sqrtl((long double)n);while(W(t)*t<n)++t;while(t&&W(t-1)*(t-1)>=n)--t;return t;
}
void sharpen(const V&o,int c,vector<Z>&G){
    auto v=values(o,mp[c],0,extra[0]),absval=values(o,mp[c],1,extra[0]);
    array<vector<Z>,9> grad;
    for(int i=0;i<9;i++){
        int rep=i==c?0:linked(i,c)?1:4;
        auto perm=find_if(sym.begin(),sym.end(),[&](const V&g){return g[c]==0&&g[i]==rep;});
        if(perm==sym.end())throw runtime_error("pair symmetry");
        grad[i]=values(o,perm->data(),rep==1,extra[rep==4?2:1]);
    }
    for(size_t h=0;h<G.size();h++){
        W squares=0;Z sum=0;for(auto&g:grad){squares+=W(g[h])*g[h];sum+=g[h];}
        if(sum!=5*v[h]||absval[h]<0)throw runtime_error("gradient normalization");
        Z penalty=ceil_sqrt(W(9000000)*massppm*(9*squares-W(sum)*sum));
        G[h]=max(G[h],v[h]*1000000-penalty-absval[h]*taylor_error-minGain);
    }
}
using Three=array<Z,3>;using Table=vector<Three>;using Shape=array<array<double,9>,10>;
struct Point{double x,y;};
using Record=array<Z,4>;thread_local Three accepted;thread_local vector<Record> branch;
vector<vector<Record>> certificates;vector<int> chosen;
void leaf(){branch.push_back({0,accepted[0],accepted[1],accepted[2]});}
void record(int index,int j){if(!certificates.empty()){certificates[index]=branch;chosen[index]=j;}}

bool closed(const Table&t){
    for(int j=0;j<3;j++)if(all_of(t.begin(),t.end(),[&](const Three&r){return r[j]>0;})){accepted={0,0,0};accepted[j]=1;return true;}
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
    accepted={i,j,k};return all_of(t.begin(),t.end(),[&](const Three&r){return W(i)*r[0]+W(j)*r[1]+W(k)*r[2]>0;});
}
bool visit(const Table&z,const Shape&shape,int depth,int&nodes){
    ++nodes;if(closed(z)){leaf();return true;}
    if(nodes>limit||depth>=105)return false;
    int a=0,b=1;double longest=-1;
    for(int i=0;i<10;i++)for(int j=0;j<i;j++){
        double d=0;for(int k=0;k<9;k++){double u=shape[i][k]-shape[j][k];d+=u*u;}
        if(d>longest){a=i;b=j;longest=d;}
    }
    branch.push_back({1,a,b,0});
    for(int side=0;side<2;side++){int i=side?a:b,j=side?b:a;auto outshape=shape;
        for(int k=0;k<9;k++)outshape[i][k]=(shape[i][k]+shape[j][k])/2;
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
    if(*min_element(U.begin(),U.end())>0){branch.clear();accepted={1,0,0};leaf();record(index,0);return 1;}
    int dist[9][10];Shape sh{};array<pair<int,int>,9> choice{};
    for(int j=0;j<9;j++)for(int h=0;h<=9;h++){
        if(h){sh[h]=sh[h-1];sh[h][o[h-1]]=1;}
        int d=0;for(int k=0;k<9;k++)if(o[k]!=j)d+=((k<h)!=linked(j,o[k]));
        dist[j][h]=d;
    }
    for(int j=0;j<9;j++){int val=100*(*min_element(dist[j],dist[j]+10))+dist[j][3]+dist[j][4];choice[j]={val,j};}sort(choice.begin(),choice.end());
    for(auto [v,j]:choice){
        if(v>choice[0].first+100)break;
        auto G=polar(o,j);sharpen(o,j,G);Table tbl(2002);
        for(size_t n=0;n<tbl.size();n++){int d=0;for(int k:mon[5][n])d+=dist[j][k];
            tbl[n]={U[n],G[n],unit/1000000*delta-(unit/45+unit/5000000*radius)*d};}
        branch.clear();if(closed(tbl)){leaf();record(index,j);return 2;}
        int m=0;bool good=limit>0&&visit(tbl,sh,0,m);nodes+=m;if(good){record(index,j);return 3;}
    }return 0;
}
int main(int argc,char**argv){
    if(argc!=11&&argc!=12)return 1;if(argc==12){certificates.resize(5040);chosen.resize(5040);}massppm=stoi(argv[9]);taylor_error=stoi(argv[10]);eps=stoi(argv[2]);radius=stoi(argv[3]);delta=stoi(argv[4]);batch0=stoi(argv[5]);batch1=stoi(argv[6]);limit=stoi(argv[7]);
    // unit = 120 * 9^5 * 10^6. Floor the lower threshold.
    lim0=Z(W(unit)*360/7381)-unit/1000000*20*eps;minGain=unit/1000000*40*eps;
    initialize();for(int d=1;d<=5;d++){int n=1;for(int i=0;i<9;i++)n*=d+1;grid[d].resize(n);
        ifstream in(string(argv[1])+to_string(d),ios::binary);in.read((char*)grid[d].data(),n*sizeof(Grid));if(!in)throw runtime_error("bad grid");}
    for(int h=0;h<3;h++)for(int d=1;d<=5;d++){
        int n=1;for(int k=0;k<9;k++)n*=d+1;extra[h][d].resize(n);
        ifstream in(string(argv[8])+to_string(h)+"-"+to_string(d),ios::binary);in.read((char*)extra[h][d].data(),n*sizeof(Grid));
        if(!in)throw runtime_error("missing gradient grid");}
    array<int,4> counts{};Z total=0;vector<int> failed;
    #pragma omp parallel for schedule(dynamic,4)
    for(int n=batch0;n<min(batch1,5040);n++){int m=0,k=run(n,m);
        #pragma omp critical
        {++counts[k];total+=m;if(!k&&failed.size()<20)failed.push_back(n);}
    }
    if(argc==12){ofstream out(argv[11]);for(int h=batch0;h<min(batch1,5040);h++){
        out<<h<<' '<<chosen[h];for(int u:orders[h])out<<' '<<u;out<<' '<<certificates[h].size()<<'\n';
        for(auto t:certificates[h])out<<t[0]<<' '<<t[1]<<' '<<t[2]<<' '<<t[3]<<'\n';
    }if(!out)throw runtime_error("certificate output");}
    cout<<"{\"range\":["<<batch0<<","<<min(batch1,5040)<<"],\"unresolved\":"<<counts[0]<<",\"U_only\":"<<counts[1]<<",\"linear_mixture\":"<<counts[2]<<",\"subdivision\":"<<counts[3]<<",\"nodes\":"<<total<<",\"first_unresolved\":[";
    for(size_t i=0;i<failed.size();i++)cout<<(i?",":"")<<failed[i];cout<<"]}\n";return counts[0]?2:0;
}
