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
vector<Grid> grid[6];vector<Grid> extra[6][6];vector<Grid> shared_grid[3][6];int shared_floor;int massppm,taylor_error;vector<Addr> mon[6];map<Addr,int> dict[6];vector<V> sym,orders;
int maps[10][10][10];int mp[10][10],radius,eps,delta; Z lim0,minGain;int batch0,batch1,limit;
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
    for(int i=0;i<10;i++)for(int j=0;j<10;j++){
        int r=i==j?0:(labels[i]&labels[j])?1:7;
        for(const auto&g:sym)if(g[i]==0&&g[j]==r){copy(g.begin(),g.end(),maps[i][j]);break;}
    }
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
vector<Z> values(const V&order,const int* mapping,int channel,vector<Grid>* family){
    vector<Z> tab[6];
    for(int d=1;d<=5;d++){
        int mul[10],pref[11]={};mul[9]=1;for(int k=8;k>=0;k--)mul[k]=mul[k+1]*(d+1);
        for(int k=0;k<10;k++)pref[k+1]=pref[k]+mul[mapping?mapping[order[k]]:order[k]];
        tab[d].reserve(mon[d].size());for(auto m:mon[d]){
            int id=0;for(int k=0;k<d;k++)id+=pref[m[k]];tab[d].push_back(family[d][id][channel]);}
    }
    vector<Z> z;z.reserve(3003);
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
    bool upper=c<0;int offset=upper?3:0;
    auto v=values(o,upper?nullptr:mp[c],0,extra[offset]);
    auto absval=values(o,upper?nullptr:mp[c],1,extra[offset]);
    array<vector<Z>,10> grad;
    for(int i=0;i<10;i++){
        if(upper){grad[i]=values(o,mp[i],0,extra[4]);continue;}
        int rep=i==c?0:(labels[i]&labels[c])?1:7;
        auto perm=find_if(sym.begin(),sym.end(),[&](const V&g){return g[c]==0&&g[i]==rep;});
        if(perm==sym.end())throw runtime_error("pair symmetry");
        grad[i]=values(o,perm->data(),rep==1,extra[offset+(rep==7?2:1)]);
    }
    for(size_t h=0;h<G.size();h++){
        W squares=0;Z sum=0;for(auto&g:grad){squares+=W(g[h])*g[h];sum+=g[h];}
        if(sum!=5*v[h]||absval[h]<0)throw runtime_error("gradient normalization");
        Z penalty=ceil_sqrt(W(10000000)*massppm*(10*squares-W(sum)*sum));
        Z tail=(absval[h]*taylor_error+4)/5;
        Z lower=upper?lim0-v[h]*1000000:v[h]*1000000-minGain;
        G[h]=max(G[h],lower-penalty-tail);
    }
}
void common_pair(const V&o,int c,vector<Z>&G){
    for(int j=0;j<10;j++){
        int r=(c<0||c==j)?0:(labels[c]&labels[j])?1:2;
        const int* g=c<0?mp[j]:maps[c][j];
        auto a=values(o,g,0,shared_grid[r]),b=values(o,g,1,shared_grid[r]);
        for(size_t h=0;h<G.size();h++){
            if(a[h]<0||b[h]<0)throw runtime_error("negative correction weight");
            G[h]+=min(a[h],b[h])*shared_floor;
        }
    }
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
    if(nodes>limit||depth>=105){
        if(batch1==batch0+1&&getenv("F26_DIAGNOSTIC")){
            cerr<<"depth "<<depth<<" nodes "<<nodes<<" point";
            for(int k=0;k<10;k++){double a=0;for(auto&s:shape)a+=s[k]/11;cerr<<" "<<a;}cerr<<"\n";}
        return false;
    }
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
using Family=vector<vector<Z>>;
int refine_depth=0;
Family pair_data(const V&o,int c){
    Family data;
    for(int j=0;j<10;j++){
        int r=(c<0||c==j)?0:(labels[c]&labels[j])?1:2;
        const int* g=c<0?mp[j]:maps[c][j];
        for(int h=0;h<2;h++)data.push_back(values(o,g,h,shared_grid[r]));
    }
    return data;
}
int split_check(const Family&data,const Shape&shape,int depth,int &nodes){
    Table lo(3003);
    for(int k=0;k<3003;k++){
        for(int col=0;col<2;col++){
            Z val=data[col][k];
            for(int j=0;j<10;j++){int h=3+20*col+2*j;
                if(min(data[h][k],data[h+1][k])<0)throw runtime_error("shared lower weight");
                val+=shared_floor*min(data[h][k],data[h+1][k]);
            }lo[k][col]=val;
        }lo[k][2]=data[2][k];
    }
    if(closed(lo)){++nodes;return true;}
    if(depth==refine_depth){int m=0;bool ok=visit(lo,shape,0,m);nodes+=m;return ok;}
    int a=0,b=10;
    if(depth>=2){double longest=-1;for(int i=0;i<11;i++)for(int j=0;j<i;j++){
        double d=0;for(int k=0;k<10;k++){double x=shape[i][k]-shape[j][k];d+=x*x;}
        if(d>longest){a=i;b=j;longest=d;}
    }}
    for(int side=0;side<2;side++){
        int i=side?a:b,j=side?b:a;auto sh=shape;
        for(int k=0;k<10;k++)sh[i][k]=(shape[i][k]+shape[j][k])/2;
        Family out(data.size(),vector<Z>(3003));
        for(size_t z=0;z<data.size();z++)for(int h=0;h<3003;h++){
            auto&r=routes[i][j][h];Z val=0;
            for(int k=0;k<=r.len;k++)val+=bin[r.len][k]*data[z][r.ix[k]];
            out[z][h]=floorDiv(val,1<<r.len);
        }if(!split_check(out,sh,depth+1,nodes))return false;
    }return true;
}
int run(int index,int&nodes){
    auto o=orders[index];auto U=polar(o,-1);sharpen(o,-1,U);if(shared_floor&&!refine_depth)common_pair(o,-1,U);
    if(*min_element(U.begin(),U.end())>0)return 1;
    Family Udata;if(refine_depth)Udata=pair_data(o,-1);
    int dist[10][11];Shape sh{};array<pair<int,int>,10> choice{};
    for(int j=0;j<10;j++)for(int h=0;h<=10;h++){
        if(h){sh[h]=sh[h-1];sh[h][o[h-1]]=1;}
        int d=0;for(int k=0;k<10;k++)if(o[k]!=j)d+=((k<h)!=(!(labels[j]&labels[o[k]])));
        dist[j][h]=d;
    }
    for(int j=0;j<10;j++){int val=100*(*min_element(dist[j],dist[j]+11))+dist[j][3]+dist[j][4];choice[j]={val,j};}sort(choice.begin(),choice.end());
    for(auto [v,j]:choice){
        if(v>choice[0].first+100)break;
        auto G=polar(o,j);sharpen(o,j,G);if(shared_floor&&!refine_depth)common_pair(o,j,G);Table tbl(3003);
        for(size_t n=0;n<tbl.size();n++){int d=0;for(int k:mon[5][n])d+=dist[j][k];
            int sq=0;for(int k=0;k<10;k++)if(j!=o[k]){int z=0;for(int h:mon[5][n])z+=((k<h)!=(!(labels[j]&labels[o[k]])));sq+=z*z;}
            constexpr Z denominator=250000000;
            W r2=W(unit)*unit*massppm*(10*sq-d*d);
            Z pen=ceil_sqrt((r2+denominator-1)/denominator);
            Z cost=min((unit/5000000)*(100000+radius)*d,unit/50*d+pen);
            tbl[n]={U[n],G[n],unit/1000000*delta-cost};}
        if(refine_depth){
            Family data{U,G,{}};data[2].reserve(3003);for(auto&r:tbl)data[2].push_back(r[2]);data.insert(data.end(),Udata.begin(),Udata.end());
            auto Jdata=pair_data(o,j);data.insert(data.end(),Jdata.begin(),Jdata.end());
            if(split_check(data,sh,0,nodes))return 3;
            continue;
        }
        if(closed(tbl))return 2;
        int m=0;bool good=limit>0&&visit(tbl,sh,0,m);nodes+=m;if(good)return 3;
    }return 0;
}
int main(int argc,char**argv){
    if(argc!=11&&argc!=13&&argc!=14&&argc!=15)return 1;massppm=stoi(argv[9]);taylor_error=stoi(argv[10]);eps=stoi(argv[2]);radius=stoi(argv[3]);delta=stoi(argv[4]);batch0=stoi(argv[5]);batch1=stoi(argv[6]);limit=stoi(argv[7]);
    // unit = 120 * 10^5 * 10^6. Floor the lower threshold.
    lim0=Z(W(unit)*480/11111)-unit/1000000*20*eps;minGain=unit/1000000*40*eps;
    if(argc>=13){lim0=Z(W(unit)*480/11111)-unit/1000000*stoi(argv[11]);minGain=unit/1000000*stoi(argv[12]);}
    initialize();for(int d=1;d<=5;d++){int n=1;for(int i=0;i<10;i++)n*=d+1;grid[d].resize(n);
        ifstream in(string(argv[1])+to_string(d),ios::binary);in.read((char*)grid[d].data(),n*sizeof(Grid));if(!in)throw runtime_error("bad grid");}
    for(int h=0;h<6;h++)for(int d=1;d<=5;d++){
        int n=1;for(int k=0;k<10;k++)n*=d+1;extra[h][d].resize(n);
        ifstream in(string(argv[8])+to_string(h)+"-"+to_string(d),ios::binary);in.read((char*)extra[h][d].data(),n*sizeof(Grid));
        if(!in)throw runtime_error("missing gradient grid");}
    if(argc>=14)shared_floor=stoi(argv[13]);if(argc==15)refine_depth=stoi(argv[14]);
    if(shared_floor){
      string dir=string(argv[8]);dir=dir.substr(0,dir.find_last_of('/')+1);
      for(int h=0;h<3;h++)for(int d=1;d<=5;d++){
        int n=1;for(int k=0;k<10;k++)n*=d+1;shared_grid[h][d].resize(n);
        ifstream in(dir+"j"+to_string(h==2?7:h)+"b1-"+to_string(d),ios::binary);
        in.read((char*)shared_grid[h][d].data(),n*sizeof(Grid));if(!in)throw runtime_error("missing shared-pair grid");
      }
    }
    array<int,4> counts{};Z total=0;vector<int> failed;
    #pragma omp parallel for schedule(dynamic,4)
    for(int n=batch0;n<min(batch1,30240);n++){int m=0,k=run(n,m);
        #pragma omp critical
        {++counts[k];total+=m;if(!k&&failed.size()<20)failed.push_back(n);}
    }
    cout<<"{\"range\":["<<batch0<<","<<min(batch1,30240)<<"],\"unresolved\":"<<counts[0]<<",\"U_only\":"<<counts[1]<<",\"linear_mixture\":"<<counts[2]<<",\"subdivision\":"<<counts[3]<<",\"nodes\":"<<total<<",\"first_unresolved\":[";
    for(size_t i=0;i<failed.size();i++)cout<<(i?",":"")<<failed[i];cout<<"]}\n";return counts[0]?2:0;
}
