// Standalone integer proof checker. It reads the subdivision and nonnegative
// leaf weights. Each child is bounded by repeated pairwise de Casteljau means.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;using I=int64_t;using Wide=__int128_t;using Exp=array<int,5>;using Perm=array<int,9>;
using Pair=array<I,2>;using Vec=array<I,3>;using Rec=array<I,4>;
void test(bool a){if(!a)throw runtime_error("invalid rook subdivision certificate");}
bool adjacent(int i,int j){return i!=j&&(i%3==j%3||i/3==j/3);}
struct Trace{Perm order;int color;vector<Rec> nodes;};
vector<Pair> grid[4][6];vector<Perm> group;vector<Exp> ex[6];map<Exp,int> ids[6];vector<array<pair<int,int>,31>> polar;
struct Route{int len;array<int,6> ids;};vector<Route> nexts[10][10];constexpr I U=120LL*59049*1000000;
void setup(){
    // Generate the symmetry group by row/column transpositions and transposition.
    Perm one; iota(one.begin(),one.end(),0);set<Perm> G{one};group.push_back(one);
    for(size_t at=0;at<group.size();at++)for(int move=0;move<5;move++){Perm out{};for(int i=0;i<9;i++){
        int x=group[at][i]/3,y=group[at][i]%3;
        if(move==4)swap(x,y);else{int &q=move<2?x:y;int k=move%2;if(q==k)q++;else if(q==k+1)q--;}
        out[i]=3*x+y;}if(G.insert(out).second)group.push_back(out);}test(G.size()==72);
    for(int d=1;d<=5;d++){Exp a{};auto gen=[&](auto&&go,int j,int lo)->void{
        if(j==d){ids[d][a]=ex[d].size();ex[d].push_back(a);return;}
        for(int k=lo;k<10;k++){a[j]=k;go(go,j+1,k);}
    };gen(gen,0,0);}
    for(auto a:ex[5]){array<pair<int,int>,31> ar{};for(int mask=1;mask<32;mask++){Exp v{};int d=0;
        for(int j=0;j<5;j++)if(mask>>j&1)v[d++]=a[j];ar[mask-1]={d,ids[d].at(v)};}polar.push_back(ar);}
    for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(i!=j)for(auto v:ex[5]){
        Route r{};r.len=count(v.begin(),v.end(),i);for(int h=0;h<=r.len;h++){r.ids[h]=ids[5].at(v);if(h<r.len){*find(v.begin(),v.end(),i)=j;sort(v.begin(),v.end());}}
        nexts[i][j].push_back(r);}
}
void load(const string& prefix,int family){
    for(int d=1;d<=5;d++){int N=1;for(int j=0;j<9;j++)N*=d+1;auto &arr=grid[family][d];arr.resize(N);
        ifstream in(prefix+to_string(d),ios::binary);in.read((char*)arr.data(),N*sizeof(Pair));test(bool(in)&&in.peek()==EOF);}
}
vector<I> controls(const Perm&o,int fam,int channel){
    vector<I> t[6];for(int d=1;d<=5;d++){int places[9];places[8]=1;for(int k=7;k>=0;k--)places[k]=(d+1)*places[k+1];
        int weights[10]{};for(int k=0;k<9;k++)weights[k+1]=weights[k]+places[o[k]];
        for(auto &a:ex[d]){int idx=0;for(int k=0;k<d;k++)idx+=weights[a[k]];t[d].push_back(grid[fam][d][idx][channel]);}}
    vector<I> out;for(const auto&r:polar){I z=0;for(auto [d,j]:r)z+=d%2?t[d][j]:-t[d][j];out.push_back(z);}return out;
}
I ceiling_root(Wide z){
    test(z>=0);I lo=0,hi=1;while(Wide(hi)*hi<z)hi*=2;
    while(lo<hi){I mid=lo+(hi-lo)/2;if(Wide(mid)*mid>=z)hi=mid;else lo=mid+1;}return lo;
}
Perm image(const Perm&o,int j,int h,int rep){
    for(auto&p:group)if(p[j]==0&&(h<0||p[h]==rep)){Perm a;for(int k=0;k<9;k++)a[k]=p[o[k]];return a;}
    throw runtime_error("missing pair orbit");
}
vector<Vec> initial(Trace const&t){
    int c=t.color;const Perm&o=t.order;auto base=image(o,c,-1,0);
    auto u=controls(o,0,0),j=controls(base,0,1),signed_=controls(base,1,0),abs_=controls(base,1,1);
    array<vector<I>,9> grad;
    for(int h=0;h<9;h++){int rep=c==h?0:adjacent(c,h)?1:4;grad[h]=controls(image(o,c,h,rep),rep==4?3:2,rep==1);}
    int dist[10]{};for(int k=0;k<10;k++)for(int h=0;h<9;h++)if(o[h]!=c)dist[k]+=(h<k)!=adjacent(c,o[h]);
    vector<Vec> result;for(size_t m=0;m<u.size();m++){
        I sum=0;Wide n2=0;for(auto&v:grad){sum+=v[m];n2+=Wide(v[m])*v[m];}
        test(sum==5*signed_[m]&&abs_[m]>=0);I pen=ceiling_root(Wide(450000000)*(9*n2-Wide(sum)*sum));
        I jlo=max(j[m],1000000*signed_[m]-pen-43161*abs_[m]);
        int d=0;for(int k:ex[5][m])d+=dist[k];
        result.push_back({I(Wide(U)*360/7381)-1000*(U/1000000)-u[m],jlo-2000*(U/1000000),
                          65000*(U/1000000)-(U/45+7072*(U/5000000))*d});
    }return result;
}
I below_half(I x){return x>=0?x/2:-((-x+1)/2);}
vector<Vec> child(const vector<Vec>& controls,int i,int j){
    vector<Vec> out;for(auto const &r:nexts[i][j]){array<Vec,6> t{};for(int k=0;k<=r.len;k++)t[k]=controls[r.ids[k]];
        for(int n=r.len;n>0;n--)for(int h=0;h<n;h++)for(int k=0;k<3;k++)t[h][k]=below_half(t[h][k]+t[h+1][k]);out.push_back(t[0]);}return out;
}
int verify(const Trace&t){
    size_t at=0;int leaves=0;auto read=[&](auto&&go,const vector<Vec>& v)->void{
        test(at<t.nodes.size());auto [type,a,b,c]=t.nodes[at++];
        if(type==0){test(min({a,b,c})>=0);for(auto r:v)test(Wide(a)*r[0]+Wide(b)*r[1]+Wide(c)*r[2]>0);leaves++;return;}
        test(type==1&&c==0&&a>=0&&b>=0&&a<10&&b<10&&a!=b);go(go,child(v,b,a));go(go,child(v,a,b));
    };read(read,initial(t));test(at==t.nodes.size());return leaves;
}
int main(int argc,char**argv){
    test(argc==4);setup();load(argv[1],0);for(int k=0;k<3;k++)load(string(argv[2])+to_string(k)+"-",k+1);
    ifstream f(argv[3]);vector<Trace> ts;set<Perm> all;int index,c,n;unsigned long long nodes=0,leaves=0;
    while(f>>index>>c){test(index==(int)ts.size()&&c>=0&&c<9);Trace t;t.color=c;for(int &h:t.order)f>>h;auto o=t.order;sort(o.begin(),o.end());for(int j=0;j<9;j++)test(o[j]==j);
        for(auto &g:group){for(int j=0;j<9;j++)o[j]=g[t.order[j]];test(all.insert(o).second);}
        f>>n;test(n>0);t.nodes.resize(n);for(auto &v:t.nodes)for(I &q:v)f>>q;test(bool(f));nodes+=n;ts.push_back(move(t));}
    test(ts.size()==5040&&all.size()==362880);
    #pragma omp parallel for schedule(dynamic,4) reduction(+:leaves)
    for(size_t i=0;i<ts.size();i++)leaves+=verify(ts[i]);
    cout<<"{\"full_coordinate_orders\":"<<all.size()<<",\"representatives\":"<<ts.size()<<",\"nodes\":"<<nodes<<",\"strict_leaves\":"<<leaves<<"}\n";
}
