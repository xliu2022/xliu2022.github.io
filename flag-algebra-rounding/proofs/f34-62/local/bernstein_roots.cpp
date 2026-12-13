// Independent continuous-domain certificate: cover the cube by standard simplices,
// then prove strict positivity from rational simplex Bernstein coefficients.
#include <array>
#include <algorithm>
#include <vector>
#include <map>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <cstdint>
#include <cmath>
using namespace std;
using I=int64_t;using Wide=__int128_t;
constexpr I scale=I(1)<<36, massden=18000;
constexpr int dim=6,vertices=7,degree=5,cols=13;
using Index=array<int,vertices>;using Row=array<I,cols>;using Table=vector<Row>;
using Shape=array<array<double,dim>,vertices>;
struct Term{array<int,5> coord,sign;int mult;array<int,7> tests;Wide masslo,masshi;};
vector<Term> terms;vector<Index> mon[6];map<Index,int> lookup[6];vector<array<int,7>> raise_[5];
vector<int> perm_factor;int binom[6][6],fact[6]={1,1,2,6,24,120};I low[6],high[6];Wide masspow;
int problem,eps,rad,delta;uint64_t nodes=0,roots=0;int maxdepth=0;
struct Route{int n;array<int,6> to;};vector<Route> route[7][7];
I floor_div(Wide a,Wide b){if(a>=0)return I(a/b);return -I((-a+b-1)/b);}
int tpl(int i,int j){if(i==j)return i<3?-1:problem==62;if(i/3==j/3)return i<3;return i%3!=j%3;}
void init(){
    for(int n=0;n<=5;n++){binom[n][0]=binom[n][n]=1;for(int k=1;k<n;k++)binom[n][k]=binom[n-1][k-1]+binom[n-1][k];}
    Index zero{};mon[0]={zero};lookup[0][zero]=0;
    for(int s=0;s<5;s++)for(const auto &v:mon[s]){
        array<int,7> moves{};for(int j=0;j<7;j++){
            Index w=v;w[j]++;auto p=lookup[s+1].emplace(w,mon[s+1].size());
            if(p.second)mon[s+1].push_back(w);moves[j]=p.first->second;
        }raise_[s].push_back(moves);
    }
    if(mon[5].size()!=462)throw runtime_error("bad degree-five basis");
    for(auto m:mon[5]){int x=1;for(auto c:m)x*=fact[c];perm_factor.push_back(x);}
    for(int a=0;a<7;a++)for(int b=0;b<7;b++)if(a!=b)for(auto m:mon[5]){
        Route r{};r.n=m[a];for(int k=0;k<=r.n;k++){r.to[k]=lookup[5].at(m);m[a]--;m[b]++;}route[a][b].push_back(r);
    }
}
void visit(const Table& z,const Shape& box,int depth){
    ++nodes;maxdepth=max(maxdepth,depth);
    for(int j=0;j<cols;j++){bool positive=true;for(const auto&r:z)if(r[j]<=0){positive=false;break;}if(positive)return;}
    if(depth>100)throw runtime_error("undecided simplex");
    int i=0,j=1;double biggest=-1;
    for(int a=0;a<7;a++)for(int b=0;b<a;b++){
        double dist=0;for(int h=0;h<6;h++){const double v=box[a][h]-box[b][h];dist+=v*v*(h<3?1:2);}
        if(dist>biggest){biggest=dist;i=a;j=b;}
    }
    for(int k=0;k<2;k++){
        int a=k?j:i,b=k?i:j;Shape child=box;
        // Coordinates affect only which edge to bisect. Both halves always cover the parent.
        for(int h=0;h<6;h++)child[a][h]=(box[a][h]+box[b][h])/2;
        Table out(z.size());
        for(size_t h=0;h<z.size();h++){
            const auto& r=route[a][b][h];if(!r.n){out[h]=z[h];continue;}
            for(int v=0;v<=r.n;v++)for(int col=0;col<cols;col++)out[h][col]+=binom[r.n][v]*z[r.to[v]][col];
            for(auto &val:out[h])val=floor_div(val,1<<r.n);
        }visit(out,child,depth+1);
    }
}
void start(array<int,6> order){
    int place[6];for(int k=0;k<6;k++)place[order[k]]=k;
    // The sorted terminal sector q_T0 <= q_T1 <= q_T2; crossing order is reversed.
    if(!(place[5]<place[4]&&place[4]<place[3]))return;roots++;
    Shape box{};for(int k=0;k<6;k++){box[k+1]=box[k];box[k+1][order[k]]=1;}
    vector<array<Wide,7>> acc(462);
    for(auto &t:terms){
        int work[2][462]{};work[0][0]=1;
        for(int d=0;d<5;d++){
            auto cur=work[d%2];auto next=work[1-d%2];fill(next,next+mon[d+1].size(),0);
            const int j=t.coord[d],lo=t.sign[d]?place[j]+1:0,hi=t.sign[d]?7:place[j]+1;
            for(size_t h=0;h<mon[d].size();h++)if(cur[h])for(int k=lo;k<hi;k++)next[raise_[d][h][k]]+=cur[h];
        }
        for(int h=0;h<462;h++)if(work[1][h]){
            int coeff=t.mult*work[1][h]*perm_factor[h];
            if(t.tests[0])acc[h][0]-=coeff*t.masshi;
            for(int v=1;v<7;v++){if(t.tests[v]>0)acc[h][v]+=coeff*t.masslo;else if(t.tests[v]<0)acc[h][v]-=coeff*t.masshi;}
        }
    }
    Table z(462);
    for(int h=0;h<462;h++){
        z[h][0]=floor_div(acc[h][0]*scale,120*masspow)+floor_div(Wide(65031104-20000*eps)*scale,1000000000);
        for(int v=1;v<7;v++)z[h][v]=floor_div(acc[h][v]*scale,120*masspow)+floor_div(-Wide(40*eps)*scale,1000000);
        for(int i=0;i<6;i++){
            I cost=0;for(int k=0;k<7;k++)for(int j=0;j<6;j++){
                int t=tpl(i,j);if(t>=0&&(place[j]<k)!=bool(t))cost+=mon[5][h][k]*high[j];
            }
            z[h][7+i]=floor_div(Wide(delta)*scale,1000000)+floor_div(-Wide(cost)*scale,5*massden);
        }
    }
    visit(z,box,0);
}
int main(int argc,char**argv){
    if(argc!=6)return 1;problem=atoi(argv[1]);eps=atoi(argv[2]);rad=atoi(argv[3]);delta=atoi(argv[4]);
    if((problem!=34&&problem!=62)||rad*massden%1000000)return 1;
    for(int j=0;j<6;j++){int base=massden*(j<3?1:2)/9,dev=rad*massden/1000000;low[j]=base-dev;high[j]=base+dev;}
    masspow=1;for(int j=0;j<5;j++)masspow*=massden;
    ifstream in(argv[5]);array<int,6> n,k;while(in>>n[0]){
        for(int j=1;j<6;j++)in>>n[j];for(auto &x:k)in>>x;Term t{};in>>t.mult;for(auto &v:t.tests)in>>v;
        int d=0;t.masslo=t.masshi=1;for(int j=0;j<6;j++)for(int a=0;a<n[j];a++){
            t.coord[d]=j;t.sign[d++]=a<k[j];t.masslo*=low[j];t.masshi*=high[j];
        }if(d!=5)throw runtime_error("wrong degree");terms.push_back(t);
    }
    if(terms.size()!=(problem==34?669:660))return 1;init();
    array<int,6> p{0,1,2,3,4,5};do{start(p);}while(next_permutation(p.begin(),p.end()));
    if(roots!=120)return 1;
    cout<<"{\"case\":"<<problem<<",\"initial_simplices\":"<<roots<<",\"subdivision_nodes\":"<<nodes<<",\"max_depth\":"<<maxdepth<<",\"error_ppm\":"<<eps<<",\"mass_radius_ppm\":"<<rad<<",\"degree_ppm\":"<<delta<<"}\n";
}
