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
constexpr I scale=I(1)<<36, massden=6000;
constexpr int dim=6,vertices=7,degree=5,cols=13;
using Index=array<int,vertices>;using Row=array<I,cols>;using Table=vector<Row>;
using Shape=array<array<double,dim>,vertices>;
struct Term{array<int,5> coord,sign;int mult;array<int,7> tests;Wide masslo,masshi;};
vector<Term> terms;vector<Index> mon[6];map<Index,int> lookup[6];vector<array<int,7>> raise_[5];
vector<int> perm_factor;int binom[6][6],fact[6]={1,1,2,6,24,120};I low[6],high[6];Wide masspow;
int eps,sppm,delta; int charges[4096][7]; bool success=true; unsigned failures=0;uint64_t nodes=0,roots=0;int maxdepth=0;
struct Route{int n;array<int,6> to;};vector<Route> route[7][7]; Table scratch[70];
I floor_div(Wide a,Wide b){if(a>=0)return I(a/b);return -I((-a+b-1)/b);}
int tpl(int i,int j){return i==j?-1:(i<5&&j<5&&((i-j+5)%5==1||(j-i+5)%5==1));}
int polarized[7776][32];
void independent_polarization(){
    for(int key=0;key<7776;key++){
        int z=key,c[5];for(int j=0;j<5;j++){c[j]=z%6;z/=6;}
        array<int,5> assignment{0,1,2,3,4};do{
            int mask=0;for(int f=0;f<5;f++)if(assignment[f]>=5-c[f])mask|=1<<f;
            polarized[key][mask]++;
        }while(next_permutation(assignment.begin(),assignment.end()));
    }
}
void init(){
    independent_polarization();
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
bool visit(const Table& z,const Shape& box,int depth){
    ++nodes;maxdepth=max(maxdepth,depth);
    for(int j=0;j<cols;j++){bool positive=true;for(const auto&r:z)if(r[j]<=0){positive=false;break;}if(positive)return true;}
    if(depth>65){if(!failures){cerr<<"undecided parameters";for(int i=0;i<6;i++){double a=0;for(auto x:box)a+=x[i]/7;cerr<<" "<<a;}cerr<<"\n";}return false;}
    int i=0,j=1;double biggest=-1;
    for(int a=0;a<7;a++)for(int b=0;b<a;b++){
        double dist=0;for(int h=0;h<6;h++){const double v=box[a][h]-box[b][h];dist+=v*v*(h<3?1:2);}
        if(dist>biggest){biggest=dist;i=a;j=b;}
    }
    for(int k=0;k<2;k++){
        int a=k?j:i,b=k?i:j;Shape child=box;
        // Coordinates affect only which edge to bisect. Both halves always cover the parent.
        for(int h=0;h<6;h++)child[a][h]=(box[a][h]+box[b][h])/2;
        Table& out=scratch[depth+1];out.resize(z.size());
        for(size_t h=0;h<z.size();h++){
            const auto& r=route[a][b][h];if(!r.n){out[h]=z[h];continue;}
            Row sums{};for(int v=0;v<=r.n;v++)for(int col=0;col<cols;col++)sums[col]+=binom[r.n][v]*z[r.to[v]][col];
            for(int c=0;c<cols;c++)out[h][c]=floor_div(sums[c],1<<r.n);
        }if(!visit(out,child,depth+1))return false;
    }
    return true;
}
void start(array<int,6> order){
    int place[6];for(int k=0;k<6;k++)place[order[k]]=k;
    for(int rot=0;rot<5;rot++)for(int dir:{1,4}){auto image=order;for(int &v:image)if(v<5)v=(rot+dir*v)%5;if(image<order)return;}
    roots++;
    Shape box{};for(int k=0;k<6;k++){box[k+1]=box[k];box[k+1][order[k]]=1;}
    vector<array<Wide,7>> acc(462);
    for(auto &t:terms){
        int work[2][462]{};work[0][0]=1;
        for(int d=0;d<5;d++){
            auto cur=work[d%2];auto next=work[1-d%2];fill(next,next+mon[d+1].size(),0);
            const int j=t.coord[d],lo=t.sign[d]?place[j]+1:0,hi=t.sign[d]?7:place[j]+1;
            for(size_t h=0;h<mon[d].size();h++)if(cur[h])for(int k=lo;k<hi;k++)next[raise_[d][h][k]]+=cur[h];
        }
        for(int h=0;h<462;h++){
            int key=0,mask=0;
            for(int f=4;f>=0;f--){int slots=0;for(int v=place[t.coord[f]]+1;v<7;v++)slots+=mon[5][h][v];
                key=6*key+slots;if(t.sign[f])mask|=1<<f;}
            if(work[1][h]*perm_factor[h]!=polarized[key][mask])throw runtime_error("independent polarization disagrees");
            if(!work[1][h])continue;
            int coeff=t.mult*work[1][h]*perm_factor[h];
            if(t.tests[0])acc[h][0]-=coeff*t.masshi;
            for(int v=1;v<7;v++){if(t.tests[v]>0)acc[h][v]+=coeff*t.masslo;else if(t.tests[v]<0)acc[h][v]-=coeff*t.masshi;}
        }
    }
    Table z(462);
    for(int h=0;h<462;h++){
        int pref[7]={},pw[6]={1024,256,64,16,4,1};for(int g=0;g<6;g++)pref[g+1]=pref[g]+pw[order[g]];
        int idx[5],n=0,sum[7]={};for(int i=0;i<7;i++)for(int r=0;r<mon[5][h][i];r++)idx[n++]=i;
        for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=b+1;c<5;c++){
            int at=pref[idx[a]]+pref[idx[b]]+pref[idx[c]];for(int j=0;j<7;j++)sum[j]+=charges[at][j];
        }
        for(int j=0;j<7;j++){
            Wide den=Wide(1000000)*72*10*massden*massden*massden;
            z[h][j]=floor_div(acc[h][j]*scale,120*masspow)+floor_div(-Wide(sum[j])*scale*20*eps*high[0]*high[0]*high[0],den)
                +floor_div(-Wide(j?120:60)*eps*eps*scale,1000000000000LL);
            if(!j)z[h][j]+=floor_div(Wide(1553113928107LL)*scale,100000000000000LL);
        }
        for(int i=0;i<6;i++){
            I cost=0;for(int k=0;k<7;k++)for(int j=0;j<6;j++){
                int t=tpl(i,j);if(t>=0&&(place[j]<k)!=bool(t))cost+=mon[5][h][k]*high[j];
            }
            z[h][7+i]=floor_div(Wide(delta)*scale,1000000)+floor_div(-Wide(cost)*scale,5*massden);
        }
    }
    if(!visit(z,box,0))failures++;
}
int main(int argc,char**argv){
    if(argc!=6&&argc!=7)return 1;eps=atoi(argv[1]);sppm=atoi(argv[2]);delta=atoi(argv[3]);
    ifstream input(argv[5]);for(auto &r:charges)for(auto &v:r)if(!(input>>v)||v<0)throw runtime_error("charges");
    int dev=0;while(Wide(dev)*dev*6000000<Wide(5)*sppm*massden*massden)++dev;
    for(int j=0;j<6;j++){low[j]=massden/6-dev;high[j]=massden/6+dev;}if(low[0]<=0)return 1;
    masspow=1;for(int j=0;j<5;j++)masspow*=massden;
    map<array<int,6>,pair<I,I>> bands;
    if(argc==7){ifstream fp(argv[6]);array<int,6> v;I lo,hi;while(fp>>v[0]){for(int j=1;j<6;j++)fp>>v[j];fp>>lo>>hi;bands[v]={lo,hi};}if(!fp.eof())return 1;}
    ifstream in(argv[4]);array<int,6> n,k;while(in>>n[0]){
        for(int j=1;j<6;j++)in>>n[j];for(auto &x:k)in>>x;Term t{};in>>t.mult;for(auto &v:t.tests)in>>v;
        int d=0;t.masslo=t.masshi=1;for(int j=0;j<6;j++)for(int a=0;a<n[j];a++){
            t.coord[d]=j;t.sign[d++]=a<k[j];t.masslo*=low[j];t.masshi*=high[j];
        }if(argc==7){auto v=bands.at(n);t.masslo=max(t.masslo,Wide(v.first));t.masshi=min(t.masshi,Wide(v.second));}
        if(d!=5)throw runtime_error("wrong degree");terms.push_back(t);
    }
    if(terms.size()!=224)throw runtime_error("unexpected rooted term count");init();
    array<int,6> p{0,1,2,3,4,5};do{start(p);}while(next_permutation(p.begin(),p.end()));
    if(roots!=72)return 1;
    cout<<"{\"s_ppm\":"<<sppm<<",\"e_ppm\":"<<eps<<",\"d_ppm\":"<<delta<<",\"chambers\":"<<roots<<",\"unresolved\":"<<failures<<",\"nodes\":"<<nodes<<",\"depth\":"<<maxdepth<<"}\n";
    return failures?2:0;
}
