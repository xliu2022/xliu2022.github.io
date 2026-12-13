// Polarize the homogeneous degree-six recursion gap on every coordinate-order simplex.
// All arithmetic in sign tests is integral. Position j denotes the first j base vertices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using Order=array<int,10>; using Six=array<int,6>;using Z=int64_t;
struct Mon{Six k; int ways; int plain; vector<array<int,2>> neighbours;};
vector<Mon> mons;map<Six,int> ids;
int fact[]={1,1,2,6,24,120,720};
constexpr Order base_labels{3,5,9,17,6,10,18,12,20,24};
vector<Order> orders(){
    vector<Order> group;
    array<int,5> p{0,1,2,3,4};do{
        Order g{};for(int j=0;j<10;j++){int m=0;for(int i=0;i<5;i++)if(base_labels[j]&(1<<i))m|=1<<p[i];
            g[j]=find(base_labels.begin(),base_labels.end(),m)-base_labels.begin();}group.push_back(g);
    }while(next_permutation(p.begin(),p.end()));
    vector<Order> out;Order o{};
    auto visit=[&](auto&& self,int at,int used,const vector<Order>&stabilizer)->void{
        if(at==10){out.push_back(o);return;}
        for(int j=0;j<10;j++)if(!(used>>j&1)){
            bool good=true;for(auto&g:stabilizer)if(g[j]<j){good=false;break;}if(!good)continue;
            vector<Order> next;for(auto&g:stabilizer)if(g[j]==j)next.push_back(g);
            o[at]=j;self(self,at+1,used|(1<<j),next);
        }
    };visit(visit,0,0,group);if(out.size()!=30240)throw runtime_error("symmetry");return out;
}
void monomials(){
    Six s{};auto visit=[&](auto&& self,int a,int lo)->void{
        if(a==6){int prod=1,hist[11]={},ways=720;for(int k:s){prod*=k;hist[k]++;}
            for(int v:hist)ways/=fact[v];ids[s]=mons.size();mons.push_back({s,ways,480*(prod-s[0]),{}});return;}
        for(int i=lo;i<=10;i++){s[a]=i;self(self,a+1,i);}
    };visit(visit,0,1);
    for(auto&m:mons)for(int i=0;i<6;i++)if(!i||m.k[i]!=m.k[i-1])for(int j=i+1;j<6;j++)if(m.k[j]!=m.k[j-1]){
        Six a=m.k,b=m.k;a[i]=a[j];b[j]=b[i];sort(a.begin(),a.end());sort(b.begin(),b.end());
        m.neighbours.push_back({ids.at(a),ids.at(b)});
    }
}
int main(int argc,char**argv){
    if(argc!=2)return 1;ifstream in(argv[1]);vector<Six> sets;Six set;while(in>>set[0]){for(int j=1;j<6;j++)in>>set[j];sets.push_back(set);}
    if(sets.size()!=60)throw runtime_error("template copies");
    monomials();auto order=orders();Z neg=0,unresolved=0,badch=0,zeros=0,worst=0;
    Z minray=INT64_MAX,unaryzeros=0,symmetriczeros=0;
    #pragma omp parallel for schedule(dynamic,32) reduction(+:neg,unresolved,badch,zeros,unaryzeros,symmetriczeros) reduction(min:worst,minray)
    for(size_t h=0;h<order.size();h++){
        // cum[k][l][s] counts remaining choices at selection l in nested prefixes.
        int cum[11][6][64]={},pos[10];
        for(int i=0;i<10;i++)pos[order[h][i]]=i+1;
        for(int k=1;k<=10;k++)for(int j=0;j<60;j++){int n=0;for(int v:sets[j])n+=pos[v]<=k;
            for(int l=0;l<6;l++)cum[k][l][j]=max(0,n-l);}
        vector<Z> coefficients(mons.size());vector<int> debts;
        for(int m=0;m<(int)mons.size();m++){
            auto k=mons[m].k;int sum=0;
            for(int j=0;j<60;j++)sum+=cum[k[0]][0][j]*cum[k[1]][1][j]*cum[k[2]][2][j]*cum[k[3]][3][j]*cum[k[4]][4][j]*cum[k[5]][5][j];
            Z v=Z(mons[m].plain-11111*sum)*mons[m].ways;
            coefficients[m]=v;if(v<0)debts.push_back(m);worst=min(worst,v);
        }
        neg+=debts.size();vector<int> left;
        for(int m:debts){
            Z need=-coefficients[m];bool ok=false;
            for(auto [a,b]:mons[m].neighbours){
                //  A*y^2+B*z^2 >= (-c)*y*z  when 4AB >= c^2.
                Z A=coefficients[a],B=coefficients[b];if(A<=0||B<=0)continue;
                Z u=min(A,(need+1)/2),v=(need*need+4*u-1)/(4*u);
                if(v>B){v=B;u=(need*need+4*v-1)/(4*v);}
                if(u>A||v>B)continue;
                coefficients[a]-=u;coefficients[b]-=v;coefficients[m]=0;ok=true;break;
            }
            if(!ok)left.push_back(m);
        }
        if(!left.empty()){badch++;unresolved+=left.size();}
        for(int i=1;i<=10;i++){Six k;k.fill(i);Z v=coefficients[ids.at(k)];
            if(i>1&&i<10)minray=min(minray,v);
            if(i==1&&v==0)unaryzeros++;if(i==10&&v==0)symmetriczeros++;}
        Six kmix={1,1,1,10,10,10};if(coefficients[ids.at(kmix)]<=0)zeros++;
    }
    cout<<"{\"chambers\": "<<order.size()<<", \"monomials_each\": "<<mons.size()
        <<", \"initial_negatives\": "<<neg<<", \"worst_initial\": "<<worst
        <<", \"unresolved\": "<<unresolved<<", \"unresolved_chambers\": "<<badch
        <<", \"smallest_interior_ray\": "<<minray<<", \"missing_mixed_ray\": "<<zeros
        <<", \"zero_unary\": "<<unaryzeros<<", \"zero_balanced\": "<<symmetriczeros<<"}\n";
    return unresolved||minray<=0||zeros||unaryzeros!=30240||symmetriczeros!=30240;
}
