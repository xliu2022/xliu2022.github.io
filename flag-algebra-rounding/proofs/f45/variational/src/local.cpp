// Counts for a fixed cross pair, with all possible edge values within repeated colours.
// Integral charging weights cover each possible loss in the F45 pair comparison.
#include "deck.hpp"
#include <map>
#include <numeric>
#include <tuple>
#include <iomanip>
using namespace std;
using I=long long;
constexpr int K=360360;
struct Profile{int low;array<int,15> cost{};};
static int countbits(int n){return __builtin_popcount(unsigned(n));}
int main(int argc,char**argv){
    require(argc==3||argc==4,"base, catalog");ifstream b(argv[1]),f(argv[2],ios::binary);
    int n;b>>n;require(n==27,"base order");vector<string> B(n);for(auto &s:B)b>>s;
    vector<uint8_t> F(32768),det(32768);f.read((char*)F.data(),F.size());f.read((char*)det.data(),det.size());require(bool(f),"lookup");
    for(auto j:{7,6}){
        ofstream poly; if(argc==4)poly.open(string(argv[3])+(j==7?"-missing.tsv":"-extra.tsv"));
        int edge=B[0][j]-'0';vector<int> lose;
        for(int m=0;m<32768;m++)if((m&1)==edge&&F[m^1])lose.push_back(m);
        map<pair<int,int>,Profile> memo;
        array<I,3> diff{};array<I,2> patterns{};
        array<array<I,27>,2> alpha{};array<array<I,27>,27> beta{};
        array<array<I,27>,2> wi{};array<array<array<I,27>,27>,2> wpair{};
        int multi[5]={1,1,2,6,24};array<int,6> a{0,j,0,0,0,0};
        for(a[2]=0;a[2]<27;a[2]++)for(a[3]=a[2];a[3]<27;a[3]++)for(a[4]=a[3];a[4]<27;a[4]++)for(a[5]=a[4];a[5]<27;a[5]++){
            int base=0,free=0,rep=24;array<int,27> freq{};
            for(int u=2;u<6;u++)freq[a[u]]++;
            for(int c:freq)rep/=multi[c];
            for(int v=1;v<6;v++)for(int u=0;u<v;u++){auto bit=1<<pos(u,v);if(a[u]==a[v])free|=bit;else if(B[a[u]][a[v]]=='1')base|=bit;}
            if(free==0){require(!det[base],"detector in base");int k=det[base^1]-1;if(k>=0){++patterns[k];for(int u=2;u<6;u++){
                ++wi[k][a[u]];for(int v=u+1;v<6;v++)++wpair[k][a[u]][a[v]];}}}
            auto key=make_pair(base,free);auto it=memo.find(key);
            if(it==memo.end()){
                Profile p;p.low=1;
                for(int l=free;;l=(l-1)&free){int v=base|l;p.low=min(p.low,int(F[v])-int(F[v^1]));if(l==0)break;}
                int fixed=32766^free;
                if(p.low==1)for(int z=1;z<15;z++)if(fixed>>z&1)p.cost[z]=K;
                if(p.low>=0)for(int m:lose){
                    int faults=(m^base)&fixed,d=countbits(faults);require(d>0,"loss has a fault");
                    int val=(p.low+1)*K/d;require(val*d==(p.low+1)*K,"integer costs");
                    for(int mask=faults;mask;mask&=mask-1){int z=__builtin_ctz(unsigned(mask));p.cost[z]=max(p.cost[z],val);}
                }
                // Certify coverage of all negative payoff masks; masks with zero payoff need only
                // be checked when low=1, where each fixed discrepancy costs at least one.
                if(p.low>=0)for(int m:lose){int faults=(m^base)&fixed,cover=0;
                    for(;faults;faults&=faults-1)cover+=p.cost[__builtin_ctz(unsigned(faults))];
                    require(cover>=(p.low+1)*K,"uncovered loss");}
                it=memo.emplace(key,p).first;
            }
            const auto &p=it->second;if(poly.is_open() && p.low)poly<<a[2]<<' '<<a[3]<<' '<<a[4]<<' '<<a[5]<<' '<<rep*p.low<<'\n';diff[p.low+1]+=rep;
            for(int u=2;u<6;u++){
                for(int v=0;v<2;v++)alpha[v][a[u]]+=I(rep)*p.cost[pos(u,v)];
                for(int v=u+1;v<6;v++)beta[a[u]][a[v]]+=I(rep)*p.cost[pos(u,v)];
            }
        }
        require(accumulate(diff.begin(),diff.end(),0LL)==27*27*27*27,"colour coverage");
        cout<<"type "<<(edge?"missing":"extra")<<"\n"<<"payoff "<<diff[0]<<' '<<diff[1]<<' '<<diff[2]<<"\n";
        for(int z=0;z<2;z++){cout<<"endpoint "<<z;for(auto c:alpha[z])cout<<' '<<c;cout<<'\n';}
        cout<<"satellites";for(int h=0;h<27;h++)for(int k=h+1;k<27;k++)cout<<' '<<beta[h][k];cout<<'\n';
        cout<<"witnesses "<<patterns[0]<<' '<<patterns[1]<<"\n";
        for(int z=0;z<2;z++){cout<<"witness-end "<<z;for(auto c:wi[z])cout<<' '<<c;cout<<'\n';
            cout<<"witness-couple "<<z;for(int h=0;h<27;h++)for(int k=h+1;k<27;k++)cout<<' '<<wpair[z][h][k];cout<<'\n';}
    }
}
