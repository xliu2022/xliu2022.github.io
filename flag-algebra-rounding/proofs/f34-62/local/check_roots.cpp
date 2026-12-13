// Verify all six-dimensional root profiles. Fixed-point bounds always round outward.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
using Z=int64_t;using W=__int128;
constexpr Z S=Z(1)<<40;
Z down(Z a,Z b){return W(a)*b/S;}
Z up(Z a,Z b){return (W(a)*b+S-1)/S;}
Z ceilr(int n,int d){return (W(n)*S+d-1)/d;}
Z floorr(int n,int d){return W(n)*S/d;}
Z power(Z x,int n,bool high){Z a=S;while(n--)a=high?up(a,x):down(a,x);return a;}
using Six=array<Z,6>;using Box=array<array<Z,2>,6>;
struct Term{int active=0;array<int,5> type{},j{};Z low,hi;array<int,7> code;};
vector<Term> terms;vector<array<int,2>> exponents;Six lox,hix;int f;
Z ep,delta,den;thread_local uint64_t nodes=0,closed[3]={};thread_local int depthmax=0;
int tpl(int i,int j){if(i==j)return i<3?-1:f==62;if(i<3&&j<3)return 1;if(i>=3&&j>=3)return 0;return i%3!=j%3;}
bool done(const Box &x){
    // S3 simultaneously permutes the two triples. By symmetry assume q_T0<=q_T1<=q_T2.
    if(x[3][0]>x[4][1]||x[4][0]>x[5][1]){closed[0]++;return true;}
    for(int i=0;i<6;i++){Z upper=0;
        for(int j=0;j<6;j++){int t=tpl(i,j);if(t>=0)upper+=up(hix[j],t==1?S-x[j][0]:x[j][1]);}
        if(upper<delta){closed[1]++;return true;}
    }
    array<array<Z,21>,6> mi{},ma{};
    for(int j=0;j<6;j++)for(int h=0;h<(int)exponents.size();h++){
        auto [n,k]=exponents[h];Z a=x[j][0],b=x[j][1];
        auto low=[&](Z z){return down(power(z,k,false),power(S-z,n-k,false));};
        auto high=[&](Z z){return up(power(z,k,true),power(S-z,n-k,true));};
        mi[j][h]=min(low(a),low(b));
        if(n*a<=k*S&&k*S<=n*b)ma[j][h]=up(power(ceilr(k,n),k,true),power(ceilr(n-k,n),n-k,true));
        else ma[j][h]=max(high(a),high(b));
    }
    array<Z,7> acc{};
    for(const auto &v:terms){
        Z l=v.low,u=v.hi;
        for(int k=0;k<v.active;k++){l=down(l,mi[v.j[k]][v.type[k]]);u=up(u,ma[v.j[k]][v.type[k]]);}
        if(v.code[0])acc[0]+=u;
        for(int t=1;t<7;t++){if(v.code[t]>0)acc[t]+=l;else if(v.code[t]<0)acc[t]-=u;}
    }
    if(acc[0]+20*ep<den||*max_element(acc.begin()+1,acc.end())>40*ep){closed[2]++;return true;}
    return false;
}
void visit(Box box,int depth,vector<Box>* frontier=nullptr){
    if(frontier&&depth==12){frontier->push_back(box);return;}
    nodes++;depthmax=max(depthmax,depth);
    if(done(box))return;
    if(depth>=78){cerr<<"unresolved, case "<<f<<" depth "<<depth<<": ";for(auto b:box)cerr<<double(b[0])/S<<","<<double(b[1])/S<<" ";cerr<<"\n";exit(2);}
    int best=0;Z w=0;for(int j=0;j<6;j++){Z span=(box[j][1]-box[j][0])*(j>=3?15:10);if(span>w){best=j;w=span;}}
    Z l=box[best][0],h=box[best][1],m=(l+h)/2;box[best][1]=m;visit(box,depth+1,frontier);box[best]={m,h};visit(box,depth+1,frontier);
}
int main(int argc,char**argv){
    if(argc!=6)return 1;f=atoi(argv[1]);int eppm=atoi(argv[2]),mppm=atoi(argv[3]),dppm=atoi(argv[4]);
    ep=ceilr(eppm,1000000);delta=floorr(dppm,1000000);den=floorr(65031104,1000000000);
    for(int j=0;j<6;j++){lox[j]=floorr(j<3?1:2,9)-ceilr(mppm,1000000);hix[j]=ceilr(j<3?1:2,9)+ceilr(mppm,1000000);}
    for(int n=1;n<=5;n++)for(int k=0;k<=n;k++)exponents.push_back({n,k});
    ifstream in(argv[5]);array<int,6> n,k;
    while(in>>n[0]){for(int j=1;j<6;j++)in>>n[j];for(int &a:k)in>>a;int m;in>>m;Term v{};for(auto &s:v.code)in>>s;
        v.low=v.hi=S;for(int j=0;j<6;j++)if(n[j]){
            v.low=down(v.low,power(lox[j],n[j],false));v.hi=up(v.hi,power(hix[j],n[j],true));
            v.j[v.active]=j;v.type[v.active++]=find(exponents.begin(),exponents.end(),array<int,2>{n[j],k[j]})-exponents.begin();
        }v.low*=m;v.hi*=m;terms.push_back(v);
    }
    if(terms.size()!=(f==34?669:660))return 1;
    Box box{};for(auto &b:box)b={0,S};
    vector<Box> frontier;visit(box,0,&frontier);
    uint64_t total=nodes,c0=closed[0],c1=closed[1],c2=closed[2];int depth=depthmax;
    #pragma omp parallel reduction(+:total,c0,c1,c2) reduction(max:depth)
    {
        nodes=0;closed[0]=closed[1]=closed[2]=0;depthmax=0;
        #pragma omp for schedule(dynamic,1)
        for(size_t j=0;j<frontier.size();j++)visit(frontier[j],12);
        total+=nodes;c0+=closed[0];c1+=closed[1];c2+=closed[2];depth=std::max(depth,depthmax);
    }
    nodes=total;closed[0]=c0;closed[1]=c1;closed[2]=c2;depthmax=depth;
    cout<<"{\"case\":"<<f<<",\"error_ppm\":"<<eppm<<",\"mass_radius_ppm\":"<<mppm<<",\"degree_ppm\":"<<dppm<<",\"nodes\":"<<nodes<<",\"max_depth\":"<<depthmax<<",\"closures\":["<<closed[0]<<","<<closed[1]<<","<<closed[2]<<"]}\n";
}
