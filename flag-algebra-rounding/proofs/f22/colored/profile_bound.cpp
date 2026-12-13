// Outward-rounded dyadic verification for the four-color one-root inequalities.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
using I=std::int64_t;
using Wide=__int128;
constexpr I S=I(1)<<40;
using Four=std::array<I,4>;
using Box=std::array<std::array<I,2>,7>;
struct Term{std::array<int,4> n,k;int mult;};
std::vector<Term> terms;
I down(I x,I y){return I(Wide(x)*y/S);} // products are nonnegative
I up(I x,I y){return I((Wide(x)*y+S-1)/S);}
I rat(int a,int b){return I(Wide(a)*S/b);}
I ratu(int a,int b){return I((Wide(a)*S+b-1)/b);}
I powlo(I x,int k){I v=S;while(k--)v=down(v,x);return v;}
I powhi(I x,int k){I v=S;while(k--)v=up(v,x);return v;}
I shape(I x,int k,int n){return up(powhi(x,k),powhi(S-x,n-k));}
I shapemax(I x,I y,int k,int n){
    if(!n)return S;
    I bound=std::max(shape(x,k,n),shape(y,k,n));
    if(n*x<=S*k&&S*k<=n*y)bound=std::max(bound,up(powhi(ratu(k,n),k),powhi(ratu(n-k,n),n-k)));
    return bound;
}
I top(const Four&w,int i){
    const int powers[4]={2,1,1,2};I val=S;
    for(int j=0;j<4;j++)val=down(val,powlo(w[j],powers[j]-(j==i)));
    return ((i==0||i==3)?60:30)*val;
}
I rho,delta,density,elo;
std::uint64_t nodes=0,good[4]={},unresolved=0;int maxdepth=0;
bool exclude(const Box &box){
    Four a{},b{},q{},Q{};
    for(int j=0;j<3;j++){a[j]=box[j][0];b[j]=box[j][1];}
    a[3]=std::max(rat(32,100),S-b[0]-b[1]-b[2]);b[3]=std::min(ratu(35,100),S-a[0]-a[1]-a[2]);
    if(a[3]>b[3]){good[0]++;return true;}
    I e=rho;
    for(int j=0;j<4;j++){
        I rl=rat((j==0||j==3)?2:1,6),ru=ratu((j==0||j==3)?2:1,6);
        I d=std::max({I(0),rl-b[j],a[j]-ru});e-=down(d,d);
        q[j]=box[3+j][0];Q[j]=box[3+j][1];
    }
    if(e<0){good[0]++;return true;}
    for(int i=0;i<4;i++){
        I d=0;for(int j=0;j<4;j++)if(i!=j||i==0||i==3)
            d+=up(b[j],std::abs(i-j)==1?S-q[j]:Q[j]);
        if(d<delta){good[1]++;return true;}
    }
    I internal=elo-2*(up(b[0],b[1])+up(b[1],b[2])+up(b[2],b[3]))-2*e;
    for(int j:{1,2})internal-=up(up(b[j],b[j]),S-down(S-Q[j],S-Q[j]));
    I aA=down(a[0],q[0]),dD=down(a[3],q[3]);
    I correction=30*down(down(down(aA,dD),std::min(aA,dD)),std::max(I(0),internal));
    I total=0;Four own{};
    I vals[4][6][6]={};
    for(int j=0;j<4;j++)for(int n=0;n<=5;n++)for(int k=0;k<=n;k++)
        vals[j][n][k]=up(powhi(b[j],n),shapemax(q[j],Q[j],k,n));
    for(const auto&term:terms){
        I v=S;int ownpart=-1;
        for(int j=0;j<4;j++){v=up(v,vals[j][term.n[j]][term.k[j]]);if(term.n[j]==5)ownpart=j;}
        v*=term.mult;total+=v;if(ownpart>=0)own[ownpart]+=v;
    }
    // own stores upper summands from precisely the same calculation, so the subtraction
    // removes those summands identically from the upper bound.
    if(total-correction+20*e<density){good[2]++;return true;}
    for(int i=0;i<4;i++)
        if(top(a,i)+correction-total+((i==1||i==2)?own[i]:0)>40*e){good[3]++;return true;}
    return false;
}
void visit(Box box,int depth){
    nodes++;maxdepth=std::max(maxdepth,depth);if(exclude(box))return;
    int best=-1;I length=0;
    for(int j=0;j<7;j++){
        I len=(box[j][1]-box[j][0])*(j<3?10:1);
        if(len>length){length=len;best=j;}
    }
    if(depth>100||length<2){if(!unresolved){std::cerr<<"unresolved";for(auto x:box)std::cerr<<" "<<double(x[0])/S;std::cerr<<"\n";}unresolved++;if(unresolved>4)std::exit(2);return;}
    I lo=box[best][0],hi=box[best][1],mid=(hi+lo)/2;
    box[best][1]=mid;visit(box,depth+1);box[best]={mid,hi};visit(box,depth+1);
}
int main(int argc,char**argv){
    if(argc!=5)return 1;
    std::ifstream f(argv[1]);Term v;
    while(f>>v.mult){for(int&n:v.n)f>>n;for(int&k:v.k)f>>k;terms.push_back(v);}
    if(terms.size()!=14)return 1;
    rho=ratu(1,std::atoi(argv[2]));delta=rat(std::atoi(argv[3]),1000);elo=rat(std::atoi(argv[4]),1000);
    density=rat(61731,1000000); // strictly below the actual lower threshold
    Box box{};for(int j=0;j<3;j++)box[j]={rat(j==0?32:15,100),ratu(j==0?35:18,100)};
    for(int j=3;j<7;j++)box[j]={0,S};
    visit(box,0);std::cout<<"{\"nodes\":"<<nodes<<",\"depth\":"<<maxdepth<<",\"unresolved\":"<<unresolved<<",\"closures\":["<<good[0]<<","<<good[1]<<","<<good[2]<<","<<good[3]<<"]}\n";return unresolved?2:0;
}
