// Integer verifier for the common seven-vertex inequality for C9, C10, C11 and C13.
// Build g++ -O3 -std=c++17 verify.cpp -o verify
// Run   ./verify squares.txt
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Graph = uint64_t;
using Int = int64_t;
constexpr int N=1<<15, full=127;
constexpr int lengths[]={9,10,11,13};
constexpr int wanted=(1<<9)|(1<<10)|(1<<11)|(1<<13);
int id[128],edge[35],count4;
int bits(int x) { return int(bitset<16>(x).count()); }
int one(int i) { return 1<<i; }
bool has(Graph g,int e) {return (g>>id[e])&1;}
void require(bool b) { if(!b)throw runtime_error("check failed"); }

// A five-vertex root is put in standard order, with the s marked points first.
// Links are 10-bit graphs on it, with pairs listed in lexicographic order.
int pairid[5][5],standard[32][1024];
Int L,A,B,K[6][1024][1024];
using Perm=array<int,5>;
vector<Perm> group[6];
int apply_perm(int f, Perm p) {
    int w=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)
        if(f&one(pairid[i][j]))w|=one(pairid[p[i]][p[j]]);
    return w;
}
void prepare() {
    for(int e=0;e<128;e++)if(bits(e)==4) {id[e]=count4;edge[count4++]=e;}
    require(count4==35 && edge[14]<64 && edge[15]>=64);
    int k=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)pairid[i][j]=pairid[j][i]=k++;
    for(int s=0;s<=5;s++) {
        Perm p{0,1,2,3,4};
        do {
            bool ok=true;
            for(int i=0;i<5;i++)if((i<s)!=(p[i]<s))ok=false;
            if(ok)group[s].push_back(p);
        }while(next_permutation(p.begin(),p.end()));
    }
    for(int t=0;t<32;t++) {
        Perm p{};int pos=0;
        for(int d:{1,0})for(int j=0;j<5;j++)if(((t>>j)&1)==d)p[j]=pos++;
        for(int x=0;x<1024;x++)standard[t][x]=apply_perm(x,p);
    }
}
void special(int s,int f,Int coeff) {
    require(coeff>=0);
    for(auto p:group[s]) {
        int x=apply_perm(f,p),y=1023^x;
        K[s][x][x]=K[s][y][y]=coeff;
        K[s][x][y]=K[s][y][x]=-coeff;
    }
}
void read_certificate(const char* path) {
    ifstream in(path); int rows;
    require(bool(in>>L>>A>>B>>rows));
    require(L==360 && A==69 && B==114 && A>=0 && A<=L && B>=0 && B<=L && rows==33);
    special(1,7,36*L-54*A);
    special(3,535,36*L-18*A-36*B);
    for(int j=0;j<rows;j++) {
        int s,k;Int mult;
        require(bool(in>>s>>mult>>k));
        require(s>=0 && s<=5 && k>0 && k<=1024 && mult>0 && mult<=3270);
        vector<pair<int,Int>> f;
        bitset<1024> used;
        while(k--) {
            int i;Int c;
            require(bool(in>>i>>c));
            require(i>=0 && i<1024 && !used[i] && c>=-5 && c<=5);
            used.set(i);
            f.emplace_back(i,c);
        }
        for(auto p:group[s]) {
            auto v=f;
            for(auto& a:v)a.first=apply_perm(a.first,p);
            for(auto [i,c]:v)for(auto [h,d]:v)K[s][i][h]+=mult*c*d;
        }
    }
    string extra; require(!(in>>extra));
    cout<<"L="<<L<<" A="<<A<<" B="<<B<<" squares="<<rows<<"\n";
}

Int score6[N];
int rep[N],possible[N],odd6[N];
Int weight6(int g) {
    int nbr[6]={}, m=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(has(g,63^one(i)^one(j))) {
        nbr[i]|=one(j);nbr[j]|=one(i);m++;
    }
    int D=m*(m-1)/2;
    for(int a:nbr)D-=bits(a)*(bits(a)-1)/2;
    Int val=L*6*(2*D-3*m);
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++) {
        int S=63^one(i)^one(j), X=nbr[i]&S, Y=nbr[j]&S;
        if(!(nbr[i]&one(j))) {
            for(int r=0;r<6;r++)if(S&one(r)) {
                auto z=[&](int W){return (W==one(r))-(W==(S^one(r)));};
                val+=18*A*z(X)*z(Y);
            }
        } else if(bits(X)==2 && bits(Y)==2)val+=18*B*((X==Y)-(X==(S^Y)));
    }
    return val;
}

// Sum the five-root terms. For the stability check, collect the 5-sets
// inducing an odd number of edges by the complementary pair of vertices.
Int weight5(Graph g, int& common, int& odd) {
    Int val=0;common=127;odd=0;
    for(int x=0;x<7;x++)for(int y=x+1;y<7;y++) {
        int S=full^one(x)^one(y), t=0, u=0, v=0, k=0;
        int p[5];
        for(int j=0;j<7;j++)if(S&one(j))p[k++]=j;
        for(int i=0;i<5;i++) {
            if(has(g,S^one(p[i])))t|=one(i);
            for(int j=i+1;j<5;j++) {
                int triple=S^one(p[i])^one(p[j]);
                if(has(g,triple|one(x)))u|=one(pairid[i][j]);
                if(has(g,triple|one(y)))v|=one(pairid[i][j]);
            }
        }
        if(bits(t)%2){common&=S;odd++;}
        val+=K[bits(t)][standard[t][u]][standard[t][v]];
    }
    return val;
}
// Bit L in the result means that a length-L closed walk exists. For each
// triple, propagate the entire set of possible starting triples at once.
int walks(Graph g,int n,int needed) {
    using Set=bitset<343>;
    Set a[343],b[343];
    int from[343][4],degree[343]={},active[343],cnt=0;
    for(int j=0;j<count4;j++)if((g>>j)&1) {
        array<int,4> e{}; int k=0;
        for(int v=0;v<n;v++)if(edge[j]&one(v))e[k++]=v;
        require(k==4);
        do {
            int x=e[0]*49+e[1]*7+e[2], y=e[1]*49+e[2]*7+e[3];
            if(!degree[y]) { active[cnt++]=y; a[y].set(y); }
            require(degree[y]<4); from[y][degree[y]++]=x;
        }while(next_permutation(e.begin(),e.end()));
    }
    int found=0;
    Set *prev=a,*cur=b;
    for(int l=1;l<=13;l++) {
        for(int j=0;j<cnt;j++) {
            int y=active[j];cur[y]=prev[from[y][0]];
            for(int k=1;k<degree[y];k++)cur[y]|=prev[from[y][k]];
            if(cur[y].test(y))found|=one(l);
        }
        if((found&needed)==needed || (needed>>(l+1))==0)break;
        swap(prev,cur);
    }
    return found;
}
// Permutations of the six old vertices. For each six-graph store every
// permutation taking it to its least representative, for optional deduplication.
using P6=array<int,6>;
vector<P6> to_min[N];
vector<int> representatives() {
    vector<int> ans;
    for(int g=0;g<N;g++)score6[g]=weight6(g);
    for(int g=0;g<N;g++)if(to_min[g].empty()) {
        ans.push_back(g);
        int mask=wanted&~walks(g,6,wanted);
        P6 p{0,1,2,3,4,5};
        do {
            int a=0;
            for(int j=0;j<15;j++)if(g&one(j)) {
                int e=0; for(int v=0;v<6;v++)if(edge[j]&one(v))e|=one(p[v]);
                a|=one(id[e]);
            }
            require(score6[a]==score6[g]);
            rep[a]=g; possible[a]=mask;
            P6 inv{}; for(int v=0;v<6;v++)inv[p[v]]=v;
            to_min[a].push_back(inv);
        }while(next_permutation(p.begin(),p.end()));
    }
    require(ans.size()==156);
    for(int g=0;g<N;g++)for(int lab=0;lab<32;lab++) {
        bool good=true;
        for(int j=0;j<15;j++)if(((g>>j)&1)!=(bits(lab&edge[j])%2))good=false;
        if(good)odd6[g]=1;
    }
    return ans;
}

// Restrict to the six vertices other than i, keeping the inherited order.
// A vertex deletion preserves the relative order of four-set masks.
int restrict6(Graph g,int i) {
    int out=0,k=0;
    for(int j=0;j<35;j++)if(!(edge[j]&one(i))) {
        if((g>>j)&1)out|=one(k);
        k++;
    }
    return out;
}
// Among the orderings attaining the least six-vertex deletion, take the least
// new link. Every orbit has such an ordering. The --all option skips both
// comparisons and checks all extensions of all admissible six-vertex seeds.
bool minimal_link(Graph g,int r,const int *d) {
    for(int i=0;i<7;i++)if(rep[d[i]]==r) {
        for(const P6 &q:to_min[d[i]]) {
            Graph z=0;
            for(int j=0;j<35;j++)if(((g>>j)&1) && (edge[j]&one(i))) {
                int m=one(6);
                for(int v=0;v<7;v++)if(v!=i && (edge[j]&one(v)))m|=one(q[v-(v>i)]);
                z|=Graph(1)<<id[m];
            }
            if((z|Graph(r))<g)return false;
        }
    }
    return true;
}
int main(int argc,char **argv) {
    prepare();
    read_certificate(argc>=2?argv[1]:"squares.txt");
    bool all=(argc>2 && string(argv[2])=="--all");
    auto reps=representatives();
    int six[14]={}, initial[14]={}, check[14]={}, normal[14]={}, special_count[14]={};
    int unique=0,total=0,nonneg=0;
    Int largest_negative=-1000000000000000000LL;
    for(int r:reps) {
        for(int l:lengths)if(possible[r]&one(l))six[l]++;
        if(!possible[r])continue;
        for(int link=0;link<(1<<20);link++) {
            Graph g=Graph(r)|(Graph(link)<<15);
            int mask=possible[r],d[7];d[6]=r;
            for(int i=0;i<6 && mask;i++) {
                int u=d[i]=restrict6(g,i);
                mask&=possible[u];
                if(!all && rep[u]<r)mask=0;
            }
            if(!mask || (!all && !minimal_link(g,r,d)))continue;
            total++;
            for(int l:lengths)if(mask&one(l))initial[l]++;
            int common=0,odd=0;Int R=weight5(g,common,odd);
            bool par=true;
            for(int x:d) { R+=score6[x];par=par&&odd6[x]; }
            if(all && R<0)continue;
            mask&=~walks(g,7,mask);
            if(!mask)continue;
            unique++;
            for(int l:lengths)if(mask&one(l))check[l]++;
            if(R<0) { largest_negative=max(largest_negative,R);continue; }
            nonneg++;
            // If ten odd 5-sets share a pair, they are exactly its full star.
            bool exc=(odd==10 && bits(common)==2);
            if(R!=0 || !(par || exc) || (par && odd!=0)) {
                cerr<<"counterexample "<<g<<" score "<<R<<" lengths mask "<<mask<<"\n";
                return 1;
            }
            for(int l:lengths)if(mask&one(l)) {
                normal[l]+=int(par);special_count[l]+=int(exc);
            }
        }
    }
    // Check the union counts as well as the inequalities on individual hosts.
    if(all) require(total==15003511 && unique==38 && nonneg==38);
    else require(total==488817 && unique==311537 && nonneg==7 && largest_negative==-52);
    if(all)cout<<"Checking all labelled extensions of representative seeds, with repeats. Negative scores skipped before the final walk test.\n";
    else cout<<"One representative per isomorphism class.\n";
    cout<<"L  allowed6  after_6_filter  checked7  parity_equal  star_equal\n";
    for(int l:lengths) cout<<l<<" "<<six[l]<<" "<<initial[l]<<" "<<check[l]<<" "<<normal[l]<<" "<<special_count[l]<<"\n";
    cout<<"Union counts: "<<total<<" "<<unique<<" "<<nonneg<<"\n";
    if(!all)cout<<"Largest negative score: "<<largest_negative<<"\n";
    cout<<"PASS. The common score is nonpositive and all its zeros have the stated form.\n";
}
