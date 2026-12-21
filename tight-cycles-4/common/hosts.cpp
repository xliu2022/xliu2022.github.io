// Generate the four seven-vertex catalogues used by the verifiers.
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
using Graph=uint64_t;
constexpr int N=1<<15;
int id[128],edge[35],count4;
int bits(int x) {return int(bitset<16>(x).count());}
int one(int i) {return 1<<i;}
void require(bool cond) {if(!cond)throw runtime_error("screening check failed");}
constexpr const char* names[]={"C6","C7","C7minus","C9minus","C11minus"};
constexpr int wanted=31;
vector<Graph> copies7;
using Set=bitset<343>;
Set tail[343];
int tab[7][5][128];
void prepare() {
    for(int i=0;i<128;i++)if(bits(i)==4){edge[count4]=i;id[i]=count4++;}
    require(count4==35);
    for(int i=0;i<7;i++){
        int k=0;
        for(int j=0;j<35;j++)if(!(edge[j]&one(i))) {
            for(int c=0;c<128;c++)if(c&one(j%7))tab[i][j/7][c]|=one(k);
            k++;
        }
        require(k==15);
    }
    for(int y=0;y<343;y++)for(int x=0;x<343;x++)if(y%49==x/7)tail[y].set(x);
    // Cyclic distance between any two positions in C7 is at most three,
    // so any homomorphism of C7 into a simple 4-graph is injective.
    array<int,7> p{0,1,2,3,4,5,6};
    do {
        if(p[1]>p[6])continue;
        Graph g=0;
        for(int t=0;t<7;t++) {
            int e=0;
            for(int j=0;j<4;j++)e|=one(p[(t+j)%7]);
            g|=Graph(1)<<id[e];
        }
        copies7.push_back(g);
    }while(next_permutation(p.begin()+1,p.end()));
    require(copies7.size()==360);
}
int restrict6(Graph g,int i){
    int h=0;
    for(int j=0;j<5;j++){h|=tab[i][j][g&127];g>>=7;}
    return h;
}
// For a cycle of length l with its last edge deleted, after
// l-1 transitions the last two symbols must agree with the first two.
int walks(Graph g,int n,int needed) {
    int found=0;
    if(n==7 && (needed&2))for(Graph c:copies7)if((g&c)==c){found|=2;break;}
    needed&=~2;
    // C6 also has all pairs covered. Its test on the six-vertex deletions
    // is therefore conclusive for every seven-vertex host.
    if(n==7)needed&=~1;
    if(!needed)return found;
    Set a[343],b[343];
    int from[343][4],degree[343]={},active[343],cnt=0;
    for(int j=0;j<count4;j++)if((g>>j)&1) {
        array<int,4> e{}; int k=0;
        for(int v=0;v<n;v++)if(edge[j]&one(v))e[k++]=v;
        require(k==4);
        do {
            int x=e[0]*49+e[1]*7+e[2], y=e[1]*49+e[2]*7+e[3];
            if(!degree[y]) {active[cnt++]=y;a[y].set(y);}
            require(degree[y]<4);from[y][degree[y]++]=x;
        }while(next_permutation(e.begin(),e.end()));
    }
    Set *prev=a,*cur=b;
    for(int l=1;l<=10;l++) {
        for(int j=0;j<cnt;j++) {
            int y=active[j];cur[y]=prev[from[y][0]];
            for(int k=1;k<degree[y];k++)cur[y]|=prev[from[y][k]];
            if(l==6 && cur[y].test(y))found|=1;
            if((l==6||l==8||l==10)&&(cur[y]&tail[y]).any())found|=one(l/2-1);
        }
        if((found&needed)==needed)break;
        swap(prev,cur);
    }
    return found;
}
int rep[N],possible[N];
// Permutations of the six old vertices. For each six-graph store every
// permutation taking it to its least representative, for optional deduplication.
using P6=array<int,6>;
vector<P6> to_min[N];
vector<int> representatives() {
    vector<int> ans;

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

            rep[a]=g; possible[a]=mask;
            P6 inv{}; for(int v=0;v<6;v++)inv[p[v]]=v;
            to_min[a].push_back(inv);
        }while(next_permutation(p.begin(),p.end()));
    }
    require(ans.size()==156);
    return ans;
}
// Among the orderings attaining the least six-vertex deletion, take the least
// new link. Every orbit has such an ordering.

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
int main() {
    prepare();
    auto reps=representatives();
    int fin[5]={},all=0,both=0;
    ofstream c6("cycle-6/hosts.csv"), c7("cycle-7/hosts.csv");
    ofstream d7("minus-7/hosts.csv"), dl("minus-long/hosts.csv");
    c6<<"mask,ok\n";
    c7<<"mask,ok\n";
    d7<<"mask,allowed_7_minus,allowed_11_minus\n";
    dl<<"mask,allowed_9_minus,allowed_11_minus\n";
    for(int r:reps) {
        for(int link=0;link<(1<<20);link++) {
            Graph g=Graph(r)|(Graph(link)<<15);
            int mask=possible[r],d[7];d[6]=r;
            for(int i=0;i<6;i++) {
                int u=d[i]=restrict6(g,i);
                if(rep[u]<r){mask=0;break;}
                mask&=possible[u];
            }
            if(!mask||!minimal_link(g,r,d))continue;
            all++;
            mask&=~walks(g,7,mask);
            for(int i=0;i<5;i++)if(mask&one(i))fin[i]++;
            if(mask&1)c6<<g<<",1\n";
            if(mask&2)c7<<g<<",1\n";
            if(mask&4)d7<<g<<",1,"<<((mask>>4)&1)<<"\n";
            if(mask&24)dl<<g<<","<<((mask>>3)&1)<<","<<((mask>>4)&1)<<"\n";
            both+=((mask&24)==24);
        }
    }
    for(auto f:{&c6,&c7,&d7,&dl}) { f->close(); require(f->good()); }
    cout<<"Seven-vertex classes: "<<all<<endl;
    require(all==7013320 && both==7884);
    const int counts[]={1175070,3117369,100349,11295,8428};
    for(int i=0;i<5;i++) {
        cout<<names[i]<<" "<<fin[i]<<endl;
        require(fin[i]==counts[i]);
    }
}
