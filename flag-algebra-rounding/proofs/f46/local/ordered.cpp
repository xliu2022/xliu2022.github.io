// Second enumeration of local error costs. All free labels are ordered.
// Unspecified edges are filled by trying all assignments. No multiset weights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Labels=array<int,6>;
unsigned pos[28]{},flag[6][6]{};
bool target[1<<15];
int wt(unsigned m){return __builtin_popcount(m);}
void setup(){
    int n=0;
    for(int y=1;y<8;y++)for(int x=0;x<y;x++)pos[n++]=(1<<x)+(1<<y);
    n=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)flag[i][j]=flag[j][i]=1<<n++;
    // Two degree-three vertices having a common degree-two neighbor,
    // with a leaf at one and a two-edge path at the other.
    int hits=0;
    for(unsigned m=0;m<(1<<15);m++)if(wt(m)==6){
        int N[6]{};
        for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(m&flag[i][j])N[i]|=1<<j;
        for(int a=0;a<6;a++)if(wt(N[a])==3)for(int b=0;b<6;b++)if(wt(N[b])==3&&(N[b]>>a&1)){
            int c=N[a]&N[b];
            if(wt(c)!=1||wt(N[__builtin_ctz(c)])!=2)continue;
            int d=__builtin_ctz(N[a]&~(c|(1<<b)));
            int e=__builtin_ctz(N[b]&~(c|(1<<a)));
            if(wt(N[d])==1&&wt(N[e])==2)target[m]=true;
        }
        hits+=target[m];
    }
    assert(hits==720);
}
struct Graph{
    unsigned fixed=0,internal=0;
    Graph(const Labels&t){
        for(int i=0;i<6;i++)for(int j=0;j<i;j++){
            if(t[i]==t[j])internal|=flag[i][j];
            else if(pos[t[i]]&pos[t[j]])fixed|=flag[i][j];
        }
    }
    int possible(unsigned changes)const{
        if(changes&internal)return 0;
        for(unsigned k=internal;;k=(k-1)&internal){
            if(target[(fixed^changes)|k])return 1;
            if(!k)return 0;
        }
    }
};
// Equal atom counts for the Venn diagram iff equal under a permutation
// of the 8 symbols. By transitivity the first label can be fixed.
vector<Labels> roots(int n){
    map<array<int,16>,Labels> seen;
    for(int a=0;a<28;a++)for(int b=0;b<28;b++)for(int c=0;c<(n==4?28:1);c++){
        if(n==3&&a==b)continue;
        Labels l{0,a,b,c};array<int,16> atom{};
        for(int x=0;x<8;x++){
            int id=0;
            for(int h=0;h<n;h++)id|=((pos[l[h]]>>x)&1)<<h;
            ++atom[id];
        }
        seen[atom]=l;
    }
    vector<Labels> out;
    for(auto&i:seen)out.push_back(i.second);
    return out;
}
int choose(int n,int k){
    if(k<0||k>n)return 0;
    int r=1;
    for(int h=1;h<=k;h++)r=r*(n-h+1)/h;
    return r;
}
void pairtable(ofstream&out){
    const int N=28*28*28*28;
    for(int b:{1,5}){ // {0,1} with {0,2} or {2,3}
        assert(wt(pos[b]&pos[0])==(b==1));
        vector<int16_t>A(25*N);
        for(int t=0;t<N;t++){
            Labels l{0,b};
            int m=t;
            for(int h=5;h>=2;h--){l[h]=m%28;m/=28;}
            Graph g(l);
            if(!g.internal&&g.possible(0))for(int i=0;i<25;i++)A[i*N+t]=144;
            if(!g.possible(flag[0][1]))continue;
            unsigned mask[2]{};
            for(int i=0;i<2;i++)for(int j=2;j<6;j++)if(l[i]==l[j])mask[i]|=flag[i][j];
            unsigned seen[16];int length=0;
            for(unsigned y=g.internal;;y=(y-1)&g.internal){
                if(target[(g.fixed^flag[0][1])|y]){
                    unsigned w=y&(mask[0]|mask[1]);
                    if(find(seen,seen+length,w)==seen+length){
                        assert(length<16);seen[length++]=w;
                        int count[2][5]{};
                        for(int i=0;i<2;i++)for(int j=0;j<=4;j++)
                            count[i][j]=12/choose(4,j)*choose(4-wt(mask[i]),j-wt(w&mask[i]));
                        for(int i=0;i<5;i++)for(int j=0;j<5;j++)
                            A[(i*5+j)*N+t]-=count[0][i]*count[1][j];
                    }
                }
                if(!y)break;
            }
        }
        assert(*min_element(A.begin(),A.end())>=-144&&*max_element(A.begin(),A.end())<=144);
        out.write((char*)A.data(),A.size()*sizeof(int16_t));
    }
}
void tripletable(ofstream&out){
    auto R=roots(3);assert(R.size()==13);
    int e=flag[1][2],u=flag[0][1],v=flag[0][2];
    for(auto l:R){
        const int N=28*28*28;vector<int16_t>A(6*N);
        for(int i=0;i<N;i++){
            l[3]=i/784;l[4]=(i/28)%28;l[5]=i%28;
            Graph g(l);int y=g.possible(0),a=g.possible(e|u),b=g.possible(e|v),c=g.possible(e|u|v);
            A[i]=3*y;A[N+i]=3*(y+a);A[2*N+i]=3*(y+b);A[3*N+i]=3*(y+c);
            A[4*N+i]=3*(y+a)+c;A[5*N+i]=3*(y+b)+c;
        }
        out.write((char*)A.data(),A.size()*sizeof(int16_t));
    }
}
void four(){
    int w=0,z=0;
    auto R=roots(4);assert(R.size()==139);
    for(auto l:R){
        int count[64]{};
        for(int i=0;i<784;i++){
            l[4]=i/28;l[5]=i%28;
            Graph g(l);
            for(int s=0;s<64;s++){
                unsigned change=0;
                for(int a=0;a<4;a++)for(int b=0;b<a;b++)
                    if(s>>(a*(a-1)/2+b)&1)change|=flag[a][b];
                count[s]+=g.possible(change);
            }
        }
        for(int s=0;s<64;s++){
            if((s&12)==12)w=max(w,count[s]);
            if(wt(s&52)>=2)z=max(z,count[0]+count[s]);
        }
    }
    cout<<"Independent four-root maxima "<<w<<" "<<z<<endl;
    assert(w==165&&z==186);
}
int main(int argc,char**argv){
    assert(argc==2);setup();
    ofstream o(argv[1],ios::binary);
    pairtable(o);tripletable(o);four();
    assert(o);
}
