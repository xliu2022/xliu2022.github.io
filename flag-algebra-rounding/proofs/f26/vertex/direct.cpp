// Compute 5! times each simplex Bernstein coefficient by counting injections.
// A threshold vector ranges over {0,...,5}^10. Ten prefix sums enumerate the
// injections for every possible nested tuple of five binary vectors at once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Z=int64_t;using Row=array<Z,2>;
int main(int argc,char**argv){
    if(argc!=3)return 1;
    int place[10];place[9]=1;for(int i=8;i>=0;i--)place[i]=6*place[i+1];
    const int total=6*place[0];vector<Row> v(total);
    ifstream in(argv[1]);if(!in)throw runtime_error("missing power input");
    int n[10],fac[]={1,1,2,6,24,120};__int128 norm[2]={};
    while(in>>n[0]){
        for(int i=1;i<10;i++)in>>n[i];
        Row w;in>>w[0]>>w[1];vector<int> colors;
        for(int i=0;i<10;i++)for(int j=0;j<n[i];j++)colors.push_back(i);
        if(colors.size()>5)throw runtime_error("degree");
        for(int ch=0;ch<2;ch++){norm[ch]+=__int128(abs(w[ch]))*120;if(norm[ch]>(__int128(1)<<61))throw runtime_error("integer budget");}
        array<int,10> min_digit{};
        auto add=[&](auto&&self,size_t k,int used,int addr)->void{
            if(k==colors.size()){
                for(int ch=0;ch<2;ch++)v[addr][ch]+=w[ch]*fac[5-k];
                return;
            }
            int site=colors[k],old=min_digit[site];
            for(int j=1;j<=5;j++)if(!(used&(1<<j))){
                min_digit[site]=max(old,j);
                self(self,k+1,used|(1<<j),addr+(min_digit[site]-old)*place[site]);
            }
            min_digit[site]=old;
        };
        add(add,0,0,0);
    }
    for(int step=1;step<total;step*=6){
        // Process disjoint six-entry fibers. A tile keeps the last axis contiguous.
        const int width=min(1024,step);
        #pragma omp parallel for schedule(static)
        for(int job=0;job<(total/(6*step))*((step+width-1)/width);job++){
            int tiles=(step+width-1)/width,group=job/tiles,off=(job%tiles)*width;
            for(int digit=1;digit<6;digit++){
                int at=group*6*step+digit*step;
                for(int k=off;k<min(off+width,step);k++){
                    v[at+k][0]+=v[at-step+k][0];
                    v[at+k][1]+=v[at-step+k][1];
                }
            }
        }
    }
    ofstream out(argv[2],ios::binary);out.write((const char*)v.data(),total*sizeof(Row));
    if(!out)throw runtime_error("short direct grid write");
}
