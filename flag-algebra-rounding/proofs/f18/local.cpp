// Each column encodes a NONNEGATIVE conditional expectation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
struct Cut {uint32_t allowed;int r,id;};
static int pc(int x){return __builtin_popcount((unsigned)x);}
int main(int argc,char **argv) {
    assert(argc==2);
    vector<Cut> cuts[6][1024];
    ifstream file(argv[1]);
    int k,g,r,m=0;
    uint32_t mask;
    while(file>>k>>g>>mask>>r){
        assert((k==4||k==5)&&g>=0&&g<(1<<(k*(k-1)/2)));
        assert(1<=r&&r<=5);
        cuts[k][g].push_back({mask,r,m++});
    }
    vector<string> all;
    string s;
    while(cin>>s)all.push_back(s);
    assert(all.size()==12346);
    vector<int32_t> table(all.size()*m);
    #pragma omp parallel for schedule(dynamic,5)
    for(int h=0;h<12346;h++){
        int a[8]={};
        for(int j=1,b=0;j<8;j++)for(int i=0;i<j;i++,b++)
            if((all[h][1+b/6]-63)&(32>>(b%6))){a[i]|=1<<j;a[j]|=1<<i;}
        auto *row=&table[h*m];
        for(int T=0;T<256;T++){
            int q=pc(T);
            if(q!=3&&q!=4)continue;
            int degree_sum=0;
            int p[5],n=0;
            for(int j=0;j<8;j++){
                if(T>>j&1)degree_sum+=pc(a[j]&T);
                else p[n++]=j;
            }
            int e=degree_sum/2;
            do{
                int code=0;
                for(int i=0;i<n;i++)for(int j=0;j<i;j++)
                    code|=((a[p[i]]>>p[j])&1)<<(i*(i-1)/2+j);
                if(cuts[n][code].empty())continue;
                uint32_t seen=0;
                for(int x=0;x<8;x++)if(T>>x&1){
                    int w=0;
                    for(int i=0;i<n;i++)w|=((a[x]>>p[i])&1)<<i;
                    seen|=uint32_t(1)<<w;
                }
                for(auto [selected,r,id]:cuts[n][code])if(!(seen&~selected)){
                    int value=q==4?72-125*(e==1):6+(3*r*r-r-2)*e-3*r*(r+1)*(e!=0);
                    row[id]+=value;
                }
            }while(next_permutation(p,p+n));
        }
    }
    cout.write((const char*)table.data(),table.size()*sizeof(int32_t));
}
