// Count the orbit of the distinguished vertex in every successful five-mark test.
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
int compress(int s,int m){
#ifdef __BMI2__
    return _pext_u32(s,m);
#else
    int q=0,i=0;while(m){q|=!!(s&(m&-m))<<i++;m&=m-1;}return q;
#endif
}
struct Test{int mask; array<int16_t,32> role;};
int main(int argc,char**argv){
    assert(argc==5);ifstream b(argv[1]),f(argv[2],ios::binary);int n;b>>n;assert(n==27);
    array<string,27> B;for(auto& row:B)b>>row;
    int roles=stoi(argv[3]);array<int16_t,32768> table;f.read((char*)table.data(),sizeof(table));assert(f);
    array<int,15>S{3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    vector<Test> checks;
    for(int a=0;a<15;a++)for(int h=a+1;h<15;h++)for(int c=h+1;c<15;c++)for(int d=c+1;d<15;d++)for(int e=d+1;e<15;e++){
        array<int,5>I{a,h,c,d,e};int base=0;Test t{};
        for(int j=0;j<5;j++){t.mask|=1<<I[j];for(int i=0;i<j;i++)base|=(B[S[I[i]]][S[I[j]]]=='1')<<(j*(j-1)/2+i);}
        for(int s=0;s<32;s++)t.role[s]=table[base+(s<<10)];
        checks.push_back(t);
    }
    vector<int16_t> counts(32768*roles);
    #pragma omp parallel for
    for(int s=0;s<32768;s++)for(const auto& t:checks){
        int id=t.role[compress(s,t.mask)];if(id>=0){assert(id<roles);++counts[s*roles+id];}
    }
    ofstream out(argv[4],ios::binary);out.write((char*)counts.data(),counts.size()*sizeof(int16_t));assert(out.good());
}
