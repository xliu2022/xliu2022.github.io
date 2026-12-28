// Second Gram evaluation, signed 128-bit inner products of columns of F^T.
#include <cassert>
#include <cstdint>
using I=int64_t;
extern "C" void gram_direct(const I* f,int n,int k,I* hi,uint64_t* lo) {
    assert(n>0&&n<=272&&k>0&&k<=272);
    for(int a=0;a<n*k;a++)assert(f[a]>-(I(1)<<54)&&f[a]<(I(1)<<54));
    int q=0;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        __int128 s=0;
        for(int v=0;v<k;v++)s+=__int128(f[i*k+v])*f[j*k+v];
        lo[q]=uint64_t(s);
        hi[q]=I((s-lo[q])/(__int128(1)<<64));
        q++;
    }
}
