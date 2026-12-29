// Eight-point integer Gram evaluator. Input validation and the proof of the
// requested width are in gram8.py. Both paths use unsigned modular sums.
#include <cstdint>
#include <vector>
#include <type_traits>
using U = unsigned __int128;
using I = __int128;
using W = std::uint64_t;
using D = std::uint32_t;
struct Wide { U lo; W hi; };
static inline void add(U& x, I y) { x += U(y); }
static inline void add(Wide& x, I y) {
    U old=x.lo;
    x.lo += U(y);
    x.hi += W(x.lo < old) - W(y < 0);
}
static inline void axpy(U& x, U y, D w) { x += y*w; }
static inline void axpy(Wide& x, const Wide& y, D w) {
    // w*y + x in base 2^64. At most 32 bits for w.
    U low=U(W(y.lo))*w+W(x.lo);
    U mid=(y.lo>>64)*w+(x.lo>>64)+(low>>64);
    x.lo=(mid<<64)|W(low);
    x.hi += y.hi*w+W(mid>>64);
}
static inline void write_words(W* z, U x) {
    z[0]=W(x); z[1]=W(x>>64); z[2]=W(0)-W(x>>127);
}
static inline void write_words(W* z, const Wide& x) {
    z[0]=W(x.lo); z[1]=W(x.lo>>64); z[2]=x.hi;
}
template<class Acc>
void evaluate(const D* dim,const D* width,const std::int64_t* const* factors,
              const D* first,const D* hits,W* out) {
    W base[171]{};
    for (int b=0;b<170;++b) base[b+1]=base[b]+W(dim[b])*(dim[b]+1)/2;
    std::vector<Acc> gram(base[170]);
    #pragma omp parallel
    {
        #pragma omp for schedule(dynamic,1)
        for (int b=0;b<170;++b) {
            const auto* g=factors[b]; W k=width[b];
            if (!k) continue;
            for (W i=0;i<dim[b];++i) {
                const auto* a=g+i*k;
                for (W j=0;j<=i;++j) {
                    const auto* c=g+j*k;
                    Acc s{};
                    for (W q=0;q<k;++q) add(s,I(a[q])*c[q]);
                    gram[base[b]+i*(i+1)/2+j]=s;
                }
            }
        }
        #pragma omp for schedule(dynamic,32)
        for(int h=0;h<12346;++h) {
            Acc s{};
            for(W p=first[h];p<first[h+1];++p)
                axpy(s,gram[hits[2*p]],hits[2*p+1]);
            write_words(out+3*h,s);
        }
    }
}
extern "C" int gram_integer(int bits,const D* dims,const D* widths,
                             const std::int64_t* const* factors,
                             const D* first,const D* hits,W* out) {
    try {
        if (bits==128) evaluate<U>(dims,widths,factors,first,hits,out);
        else if(bits==192) evaluate<Wide>(dims,widths,factors,first,hits,out);
        else return 1;
        return 0;
    } catch (...) { return -1; }
}
