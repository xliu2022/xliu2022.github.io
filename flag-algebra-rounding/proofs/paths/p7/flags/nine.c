/* Independent certificate calculation, C11 with __int128.
   Adapted from Audit_C7_C10, input produced by verify.py. No stored symmetry lists.
   Signed integer bounds: see the accompanying audit. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
typedef __int128 Z;
typedef int64_t I;
typedef uint64_t U;
#define CHECK(x) do{if(!(x)){fprintf(stderr,"Check failed at %d: %s\n",__LINE__,#x);exit(1);}}while(0)
static const int fac[]={1,1,2,6,24,120,720,5040,40320,362880};
typedef struct {unsigned r[9];} Graph;
static int k,n,nh;
static U *hosts;
static Z *score,den;
static Graph *graphs;
static I readnum(void){
    I x; CHECK(scanf("%" SCNd64,&x)==1); return x;
}
static void emit(Z v){
    if(v<0){putchar('-');v=-v;}
    if(v>9)emit(v/10);
    putchar('0'+(int)(v%10));
}
static void *reserve(size_t z,size_t w){
    void *q=calloc(z,w); CHECK(q); return q;
}
static int edge(const Graph *a,int x,int y){return (a->r[x]>>y)&1;}
static Graph readgraph(U mask,int sz){
    Graph a={{0}};
    for(int j=1;j<sz;j++)for(int i=0;i<j;i++){
        if(mask&1){a.r[i]|=1u<<j; a.r[j]|=1u<<i;}
        mask>>=1;
    }
    CHECK(!mask);
    return a;
}
/* Determine a complete invariant and count automorphisms by considering
   all orders with nondecreasing (degree, multiset of neighbour degrees).
   Each minimum has exactly as many witnesses as the group order. */
typedef struct {
    const Graph *a;
    unsigned options[9];
    int P[9],count;
    U best;
} Search;
static void orders(Search *s,int d,unsigned used,U prefix){
    if(d==n){
        if(prefix<s->best){s->count=0;s->best=prefix;}
        if(prefix==s->best)s->count++;
        return;
    }
    for(unsigned m=s->options[d]&~used;m;m&=m-1){
        int v=__builtin_ctz(m);
        U w=prefix;
        for(int j=0;j<d;j++)w=2*w+edge(s->a,s->P[j],v);
        s->P[d]=v;
        orders(s,d+1,used|(1u<<v),w);
    }
}
static int cmp(const void *a,const void *b){
    U x=*(const U*)a,y=*(const U*)b;
    return (x>y)-(x<y);
}
static void coverage(void){
    U *keys=reserve(nh,sizeof(U)),count=0;
    for(int h=0;h<nh;h++){
        Graph *a=&graphs[h];
        U col[9],seq[9];
        for(int i=0;i<n;i++){
            U x=(U)__builtin_popcount(a->r[i])<<40;
            for(unsigned j=a->r[i];j;j&=j-1)
                x+=UINT64_C(1)<<(4*__builtin_popcount(a->r[__builtin_ctz(j)]));
            col[i]=seq[i]=x;
        }
        qsort(seq,n,sizeof(U),cmp);
        Search s={.a=a,.best=UINT64_MAX};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(seq[i]==col[j])s.options[i]|=1u<<j;
        orders(&s,0,0,0);
        CHECK(s.count>0 && fac[n]%s.count==0);
        count+=fac[n]/s.count;
        keys[h]=s.best;
    }
    qsort(keys,nh,sizeof(U),cmp);
    for(int i=1;i<nh;i++) CHECK(keys[i-1]!=keys[i]);
    free(keys);
    CHECK(count==(UINT64_C(1)<<(n*(n-1)/2)));
    fprintf(stderr,"order %d: %d distinct classes cover %" PRIu64 " labelled graphs.\n",k,nh,count);
}
int main(void){
    k=n=9;nh=274668;graphs=reserve(nh,sizeof(Graph));
    for(int i=0;i<nh;i++)graphs[i]=readgraph(readnum(),9);
    coverage();return 0;
}
