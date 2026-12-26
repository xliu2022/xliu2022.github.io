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
    for(int i=0;i<sz;i++)for(int j=i+1;j<sz;j++){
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
/* Follow a putative path/cycle and compare the ENTIRE adjacency matrix
   with the target in the recovered order, also testing for chords. */
static int match(const Graph *a,unsigned pool,int cyclic){
    int r=__builtin_popcount(pool),w[9],start=-1;
    for(unsigned i=pool;i;i&=i-1){
        int v=__builtin_ctz(i);
        if(cyclic||__builtin_popcount(pool&a->r[v])==1){start=v;break;}
    }
    if(start<0)return 0;
    w[0]=start;pool^=1u<<start;
    for(int i=1;i<r;i++){
        unsigned f=pool&a->r[w[i-1]];
        if(!f)return 0;
        w[i]=__builtin_ctz(f);
        pool^=1u<<w[i];
    }
    for(int i=0;i<r;i++)for(int j=0;j<i;j++)
        if(edge(a,w[i],w[j])!=(i-j==1 || (cyclic&&i-j==r-1)))return 0;
    return 1;
}
static int next(int *p,int r){
    int i=r-2;
    while(i>=0&&p[i]>=p[i+1])i--;
    if(i<0)return 0;
    int j=r-1;
    while(p[i]>=p[j])j--;
    int a=p[i];p[i]=p[j];p[j]=a;
    for(j=r-1,++i;i<j;i++,j--){a=p[i];p[i]=p[j];p[j]=a;}
    return 1;
}
typedef struct {
    int aut,dim;
    uint16_t *index;
    Z *large;
    I *small;
} Root;
typedef struct {int owner,first;} Node;
typedef struct {int order,next;} Link;
typedef struct {int t,r,len,types,nraw,forms; int *form;uint16_t *transform; Node *node; Link *link; Root *root;} Layer;

/* A full flag is represented by bits of a graph after skipping
   root-root pairs. Canonicalisation permutes the free vertices. */
static int code(const Graph *a,int *order,int m,int t){
    unsigned v=0;
    for(int i=m-2;i>=0;i--)for(int j=m-1;j>i&&j>=t;j--)
        v=2*v+edge(a,order[i],order[j]);
    return (int)v;
}
static void flags(Layer *p){
    int t=p->t,r=p->r,m=t+r;
    int nr=p->nraw=1<<(r*t+r*(r-1)/2);
    int *f=p->form=reserve(nr,sizeof(int));
    Graph *g=reserve(nr,sizeof(Graph));
    int perm[9]={0,1,2,3,4,5,6,7,8};
    int cnt=0;
    for(int x=0;x<nr;x++){
        int h=x;
        for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)if(j>=t){
            if(h%2){ g[x].r[i]|=1u<<j;g[x].r[j]|=1u<<i; }
            h/=2;
        }
        CHECK(!h);
        int best=nr;
        do{
            int y=code(&g[x],perm,m,t);
            if(y<best)best=y;
        }while(next(perm+t,r));
        for(int i=t;i<m;i++)perm[i]=i;
        CHECK(best<=x);
        f[x]=best==x?cnt++:f[best];
    }
    CHECK(cnt<2000);
    p->forms=cnt;
    p->transform=reserve((size_t)nr*fac[t],sizeof(uint16_t));
    int i=0;
    do{
        for(int x=0;x<nr;x++)p->transform[i*nr+x]=f[code(&g[x],perm,m,t)];
        ++i;
    }while(next(perm,t));
    CHECK(i==fac[t]);
    free(g);
}
/* Every labelled mask is associated to ALL isomorphisms
   from the corresponding root representative. */
static void roots(Layer *p){
    int t=p->t,sz=1<<(t*(t-1)/2),cnt=0;
    p->node=reserve(sz,sizeof(Node));
    p->link=reserve((size_t)p->types*fac[t]+1,sizeof(Link));
    p->root=reserve(p->types,sizeof(Root));
    for(int j=0;j<p->types;j++){
        Root *b=&p->root[j];
        U mask=readnum();
        Graph g=readgraph(mask,t);
        int perm[9]={0,1,2,3,4,5,6,7,8},inv[9]={0},i=0;
        do{
            for(int a=0;a<t;a++)inv[perm[a]]=a;
            int x=code(&g,inv,t,0);
            Node *v=&p->node[x];
            CHECK(v->first==0||v->owner==j);
            v->owner=j;
            p->link[++cnt]=(Link){i++,v->first};
            v->first=cnt;
            b->aut+=(U)x==mask;
        }while(next(perm,t));
        CHECK(i==fac[t]&&b->aut>0&&fac[t]%b->aut==0);
        int h=readnum(),w=readnum();
        CHECK(h>=0 && h<=p->forms && w>=0 && w<=1100);
        if(n==8)CHECK(h==p->forms);
        b->dim=h+1;  /* row zero for omitted flags */
        b->index=reserve(p->forms,sizeof(uint16_t));
        I *L=reserve((size_t)(h+1)*(w+1),sizeof(I));
        for(int u=1;u<=h;u++){
            int row=readnum();
            CHECK(row>=0&&row<p->forms&&b->index[row]==0);
            b->index[row]=u;
            for(int z=0;z<w;z++){
                I a=readnum();
                I limit=(1LL<<42);
                CHECK(a>=-limit && a<=limit);
                L[w*u+z]=a;
            }
        }
        int dim=h+1;
        b->large=reserve(dim*dim,sizeof(Z));
        for(int u=1;u<=h;u++)for(int v=1;v<=u;v++){
{
                Z acc=0;
                for(int z=0;z<w;z++)acc+=(Z)L[w*u+z]*L[w*v+z];
                b->large[u*dim+v]=b->large[v*dim+u]=acc;
            }
        }
        free(L);
    }
    for(int x=0;x<sz;x++){
        Node v=p->node[x];
        int d=0;
        for(int j=v.first;j;j=p->link[j].next)d++;
        CHECK(d>0&&d==p->root[v.owner].aut);
    }
}
static int listbits(unsigned bits,int *p){
    int j=0;
    for(;bits;bits&=bits-1)p[j++]=__builtin_ctz(bits);
    return j;
}
/* Enumerate all disjoint subsets, and on each split add the raw dot
   products over the ordered label maps in the list at that core. */
static void add_layer(Layer *p){
    int t=p->t,r=p->r;
    unsigned all=(1u<<n)-1;
    Z mult=2*fac[t]*fac[r]*fac[r];
    int expected=0;
    for(unsigned R=0;R<=all;R++)if(__builtin_popcount(R)==t){
        unsigned W=all^R;
        int l[36][9],q[36][9],cnt=0;
        for(unsigned A=W;A;A=(A-1)&W){
            unsigned B=W^A;
            if(A>B||__builtin_popcount(A)!=r)continue;
            CHECK(cnt<36);
            CHECK(listbits(R,l[cnt])==t&&listbits(R,q[cnt])==t);
            CHECK(listbits(A,l[cnt]+t)==r&&listbits(B,q[cnt]+t)==r);
            cnt++;
        }
        CHECK(cnt*2*fac[r]*fac[r]==fac[2*r]);
        expected+=cnt;
        #pragma omp parallel for schedule(static)
        for(int h=0;h<nh;h++){
            const Graph *g=graphs+h;
            Node v=p->node[code(g,l[0],t,0)];
            Root *b=p->root+v.owner;
            if(b->dim==1)continue;
            Z sum=0;
            for(int j=0;j<cnt;j++){
                int f=code(g,l[j],t+r,t),e=code(g,q[j],t+r,t);
                for(int link=v.first;link;link=p->link[link].next){
                    uint16_t *trans=p->transform+p->link[link].order*p->nraw;
                    int i1=b->index[trans[f]],i2=b->index[trans[e]];
                    int index=i1*b->dim+i2;
                    sum+=b->large[index];
                }
            }
            score[h]+=sum*(mult/b->aut);
        }
    }
    CHECK(expected*mult==fac[n]);
    fprintf(stderr,"order %d: %d types, %d flags/type, %d unordered splits per host\n",
            t,p->types,p->forms,expected);
}
static void release(Layer *p){
    for(int j=0;j<p->types;j++){
        free(p->root[j].small);free(p->root[j].large);free(p->root[j].index);
    }
    free(p->root);free(p->form);free(p->transform);free(p->node);free(p->link);
}
int main(int argc,char**argv){
    CHECK(argc==3);
    k=n=9;nh=274668;den=(Z)362880<<72;
    uint16_t *map=reserve(1u<<28,2);
    FILE *fp=fopen(argv[1],"rb");CHECK(fp&&fread(map,2,1u<<28,fp)==(1u<<28));fclose(fp);
    Z table[12346];
    for(int h=0;h<12346;h++){
        Z a=readnum(),b=readnum();table[h]=a*((Z)1<<60)+b;
    }
    hosts=reserve(nh,sizeof(U));score=reserve(nh,sizeof(Z));graphs=reserve(nh,sizeof(Graph));
    int cycle=-1,with_path=0;
    for(int h=0;h<nh;h++){
        hosts[h]=readnum();graphs[h]=readgraph(hosts[h],n);
        if(match(graphs+h,511,1)){CHECK(cycle<0);cycle=h;}
        int ways=0;
        for(int drop=0;drop<9;drop++){
            unsigned mask=0,c=0;
            for(int j=1;j<9;j++)if(j!=drop)for(int i=0;i<j;i++)if(i!=drop)
               mask|=(unsigned)edge(graphs+h,i,j)<<c++;
            CHECK(c==28);
            score[h]+=table[map[mask]];
            ways+=match(graphs+h,511^(1u<<drop),0);
        }
        if(ways)with_path++;
        if(ways==9)CHECK(cycle==h);
    }
    CHECK(cycle>=0 && with_path==136);free(map);
    coverage();
    for(int t=1;t<9;t+=2){
        Layer p={.t=t,.r=(9-t)/2};
        CHECK(readnum()==t);
        p.types=readnum(); CHECK(p.types==(t==1?1:t==3?4:t==5?34:1044));
        flags(&p);roots(&p);
        int nonempty=0;for(int j=0;j<p.types;j++)nonempty+=p.root[j].dim>1;
        if(nonempty)add_layer(&p);
        release(&p);
    }
    char extra; CHECK(scanf(" %c",&extra)==EOF);
    int best=cycle?0:1;
    for(int j=0;j<nh;j++)if(j!=cycle&&score[j]>score[best])best=j;
    emit(score[best]);putchar(' ');emit(score[cycle]);putchar(' ');emit(den);
    printf(" %d %d\n",best,cycle);
    FILE *out=fopen(argv[2],"wb");CHECK(out&&fwrite(score,sizeof(Z),nh,out)==nh);fclose(out);
    return 0;
}
