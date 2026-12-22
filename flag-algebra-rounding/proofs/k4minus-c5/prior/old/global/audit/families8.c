/* From scratch. cc -std=c11 -O3 -march=native families8.c -o families8
   Use --dump to write native uint64_t masks. Bit C(k,3)+C(j,2)+i for i<j<k. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error Keep assertions enabled
#endif
typedef uint64_t U;
typedef uint32_t L;
#define B(i) ((U)1<<(i))
#define R(i,n) for(int i=0;i<(n);i++)
#define Bits(i,x) for(U i=(x);i;i&=i-1)
#define CT(x) __builtin_ctzll(x)
#define PC(x) __builtin_popcountll(x)
static const int t[9]={0,0,0,1,4,10,20,35,56},s[9]={0,0,1,3,6,10,15,21,28};
static U edge[8][8][8],touch[8],span[256];
static L pair[8][8];static int aa[56],bb[56],cc[56],pp[28],qq[28];
static U compress(U h,U m){
#ifdef __BMI2__
 return _pext_u64(h,m);
#else
 U w=0,z=1;Bits(i,m){if(i&-i&h)w|=z;z<<=1;}return w;
#endif
}
typedef struct {U *p;int mask,sz;} HSet;
static HSet C5,seven,Ds,Ys,contact,contactCanon,reps[9];
static void init(HSet *T,int bits){T->mask=(1<<bits)-1;T->p=calloc(1+T->mask,sizeof(U));assert(T->p);}
static inline int slot(HSet *T,U h){
 U x=h+1;x=(x^(x>>31))*0x9e3779b97f4a7c15ULL;x^=x>>33;
 int j=x&T->mask;
 while(T->p[j] && T->p[j]!=h+1)j=(j+1)&T->mask;
 return j;
}
static inline int has(HSet *T,U h){return !!T->p[slot(T,h)];}
static void put(HSet *T,U h){int j=slot(T,h);if(!T->p[j]){T->p[j]=h+1;T->sz++;assert(T->sz*4<3*T->mask);}}
static U from(const char *str) {
 U h=0;while(*str){
   int a=str[0]-'1',b=str[1]-'1',c=str[2]-'1';
   assert(a<b&&b<c&&c<8);h|=edge[a][b][c];
   str+=3;if(*str){assert(*str==' ');str++;}
 }return h;
}
static U image(U h,int *m){
 U q=0;Bits(j,h){int k=CT(j);q|=edge[m[aa[k]]][m[bb[k]]][m[cc[k]]];}return q;
}
static int maps[8];
static void orbit(U h,HSet *T,int n,int at,L left){
 if(at==n){put(T,image(h,maps));return;}
 Bits(j,left){int k=CT(j);maps[at]=k;orbit(h,T,n,at+1,left^B(k));}
}
static void all(U h,HSet *T,int n){orbit(h,T,n,0,B(n)-1);}
static int degs[8];static L eligible[8];static U best;
static void canon2(U h,int at,L left){
 if(!left){U z=image(h,maps);if(z<best)best=z;return;}
 Bits(j,eligible[at]&left){int v=CT(j);maps[v]=at;canon2(h,at+1,left^B(v));}
}
static U canon(U h,int n){
 if(!h)return 0;
 int d[8];R(i,n)degs[i]=d[i]=PC(h&touch[i]);
 R(i,n)R(j,i)if(d[i]<d[j]){int tmp=d[i];d[i]=d[j];d[j]=tmp;}
 R(i,n){eligible[i]=0;R(j,n)if(degs[j]==d[i])eligible[i]|=B(j);}
 best=~(U)0;canon2(h,0,B(n)-1);return best;
}
static U Y;
static void sampleY(int n,U z){
 if(n==8){put(&contact,z);return;}
 R(x,6){
  maps[n]=x;U w=z;
  R(j,n)R(i,j)if(edge[maps[i]][maps[j]][x]&Y)w|=edge[i][j][n];
  sampleY(n+1,w);
 }
}
static void setup(void){
 R(k,8)R(j,k){L p=1u<<(s[k]+j);pp[CT(p)]=j;qq[CT(p)]=k;pair[j][k]=pair[k][j]=p;
  R(i,j){
   U x=B(t[k]+s[j]+i);int q=CT(x);aa[q]=i;bb[q]=j;cc[q]=k;
   edge[i][j][k]=edge[i][k][j]=edge[k][i][j]=edge[k][j][i]=edge[j][i][k]=edge[j][k][i]=x;
   touch[i]|=x;touch[j]|=x;touch[k]|=x;
   L m=B(i)|B(j)|B(k);R(w,256)if((w&m)==m)span[w]|=x;
  }
 }
 init(&C5,6);init(&seven,11);init(&Ds,17);init(&Ys,7);
 init(&contact,21);init(&contactCanon,10);
 all(from("123 234 345 145 125"),&C5,5);
 all(from("123 456 147 157 167 247 257 267 347 357 367"),&seven,7);
 all(from("123 124 136 145 157 167 235 247 256 267 346 347 357 456"),&seven,7);
 Y=from("126 236 346 456 156 124 235 134 245 135");
 all(Y,&Ys,6);U D=Y|edge[5][6][7];
 Bits(w,Y&touch[5]){int q=CT(w);D|=edge[aa[q]][bb[q]][6]|edge[aa[q]][bb[q]][7];}
 assert(PC(D)==21);all(D,&Ds,8);sampleY(0,0);
 printf("labelled C5=%d A7+B7=%d Y=%d D=%d Y-color images=%d\n",C5.sz,seven.sz,Ys.sz,Ds.sz,contact.sz);
}
/* Check maximality before using induced lookup for ordinary containment. */
static int goodK(U h,int n){
 R(x,1<<n)if(PC(x)==4&&PC(span[x]&h)>2)return 0;return 1;
}
static void saturated(HSet *T,int n){
 R(i,T->mask+1)if(T->p[i]){
   U h=T->p[i]-1;assert(goodK(h,n));
   R(j,t[n])if(!(h&B(j)))assert(!goodK(h|B(j),n));
 }
}
static int allL(U h,int n){
 R(i,1<<n)if(PC(i)==5 && has(&C5,compress(h,span[i])))return 0;
 return 1;
}
static int allY(U h,int n){
 R(i,1<<n)if(PC(i)==6&&has(&Ys,compress(h,span[i])))return 0;return 1;
}
static int n,parentL,parentY,parDeg[8];
static U h,cell4[35],cell5[21],cell6[7];static L excl[28];
static U seen[9],nd,ny,nl,ncontact,md[30],ml[30],mh[30],mc[30];
static FILE *files[3];static int dump=0;
static inline void accept(L l){
 int e=PC(l);
 R(i,n)if(e>parDeg[i]+PC(l & (touch[i]>>t[n])))return;
 seen[n+1]++;
 U g=h|((U)l<<t[n]);
 if(n<7){put(&reps[n+1],canon(g,n+1));return;}
 int m=PC(g);assert(m<30);
 nd++;md[m]++;
 if(dump)fwrite(&g,8,1,files[0]);
 if(has(&contact,g)){
    ncontact++;mc[m]++;put(&contactCanon,canon(g,8));
    if(dump)fwrite(&g,8,1,files[2]);
 }
 if(parentY){
    int ok=1;
    if(m>=10){R(i,21)if(has(&Ys,compress(g,cell5[i]))){ok=0;break;}}
    if(ok){ny++;mh[m]++;}
 }
 if(!parentL)return;
 if(m>=5){R(i,35)if(has(&C5,compress(g,cell4[i])))return;}
 nl++;ml[m]++;
 if(dump)fwrite(&g,8,1,files[1]);
}
/* Add link pairs in increasing order, excluding triangles and
   pairs of links inside a single old edge. */
static L adj[8];
static void extend(L left,L l){
 accept(l);
 while(left){
  int k=__builtin_ctz(left);left&=left-1;
  int a=pp[k],b=qq[k];L z=left&~excl[k];
  Bits(j,adj[a])z&=~pair[b][CT(j)];
  Bits(j,adj[b])z&=~pair[a][CT(j)];
  adj[a]|=B(b);adj[b]|=B(a);
  extend(z,l|(1u<<k));
  adj[a]^=B(b);adj[b]^=B(a);
 }
}
static void carry(U old){
 h=old;
 R(i,n)parDeg[i]=PC(h&touch[i]);
 memset(excl,0,sizeof(excl));
 Bits(j,h){
   int k=CT(j),x=aa[k],y=bb[k],z=cc[k];
   L p=pair[x][y]|pair[x][z]|pair[y][z];
   Bits(i,p)excl[CT(i)]|=p;
 }
 if(n==7){parentL=allL(h,7);parentY=allY(h,7);}
 extend(B(s[n])-1,0);
}
int main(int argc,char **argv){
 dump=argc==2&&!strcmp(argv[1],"--dump");
 if(dump){files[0]=fopen("D8.bin","wb");files[1]=fopen("L8.bin","wb");files[2]=fopen("Y8.bin","wb");R(i,3)assert(files[i]);}
 setup();saturated(&C5,5);saturated(&seven,7);saturated(&Ds,8);saturated(&Ys,6);
 int p=0,q=0,r=0;R(i,128){
 if(PC(i)==4)cell4[p++]=span[i|128];
 if(PC(i)==5)cell5[q++]=span[i|128];
 if(PC(i)==6)cell6[r++]=span[i|128];
 }
 assert(p==35&&q==21&&r==7);
 for(n=1;n<=7;n++)init(&reps[n],n<7?11:19);
 put(&reps[1],0);
 for(n=1;n<=7;n++){
  R(i,reps[n].mask+1)if(reps[n].p[i])carry(reps[n].p[i]-1);
  printf("n=%d parent orbits %d minimal-degree extensions %llu time %.3f\n",n+1,reps[n].sz,(unsigned long long)seen[n+1],clock()/(double)CLOCKS_PER_SEC);fflush(stdout);
 }
 printf("L %llu   D %llu   H %llu   Y images %llu, %d orbits\n",(unsigned long long)nl,(unsigned long long)nd,(unsigned long long)ny,(unsigned long long)ncontact,contactCanon.sz);
 printf("edges L D H Y\n");R(i,30)if(md[i])printf("%d %llu %llu %llu %llu\n",i,(unsigned long long)ml[i],(unsigned long long)md[i],(unsigned long long)mh[i],(unsigned long long)mc[i]);
 if(dump){R(i,3)assert(fclose(files[i])==0);}
 return 0;
}
