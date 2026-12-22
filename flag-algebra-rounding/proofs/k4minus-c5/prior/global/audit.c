#define main base_main
#include "../old/global/audit/families8.c"
#undef main

#include <math.h>
typedef uint16_t W;
typedef struct {W reg[6],flags[15];} Six;
static Six *six;
static W sindex[1<<20];
static W five[1024][10],rstart[5],cnts[5],nr;
static int aut[5][24][8],as[5],perm[24][4200];
static L tr[5][1<<20],back[4200];
static int tp[4200],strict;
static U rootmask[5];
static inline int pi(int i,int j){return CT(pair[i][j]);}
static void initblock(int k,int n){
 int r=n==6?4:2;
 rootmask[k]=k<1?0:B(k-1)-1;
 int p[]={0,1,2,3,4,5,6,7};
 R(i,r)R(j,r)if(i!=j)R(a,r==2?1:r)if(r==2||(a!=i&&a!=j)){
  p[0]=i;p[1]=j;
  if(r>2){p[2]=a;p[3]=6-i-j-a;}
  if(image(rootmask[k],p)==rootmask[k])memcpy(aut[k][as[k]++],p,sizeof(p));
 }
}
static int ord(int g,int n,int x,int y,int *b){
 int r=n==6?4:2,u=0,v=r;
 R(i,n)b[i]=((i==x||i==y)==(n==5))?u++:v++;
 int val=image(g,b),k=n==5?0:1+PC(val&15);
 if(n==6){
  int mask=val&15;
  if(mask!=(int)rootmask[k]){
   R(i,as[1]){
    int *a=aut[1][i];
    if(image(mask,a)==rootmask[k]){
     R(j,n)b[j]=a[b[j]];
     break;
    }
   }
  }
 }
 return k;
}
static int flag(int g,int k){
 int n=k?6:5;int t0=g;
 if(n==6){
  int p[]={0,1,2,3,5,4};
  int h=image(g,p);if(h<t0)t0=h;
 }else{
  R(i,3)R(j,3)if(i!=j){int p[]={0,1,i+2,j+2,5-i-j};int h=image(g,p);if(h<t0)t0=h;}
 }
 return t0;
}

static int fcode(int g,int n,int x,int y){
 int b[8]={0};int k=ord(g,n,x,y,b),h=flag(image(g,b),k),h0=h;
 if(!strict)R(j,as[k]){int v=flag(image(h0,aut[k][j]),k);if(v<h)h=v;}
 assert(tr[k][h]);return tr[k][h]-1+rstart[k];
}
static int out8[28][6];
static U sp6[28],sp5[56];
typedef struct {W x,i,y,j;} part;
static part fx[490];
static int off[6];
static void initpart(void){
 int id5[256],id6[256],c=0,d=0,z=0;
 R(i,256){
  if(PC(i)==5){id5[i]=c;sp5[c++]=span[i];}
  if(PC(i)==6){
   id6[i]=d;sp6[d]=span[i];
   int w=255^i,a=CT(w),b=CT(w^B(a));
   R(j,8)if(i&B(j)){int l=PC(i&(B(j)-1));out8[d][l]=CT(edge[j][a][b]);}
   d++;
  }
 }
 for(int r=2;r<=4;r+=2)R(m,256)if(PC(m)==r){
  int w=m^255;
  for(int u=w;u;u=(u-1)&w)if(PC(u)==(8-r)/2&&u<(w^u)){
   int l=m|u,h=m|(w^u),a=r==2?m:u,b=r==2?m:w^u;
   int i=CT(a),j=CT(a^B(i)),s0=CT(b),t0=CT(b^B(s0));
   int p=pi(PC(l&(B(i)-1)),PC(l&(B(j)-1))),q=pi(PC(h&(B(s0)-1)),PC(h&(B(t0)-1)));
   fx[z++]=(part){r==2?id5[l]:id6[l],p,r==2?id5[h]:id6[h],q};
  }
 }
 assert(z==490);
}
static W regidx[1<<20][6];

static void regorbit(int g,int j,int a,int left){
 if(!left){regidx[image(g,maps)][maps[j]]=nr;return;}
 Bits(w,left){int k=CT(w);maps[a]=k;regorbit(g,j,a+1,left^B(k));}
}
static int flagloc[4200],stride[4200];
static int fitinit(int full,int left,int *size,int *ppp,int *mm){
 strict=full;setup();initpart();
 int cum=0;
 R(k,4){
  int n=k?6:5;initblock(k,n);rstart[k]=cum;
  for(int g=rootmask[k];g<(1<<t[n]);g+=k?16:1)if(goodK(g,n)&&(!left||allL(g,n))&&flag(g,k)==g){
   int test=1;
   if(!strict)R(j,as[k])if(flag(image(g,aut[k][j]),k)<g)test=0;
   if(test){assert(cum<4200);back[cum]=g;tp[cum++]=k;tr[k][g]=++cnts[k];}
  }
  size[k]=cnts[k];size[k+4]=strict?as[k]:1;
  int m=cnts[k];
  R(i,m){
   int j=rstart[k]+i;
   if(strict){R(u,as[k]){int h=flag(image(back[j],aut[k][u]),k);assert(tr[k][h]);ppp[j*24+u]=tr[k][h]-1;}}
   else ppp[j*24]=i;
   mm[j]=back[j];
   stride[j]=m;flagloc[j]=off[k]+i*m-rstart[k];
  }
  off[k+1]=off[k]+m*m;
 }
 int c=0;
 R(g,1<<20)if(goodK(g,6)&&(!left||allL(g,6)))c++;
 assert(c<65536);six=calloc(c,sizeof(Six));c=0;
 R(g,1024)if(goodK(g,5)&&(!left||allL(g,5)))R(j,5)R(i,j)five[g][pi(i,j)]=fcode(g,5,i,j);
 R(g,1<<20)if(goodK(g,6)&&(!left||allL(g,6))){
  sindex[g]=c;Six *w=&six[c++];
  R(j,6){if(!regidx[g][j]){nr++;regorbit(g,j,0,63);}
    w->reg[j]=regidx[g][j]-1;R(i,j)w->flags[pi(i,j)]=fcode(g,6,i,j);}
 }
 size[8]=nr;size[9]=off[4];return c;
}

#define FORM(X) \
  W ar[28],br[56]; \
  R(i,28){int q=sindex[compress(g,sp6[i])];ar[i]=q;R(j,6){int id=2*six[q].reg[j]+((g>>out8[i][j])&1)+off[4];X;}} \
  R(i,56)br[i]=compress(g,sp5[i]); \
  R(j,280){part v=fx[j];int id=flagloc[five[br[v.x]][v.i]]+five[br[v.y]][v.j];X;} \
  for(int j=280;j<490;j++){part v=fx[j];int id=flagloc[six[ar[v.x]].flags[v.i]]+six[ar[v.y]].flags[v.j];X;}

static W r6[1<<20],map6[1<<20],permute[720][3][32],idx6[110][32768];
static int aut6[720],na,pa,tot,n6,root;
static U M0[28],M1[28],M2[28];
static inline int remap(int h,int k){
 return permute[k][0][h&31]|permute[k][1][(h>>5)&31]|permute[k][2][h>>10];
}
static void roll(int i,L left){
 if(!left){
  int z=image(root,maps),inv[6];
  R(j,6)inv[maps[j]]=j;
  if(!n6)R(j,3)R(u,32){
   int p=0;Bits(q,u){
    int y=5*j+CT(q);
    p|=pair[inv[pp[y]]][inv[qq[y]]];
   }
   permute[pa][j][u]=p;
  }
  if(root==z)aut6[na++]=pa;
  r6[z]=n6+1;map6[z]=pa++;return;
 }
 Bits(q,left){int k=CT(q);maps[i]=k;roll(i+1,left^B(k));}
}
static int sixth(int left,int *roots,int *cuts){
 assert(Y);
 int c=0;
 R(m,256)if(PC(m)==6){
  int u=255^m,i=CT(u),j=CT(u^B(i));
  M0[c]=span[m];M1[c]=span[m|B(i)]^span[m];M2[c]=span[m|B(j)]^span[m];c++;
 }
 for(root=0;root<(1<<20);root++)if(!r6[root]&&goodK(root,6)&&(!left||allL(root,6))){
  roots[n6]=root;cuts[n6]=tot;
  na=pa=0;roll(0,63);
  R(i,32768){
   U z=root|((U)i<<20);if(!goodK(z,7)||(left&&!allL(z,7)))continue;
   int h0=i;R(j,na){int v=remap(i,aut6[j]);if(v<h0)h0=v;}
   if(i==h0)tot++;
   assert(tot<65536);
   idx6[n6][i]=h0==i?tot:idx6[n6][h0];
  }
  n6++;
 }
 cuts[n6]=tot;return n6;
}

static void b6(int n,U *g,W *output){
 R(i,n){U h=g[i];R(j,28){
  int v=compress(h,M0[j]);int r=r6[v]-1,k=map6[v];assert(r>=0);
  int a=idx6[r][remap(compress(h,M1[j]),k)],b=idx6[r][remap(compress(h,M2[j]),k)];
  assert(a&&b);*output++=a-1;*output++=b-1;
 }}
}


typedef long long I;
typedef __int128 Wide;
static I slope[400000],table[400000],rVec[65536][8],gVec[4096][16];
static int d6,sz[10],ppp[4200*24],mm[4200],rootlist[128],cuts[128];
static FILE *fp;
static I rd(void){I z;assert(fscanf(fp,"%lld",&z)==1);assert(z>=-1000000000000000000LL&&z<=1000000000000000000LL);return z;}
static I upper(Wide a,Wide b){
 assert(b>0);Wide z=a/b+(a%b>0);assert(z>=-10000000000000000LL&&z<=10000000000000000LL);return (I)z;
}
static I Q,unit,num,den;
static I ip(I *x,I *y,int m){
 Wide r=0;R(j,m)r+=(Wide)x[j]*y[j];
 return upper(r,(Wide)Q*Q/unit);
}
static void get_data(int left){
 assert(rd()==left);
 num=rd();den=rd();Q=rd();unit=rd();
 assert(num>0&&num<den&&den<=100000000000000LL&&Q>=1&&Q<=1000000000000LL&&unit>=1&&unit<=10000000000000LL&&((Wide)Q*Q)%unit==0);
 printf("p=%lld/%lld  scale=%lld unit=%lld\n",num,den,Q,unit);
 int ranks[4];R(j,4){I v=rd();assert(v>0&&v<=16);ranks[j]=(int)v;}
 I v=rd();assert(v>0&&v<=8);d6=(int)v;
 R(j,4)assert(rd()==cnts[j]);assert(rd()==nr&&rd()==cuts[n6]);
 R(k,4){
  int m=cnts[k],d=ranks[k];assert(off[k+1]<400000&&m<=4096);
  R(i,m)R(j,d){I a=rd();assert(llabs(a)<=10*Q);gVec[i][j]=a;}
  R(i,m)R(j,m)table[off[k]+i*m+j]=ip(gVec[i],gVec[j],d);
 }

 assert(off[4]+2*nr<400000&&Q==unit);
 R(i,nr){
  I a=rd();assert(llabs(a)<=10*Q);slope[off[4]+2*i]=slope[off[4]+2*i+1]=a;
  R(j,2)table[off[4]+2*i+j]=upper((Wide)a*(j*den-num),den);
 }
 R(i,cuts[n6])R(j,d6){I a=rd();assert(llabs(a)<=10*Q);rVec[i][j]=a;}
 int ch;while((ch=fgetc(fp))!=EOF)assert(ch==' '||ch=='\r'||ch=='\n'||ch=='\t');
}
// Compute degrees via compressed six-graphs on [6]. Fold the correction
// into a separate test of the total slope. Scores remain unmodified.
static int shift_check,low_check,delta;
static I shift(U g){
 static const int f[9]={0,0,515,0,260,0,339,0,0};
 static const int r[9]={0,0,0,0,320,221,205,0,0};
 static const int u[9]={423,0,0,0,0,0,0,894,331};
 static const int v[9]={0,1180,625,131,0,0,0,0,0};
 I z=0;
 R(i,28){
   U h=compress(g,sp6[i]);
   int e=PC(h);assert(e<=8);
   R(j,6){
      int d=PC(h&touch[j]);
      I k=f[e]+r[d],b=u[e]+v[d];
      z+=((g>>out8[i][j])&1)?(299748000LL*b-300000000LL*k):(100000000LL*k-100252000LL*b);
   }
 }
 return z;
}
static I test(U g){
 I val=0;
 I degsum=0; FORM(val+=table[id];degsum+=slope[id]);
 val+=upper(-(Wide)delta*degsum,1000000);
 if(shift_check)degsum+=shift(g);
 assert(degsum>0);if(low_check)assert(degsum>509*(Q/10));
 W p[56];b6(1,&g,p);
 R(i,28)val+=ip(rVec[p[2*i]],rVec[p[2*i+1]],d6);
 return val;
}
// Second computation of all objective terms. Use the cyclic model of
// the double Fano, recognize colours by comparing each of ten triples.
typedef struct {uint16_t a[42];} Obs;
static HSet P7;
static U temp;
static int tag[1024][7],isJ[1024],isSix[1<<20];
static void initobs(void){
 init(&P7,10);
 R(i,7)for(int j=-1;j<=1;j+=2)temp|=edge[i][(i+j+7)%7][(i+3*j+7)%7];
 assert(PC(temp)==14);all(temp,&P7,7);
 assert(P7.sz==120&&has(&P7,from("124 137 156 235 267 346 457 126 134 157 237 245 356 467")));
 R(hh,P7.mask+1)if(P7.p[hh]){
    U z=P7.p[hh]-1;
    isSix[z&1048575]=1;
    int i=z&1023;
    isJ[i]=1;
    R(k,7){
       int code=0;
       R(u,5)R(v,u)if(z&edge[u][v][k])code|=pair[u][v];
       tag[i][k]=code;
    }
 }
 // Map each 5-graph to one of its completions (not necessarily temp).
 R(hh,P7.mask+1)if(P7.p[hh]){
    U z=P7.p[hh]-1;int i=z&1023;
    int pm[7];
    R(k,7){
       int code=0;
       R(u,5)R(v,u)if(z&edge[u][v][k])code|=pair[u][v];
       pm[k]=-1;
       R(j,7)if(code==tag[i][j]){assert(pm[k]<0);pm[k]=j;}
       assert(pm[k]>=0);
    }
    U m=image(z,pm);assert(has(&P7,m));
    // The colour numbers here refer to this specific completion.
 }
}
static U completion[1024];
static void fill_completion(void){
 R(hh,P7.mask+1)if(P7.p[hh]){
   U z=P7.p[hh]-1;completion[z&1023]=z;
 }
}
static int known3[4][4][4];
static void initthree(void){
 R(i,4)R(j,4)R(k,4){
    int cnt=0,tot=0;
    R(x,3)if(i==3||i==x)R(y,3)if(j==3||j==y)R(z,3)if(k==3||k==z){tot++;cnt+=x!=y&&x!=z&&y!=z;}
    assert(9*cnt%tot==0);known3[i][j][k]=9*cnt/tot;
 }
}
static void observe(U g, Obs *dest){
 int a[42]={1},num7=0;a[1]=PC(g);
 R(m,256){
   int l=PC(m);
   if(l==4&&PC(g&span[m])==2){a[2]++;a[3]+=PC(g&span[255^m])==2;}
   if(l==6)a[7]+=isSix[compress(g,span[m])];
   if(l==7)num7+=has(&P7,compress(g,span[m]));
   if(l!=5)continue;
   int h=compress(g,span[m]);
   if(!isJ[h])continue;
   a[5]++;
   int c[3],n=0,zz=0;
   Bits(v,255^m){
      int code=0,k=0;
      Bits(j,m)Bits(i,m&((j&-j)-1)){
          if(g&edge[CT(v)][CT(i)][CT(j)])code|=1<<k;
          k++;
      }
      int y=7;
      R(t,7)if(code==tag[h][t])y=t;
      c[n++]=y;zz+=y<7;
   }
   int same=0;
   R(x,3)R(y,x)same+=c[x]==c[y]&&c[x]<7;
   a[26]+=zz;a[27]+=zz*(zz-1);a[28]+=same;
   if(g&span[255^m]){
      int hit=zz==3&&(completion[h]&edge[c[0]][c[1]][c[2]]);
      a[29]+=hit;a[30]+=zz<=1?12:zz==2?14*(same==0):49*hit;
   }
 }
 a[8]=num7;a[9]=num7*(num7-1);
 Bits(u,g){
   int j=CT(u);int root=B(aa[j])|B(bb[j])|B(cc[j]);
   int cols[8],ss=0,prod[4]={};
   Bits(v,255^root){
      int c=3,k=0;
      Bits(t,root){if(g&span[(root^(t&-t))|(v&-v)]){assert(c==3);c=k;}k++;}
      cols[CT(v)]=c;
      ss+=c!=3;prod[c]++;
   }
   a[10+ss]++;a[31]+=ss*(ss-1);a[37]+=ss;
   if(ss==5)a[32]+=prod[0]*prod[1]*prod[2];
   Bits(v,g&span[255^root]){
      int t=CT(v),i=cols[aa[t]],k=cols[bb[t]],l=cols[cc[t]];
      int cnt=known3[i][k][l];
      if(ss==5&&cnt==9)a[33]++;
      int rest=ss-(i!=3)-(k!=3)-(l!=3);
      a[35]+=cnt;a[38]+=rest*cnt;
      if(rest==2)a[36]+=cnt;
   }
 }
 R(j,42){assert(a[j]>=0&&a[j]<=65535);dest->a[j]=a[j];}
}
int main(int argc,char**argv){
 assert(argc==2);fitinit(0,1,sz,ppp,mm);sixth(1,rootlist,cuts);
 initobs();fill_completion();initthree();
 const int n=5704357;
 U *gs=malloc(n*8UL);Obs *os=malloc(n*sizeof(Obs));
 fp=fopen(argv[1],"rb");assert(gs&&os&&fp&&fread(gs,8,n,fp)==n&&fgetc(fp)==EOF);fclose(fp);
 #pragma omp parallel for schedule(dynamic,2048)
 R(i,n)observe(gs[i],os+i);
 char file[2048];
 while(scanf("%2047s",file)==1){
   assert(scanf("%d",&delta)==1&&delta>=0&&delta<=630);
   low_check=strcmp(file,"certs/low.cert")==0;
   shift_check=strcmp(file,"certs/high.cert")==0 || strcmp(file,"certs/hshift.cert")==0;
   fp=fopen(file,"r");assert(fp);get_data(1);fclose(fp);assert(num==1&&den==4&&Q==100000000000LL);
   int idx[42],nn=0;I coeff[42];
   R(j,42){
      I h;assert(scanf("%lld",&h)==1&&llabs(h)<100000000000000LL);
      if(h){idx[nn]=j;coeff[nn++]=h;}
   }
   Wide maxval=-((Wide)1<<120);
   #pragma omp parallel
   {
     Wide cur=-((Wide)1<<120);
     #pragma omp for schedule(dynamic,1024)
     R(i,n){
       Wide sum=test(gs[i]);
       R(j,nn)sum+=(Wide)os[i].a[idx[j]]*coeff[j];
       if(sum>cur)cur=sum;
     }
     #pragma omp critical
     {if(cur>maxval)maxval=cur;}
   }
   assert(maxval<0&&maxval>INT64_MIN);
   printf("C audit %s %d classes max upper %lld / %lld\n",file,n,(I)maxval,Q);fflush(stdout);
 }
}
