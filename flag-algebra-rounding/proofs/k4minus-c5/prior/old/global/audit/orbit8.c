#define main base_main
#include "families8.c"
#undef main
static U pm[8][8];
static U canonical(U g){
 if(!g)return 0;
 U key[8];int v[8];
 R(i,8){
  U x=(U)PC(g&touch[i])<<32;
  R(j,8)x+=B(4*PC(g&pm[i][j]));
  int z=i;
  while(z&&key[z-1]>x){key[z]=key[z-1];v[z]=v[z-1];z--;}
  key[z]=x;v[z]=i;
 }
 int tie=0;
 R(i,8){maps[v[i]]=i;if(i&&key[i]==key[i-1])tie=1;}
 if(!tie)return image(g,maps);
 for(int i=0,j;i<8;i=j){
  L m=B(v[i]);j=i+1;
  while(j<8&&key[j]==key[i])m|=B(v[j++]);
  for(int k=i;k<j;k++)eligible[k]=m;
 }
 best=~(U)0;canon2(g,0,255);return best;
}
static HSet forced,paircanon,all8;
static int mult[1024];
static U lex(U g){
 U out=0;int q=0;
 R(i,8)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++,q++)if(g&edge[i][j][k])out|=B(q);
 return out;
}
int main(int argc,char **argv){
 assert(argc==2&&(!strcmp(argv[1],"L")||!strcmp(argv[1],"D")));
 int d=argv[1][0]=='D';
 setup();
 R(i,8)R(j,8)if(i!=j)pm[i][j]=touch[i]&touch[j];
 init(&forced,10);init(&paircanon,10);
 R(i,contact.mask+1)if(contact.p[i])put(&forced,canonical(contact.p[i]-1));
 assert(forced.sz==13);
 R(id,46656){
  U g=0;int c[8]={0,1},z=id;for(int j=2;j<8;j++){c[j]=z%6;z/=6;}
  R(k,8)R(j,k)R(i,j)if(i==0&&j==1?c[k]<=1:!!(Y & edge[c[i]][c[j]][c[k]]))g|=edge[i][j][k];
  assert(goodK(g,8)&&!has(&Ds,g));
  U b=canonical(g);put(&forced,b);put(&paircanon,b);
 }


 printf("contact union %d marked %d\n",forced.sz,paircanon.sz);
 assert(forced.sz==93&&paircanon.sz==90);
 init(&all8,d?24:24);
 FILE *f=fopen(d?"D8.bin":"L8.bin","rb"),*w=fopen(d?"D.unq":"L.unq","wb");assert(f&&w);
 U g;int N=0,cnt=0,hist[30]={0};
 while(fread(&g,8,1,f)){
  U b=canonical(g);
  if(d&&has(&forced,b)){mult[slot(&forced,b)]++;cnt++;}
  if(!has(&all8,b)){
    put(&all8,b);hist[PC(b)]++;assert(fwrite(&b,8,1,w)==1);
  }
  ++N;
 }
 assert(feof(f));fclose(f);assert(fclose(w)==0);
 printf("%s %d records %d orbits %d contacts total, time %.3f\n",argv[1],N,all8.sz,cnt,clock()/(double)CLOCKS_PER_SEC);
 R(i,30)if(hist[i])printf("%d %d\n",i,hist[i]);
 if(d){
  assert(cnt==294);
  w=fopen("contacts.tsv","w");assert(w);fprintf(w,"colex_hex\tlex_hex\tY\tpair\tmultiplicity\n");
  R(i,1024)if(forced.p[i]){
   U b=forced.p[i]-1;assert(mult[i]>0);
   fprintf(w,"%014llx\t%014llx\t%d\t%d\t%d\n",(unsigned long long)b,(unsigned long long)lex(b),has(&contact,b),has(&paircanon,b),mult[i]);
  }assert(fclose(w)==0);
 }
 return 0;
}
