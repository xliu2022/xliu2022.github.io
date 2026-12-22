#include "basic.hpp"
struct V{int d;int move[7];};
struct U{int t;uint8_t map[7];};
V four[2401][16][4];
U five[16807][1024];
struct Row{int a,b,c;};
int nd=0,nm=0,ns=0;
void prep(){
 for(int c=0;c<pw[4];c++)for(int g=0;g<16;g++)if(bits(g)<=2)for(int i=0;i<4;i++)if(!four[c][g][i].d){
    
    int u=++nd;
    auto &r=four[c][g][i];
    for(int j=0;j<7;j++)if(j!=color[c][i]&&!r.move[j]){
       int y=++nm;
       for(auto p:ps[0][4])for(auto&q:aut){
          V &v=four[change(c,perm[p],q,4)][fast(g,p)][perm[p][i]];
          v.d=u;
          assert(!v.move[q[j]]||v.move[q[j]]==y);v.move[q[j]]=y;
       }
    }
 }
 for(int c=0;c<pw[5];c++)for(int g:small5)if(!five[c][g].t){
    bool defect=false;for(int e=0;e<10;e++)defect|=def(c,g,e);
    
    int u=++ns;
    // fixed five-place flag. symmetrise the seventh colour probability over its automorphisms.
    int root[7];iota(root,root+7,0);
    for(int pi:ps[0][5])if(fast(g,pi)==g)for(auto&q:aut)if(change(c,perm[pi],q,5)==c)for(int x=0;x<7;x++)root[x]=min(root[x],q[x]);
    for(auto p:ps[0][5])for(auto&q:aut){
       U &v=five[change(c,perm[p],q,5)][fast(g,p)];
       assert(!v.t||v.t==u);v.t=u;
       for(int x=0;x<7;x++)v.map[q[x]]=root[x];
    }
 }
 cerr<<nd<<" marked four-types "<<nm<<" moves "<<ns<<" five-types"<<endl;
}
struct L{int nod,mi;};
int main(){
 init();generate();prep();dump("hosts.bin",rows);
 vector<int> sample1(rows.size()*60*6),sample2(rows.size()*60*6),d(rows.size()*60),m(rows.size()*60*6),s(rows.size()*6*7);
 #pragma omp parallel for schedule(dynamic,512)
 for(int z=0;z<int(rows.size());z++){
   auto h=rows[z];int c=h.c,g=h.g,n=0,t=0;
   for(int a=0;a<64;a++)if(bits(a)==4||bits(a)==5){
      int p=swapmask[a],k=bits(a);
      int y=change(c,perm[p],aut[0],6),j=fast(g,p);
      int g0=j&((1<<dim[k])-1),c0=y%pw[k];auto&r=color[y];
      if(k==4){
         for(int l=0;l<4;l++){
            V &v=four[c0][g0][l];
            int hit=j>>pairt[l][4][5]&1;
            d[z*60+n]=hit?v.d:-v.d;
            int u=0;
            for(int b=0;b<7;b++)if(b!=r[l]){
               int dir=int(kind[r[l]][r[4]][r[5]]==1)-int(kind[b][r[4]][r[5]]==1);
               sample1[(z*60+n)*6+u]=(int(r[4]==b)-int(r[4]==r[l]))*v.move[b];
               sample2[(z*60+n)*6+u]=(int(r[5]==b)-int(r[5]==r[l]))*v.move[b];
               m[(z*60+n)*6+u++]=hit*dir*v.move[b];
            }
            n++;
         }
      }else{
         U &v=five[c0][g0];
         if(v.t)for(int b=0;b<7;b++)s[z*42+t*7+b]=((b==r[5])?1:-1)*(7*(v.t-1)+v.map[b]+1);
         t++;
      }
   }
   assert(n==60&&t==6);
 }
 dump("degree.bin",d);dump("move.bin",m);dump("left.bin",sample1);dump("right.bin",sample2);dump("size.bin",s);
}
