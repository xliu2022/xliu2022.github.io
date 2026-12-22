#define main pre_main
#include "pre.cpp"
#undef main
using R=array<int,8>;
int main(){
 init();
 ifstream f("hosts.bin",ios::binary);array<int,7> a;
 vector<R> all;
 int id=0;
 int mapx[2][8],len[2]{};
 for(int b=0;b<2;b++)for(int m=0;m<8;m++)if(bits(m)<=2-b)mapx[b][m]=len[b]++;
 while(f.read((char*)a.data(),28)){
    int g=a[0],c=a[1];
    int seen[2]{};
    for(A p:perm){
       int z=im(g,p);int b=z&1;
       // prescribed root colour pattern M=012, B=001
       for(B q:cp){
          int d=repl(c,p,q,6);
          if(d%27!=(b?9:21))continue;
          int t[3];for(int l=0;l<3;l++){
             int x=0;
             for(int k:{3,5,6})x=2*x+((z>>bitno[k|(1<<(l+3))])&1);
             assert(bits(x)<=2-b);
             t[l]=len[b]*col[d][3+l]+mapx[b][x];
          }
          int e=(z>>bitno[56])&1;
          all.push_back({id,b,t[0],t[1],t[2],e,0,0});seen[b]++;
       }
    }
    assert(seen[0]==a[3]*36&&seen[1]==a[2]*12);
    id++;
 }
 cerr<<id<<" total occurrences "<<all.size()<<endl;
 ofstream fo("defmarks.bin",ios::binary);
 for(auto r:all)fo.write((char*)r.data(),6*4);
}
