#define main pre_main
#include "pre.cpp"
#undef main
int main(){
 init();
 map<int,int> table;
 int id[243][1024]{};
 for(int c=0;c<243;c++)for(int g=0;g<1024;g++)if(defect[c][g]&&valid(g)){
    int m=key(g,c,5);
    if(table.count(m))continue;
    int t=table.size()+1;
    for(A p:perm)if(p[5]==5)for(B q:cp)if(q[0]==0)table[key(im(g,p),repl(c,p,q,5),5)]=t;
 }
 map<int,int> ci;
 for(int c=0;c<243;c++)for(int g=0;g<1024;g++)if(defect[c][g]&&valid(g))
    id[c][g]=mapid(ci,table.at(key(g,c,5)))+1;
 ifstream f("hosts.bin",ios::binary);array<int,7> a;
 ofstream fo("size.bin",ios::binary);int n=0;
 while(f.read((char*)a.data(),28)){
    int tally=0;
    for(int omit=0;omit<6;omit++){
       A p={0,1,2,3,4,5};swap(p[5],p[omit]);int z=im(a[0],p)&1023;
       for(B q:cp){
          int d=repl(a[1],p,q,6);
          int t=id[d%243][z];
          if(t){tally+=3*(d/243==0)-1;array<int,3> u={n,t-1,d/243==0};fo.write((char*)u.data(),12);}
       }
    }
    assert(tally==0);++n;
 }
 assert(n==5948&&ci.size()==387);
 cerr<<ci.size()<<" orbits, "<<n<<" hosts"<<endl;
}
