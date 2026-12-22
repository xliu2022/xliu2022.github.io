#include <bits/stdc++.h>
using namespace std;
using A=array<int,6>;using B=array<int,3>;using Q=array<int,4>;
vector<A> perm;vector<B> cp;int sub[64],edge[6][6][6],tr[20],bitno[64];
int pw[7]={1,3,9,27,81,243,729},dim[7]={0,0,0,1,4,10,20};
A col[729];
vector<int> legal;int code[1<<20];
int bits(int g){return __builtin_popcount(g);}
int ctz(int g){return __builtin_ctz(g);}
bool valid(int g){
 for(int i=0;i<64;i++)if((bits(i)==4||bits(i)==5)&&(bits(sub[i]&g)>2*bits(i)-6))return false;
 return true;
}
int defect[243][1024],fr[81][16];int kinds[729][20];int nc[729][6];int flag4[81][16];
int rootid[729][3];
int kind(int a,int b,int c){return a==b&&b==c?0:(a!=b&&b!=c&&a!=c?2:1);}
int decode(int t,int k){int a=0;for(;t;t&=t-1)a|=1<<col[k][ctz(t)];return bits(a)-1;}
void init(){
 int t=0;for(int k=0;k<6;k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++){
   int m=(1<<i)|(1<<j)|(1<<k);tr[t]=m;bitno[m]=t;
   for(int u=0;u<64;u++)if((m&u)==m)sub[u]|=1<<t;
   t++;
 }
 for(int g=0;g<1<<20;g++)if(valid(g)){code[g]=legal.size();legal.push_back(g);}
 assert(legal.size()==29128);
 A p={0,1,2,3,4,5};do{perm.push_back(p);}while(next_permutation(p.begin(),p.end()));
 B a={0,1,2};do{cp.push_back(a);}while(next_permutation(a.begin(),a.end()));
 for(int c=0;c<729;c++){
   for(int i=0;i<6;i++)col[c][i]=(c/pw[i])%3;
   for(int i=0;i<20;i++)kinds[c][i]=decode(tr[i],c);
   if(c<243)for(int g=0;g<1024;g++)for(int i=0;i<10;i++)
      if((kinds[c][i]==1&&(g>>i&1))||(kinds[c][i]==2&&!(g>>i&1)))defect[c][g]|=1<<i;
 }
}
int im(int g,A p){
 int h=0;for(int u=g;u;u&=u-1){
    int b=0;for(int v=tr[ctz(u)];v;v&=v-1)b|=1<<p[ctz(v)];
    h|=1<<bitno[b];
 }
 return h;
}
int repl(int c,A p,B q,int n){
 int out=0;for(int i=0;i<n;i++)out+=pw[p[i]]*q[col[c][i]];return out;
}
int key(int g,int c,int n){return (c%pw[n]<<dim[n])+(g&((1<<dim[n])-1));}
int canonical(int g,int c,int n,int r,bool fix0=false,bool colPerm=false){
 A p={0,1,2,3,4,5};int ans=INT_MAX;
 do{
    int h=im(g,p);
    for(auto q:cp){
       ans=min(ans,key(h,repl(c,p,q,n),n));
       if(!colPerm)break;
    }
 }while(next_permutation(p.begin()+r,p.begin()+n));
 return ans;
}
vector<map<int,int>> flags;
vector<int> typ;
int mapid(map<int,int>&m,int id){auto it=m.find(id);if(it!=m.end())return it->second;int b=m.size();m[id]=b;return b;}
map<int,int> typeidx,lin;
vector<array<int,7>> rows;
int bid(int r,int p){
 int k=mapid(typeidx,(r<<18)+p);
 if(k==int(flags.size())){flags.emplace_back();typ.push_back(r);}
 return k;
}
int block(int g,int c,int r){
 if(r==0)return 0;
 if(r==2)return (c%9==0||c%9==3)?(1+(c%9==3)):-1;
 return fr[c%81][g&15];
}
void setblocks(){
 bid(0,0);bid(2,0);bid(2,3);
 for(int c=0;c<81;c++)for(int g=0;g<16;g++)if(bits(g)<=2){
    int a=key(g,c,4);fr[c][g]=(canonical(g,c,4,0,false,true)==a?bid(4,a):-1);
    flag4[c][g]=canonical(g,c,4,1);
 }
}
int twoswap[1<<20],colorswap[729],flags1[3][243][1024];
void pack(){
 A p={0,1,2,3,4,5};B q={0,1,2};
 swap(p[4],p[5]);
 for(int g:legal)twoswap[g]=im(g,p);
 for(int c=0;c<729;c++)colorswap[c]=repl(c,p,q,6);
 for(int r:{0,2,4})for(int c=0;c<pw[3+r/2];c++)for(int g=0;g<1<<dim[3+r/2];g++)if(valid(g)){
   int k=block(g,c,r);if(k<0)continue;
   int f=canonical(g,c,3+r/2,r);
   if(!(defect[c][g]&((1<<dim[3+r/2])-1)))flags1[r/2][c][g]=-1;
   else flags1[r/2][c][g]=mapid(flags[k],f);
 }
}
int evalflag(int g,int c,int r){
 int n=3+r/2;return flags1[r/2][c%pw[n]][g&((1<<dim[n])-1)];
}
int main(int argc,char**argv){
 init();setblocks();pack();
 vector<vector<char>> used(legal.size(),vector<char>(729));
 vector<int> cols; for(int c=0;c<729;c++)if(col[c][0]==0&&col[c][1]<=1)cols.push_back(c);
 int count=0;vector<array<int,5>> terms;
 int low[7]={};low[0]=301;low[2]=354;low[4]=532;
 for(int g:legal)for(int c:cols)if(!used[code[g]][c]){
    int b=0,m=0,t=0,bT=0,mT=0;
    for(int j=0;j<20;j++){
       bool bb=kinds[c][j]==1&&(g>>j&1),mm=kinds[c][j]==2&&!(g>>j&1),tt=kinds[c][j]==2&&(g>>j&1);
       int k=bitno[63^tr[j]];int z=kinds[c][k]==2&&(g>>k&1);
       b+=bb;m+=mm;t+=tt;bT+=bb*z;mT+=mm*z;
    }
    map<array<int,3>,int> a;
    for(A p:perm){
      int h=im(g,p);
      for(B q:cp){
        int d=repl(c,p,q,6);used[code[h]][d]=1;
        if(!b&&!m)continue;
        if(d%3==0&&(defect[d%81][h&15]&15)){
           int val=flag4[d%81][h&15];
           int hit=(h>>bitno[49])&1;
           int w=kind(0,col[d][4],col[d][5])==2,extra=kind(1,col[d][4],col[d][5])==2;
           int cat=mapid(lin,val);
           a[{-1,cat,1}]++;a[{-1,cat,2}]+=hit;a[{-1,cat,3}]+=hit*(w-extra);
        }
        for(int r:{0,2,4}){
           int k=block(h,d,r);if(k<0)continue;
           int x=evalflag(h,d,r);if(x<0)continue;
           int y;
           if(r==4)y=evalflag(twoswap[h],colorswap[d],r);
           else{
             A w=r==0?A{3,4,5,0,1,2}:A{0,1,4,5,2,3};
             y=evalflag(im(h,w),repl(d,w,{0,1,2},6),r);
           }
           if(y>=0)a[{k,min(x,y),max(x,y)}]++;
        }
      }
    }
    if(!b&&!m)continue;
    rows.push_back({g,c,b,m,t,bT,mT});
    for(auto [v,w]:a)if(w)terms.push_back({count,v[0],v[1],v[2],w});
    count++;
 }
 assert(count==5948&&flags.size()==21&&lin.size()==56);
 for(auto&r:used)for(bool seen:r)assert(seen);
 cerr<<count<<" rows "<<lin.size()<<" degree classes "<<flags.size()<<" blocks "<<terms.size()<<" terms"<<endl;
 for(auto &l:flags)cerr<<l.size()<<" ";cerr<<endl;
 ofstream o("blocks.txt");for(auto &l:flags)o<<l.size()<<" ";o<<endl<<lin.size()<<endl;
 ofstream f("hosts.bin",ios::binary);f.write((char*)rows.data(),rows.size()*sizeof(rows[0]));
 ofstream p("matrix.bin",ios::binary);p.write((char*)terms.data(),terms.size()*sizeof(terms[0]));
 return 0;
}
