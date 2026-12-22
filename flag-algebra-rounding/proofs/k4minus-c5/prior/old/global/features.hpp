namespace stat8 {
using U=uint64_t;using S=array<int,3>;
int pc(U n){return __builtin_popcountll(n);}
int low(U a){return __builtin_ctzll(a);}
int pairid(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int tri(int i,int j,int k){if(i>j)swap(i,j);if(j>k)swap(j,k);if(i>j)swap(i,j);return k*(k-1)*(k-2)/6+pairid(i,j);}
S triples[56];U sub[256],view[8][8];int links_back[8][8][64];vector<int> sets[9];
uint8_t fig5[1024],fig6[1<<20],links5[1024];unordered_set<U> fig7;
const int width=25;
void prep(){
 for(int mask=0;mask<256;mask++)sets[pc(mask)].push_back(mask);
 for(int k=0;k<8;k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++){
  U t=1ULL<<tri(i,j,k);
  triples[tri(i,j,k)]={i,j,k};
  for(int m=0;m<256;m++)if((m>>i&1)&&(m>>j&1)&&(m>>k&1))sub[m]|=t;
  for(int y:{i,j,k})for(int x:{i,j,k})if(x!=y)view[x][y]|=t;
 }
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)if(i!=j)for(int v=0;v<64;v++){
    int code=v;for(int k=0;k<8;k++)if(k!=i&&k!=j){if(code&1)links_back[i][j][v]|=1<<k;code>>=1;}
 }
 int p[7]={0,1,2,3,4,5,6};
 do{
   U h=0;for(string w:{"124","137","156","235","267","346","457","126","134","157","237","245","356","467"})h|=1ULL<<tri(p[w[0]-'1'],p[w[1]-'1'],p[w[2]-'1']);
   fig7.insert(h);fig6[h&((1<<20)-1)]=1;fig5[h&1023]=1;
 }while(next_permutation(p,p+7));
 cerr<<fig7.size()<<" "<<count(fig6,fig6+(1<<20),1)<<" "<<count(fig5,fig5+1024,1)<<endl;
 for(int g=0;g<1024;g++){
   if(pc(g)==4&&!fig5[g])links5[g]=1;
 }
}
struct Row{int z[width]{};};
Row eval(U g){
 Row out; auto &v=out.z;
 v[0]=pc(g);
 for(int i:sets[4]){
    int a=pc(g&sub[i]),b=pc(g&sub[255^i]);
    if(a==2){v[1]++;v[2]+=(b==2);v[3]+=(b==1);}
 }
 for(int i:sets[5]){
   int k=pack(g,sub[i]);
   v[4]+=fig5[k];v[5]+=links5[k];
 }
 for(int i:sets[6]){
   int k=pack(g,sub[i]);v[6]+=fig6[k];
 }
 for(int i:sets[7]){
   int k=pc(g&sub[i]);if(k==14&&fig7.count(pack(g,sub[i]))){v[7]++;int s=0;int a=low(255^i);for(int j=0;j<8;j++)if(j!=a){U z=sub[255^(1<<j)]&g; if(pc(z)==14&&fig7.count(pack(z,sub[255^(1<<j)])))s++;}v[8]+=s;}
 }
 int link[8][8]{};
 for(int i=0;i<8;i++)for(int j=0;j<i;j++)link[i][j]=link[j][i]=links_back[i][j][pack(g,view[i][j])];
 for(U f=g;f;f&=f-1){
   auto [i,j,k]=triples[low(f)];int e=(1<<i)|(1<<j)|(1<<k);
   int a=link[j][k]&~e,b=link[i][k]&~e,c=link[i][j]&~e;
   assert(!(a&b)&&!(b&c)&&!(c&a));
   int p=pc(a),q=pc(b),r=pc(c),s=p+q+r;
   v[9+s]++;
   v[15]+=p*q*r;
   U tr=(sub[a|b|c]&~(sub[a|b]|sub[b|c]|sub[c|a]));
   v[16]+=pc(tr&g);
   v[17]+=pc(sub[a|b|c]&g);
   v[18]+=pc((sub[a]|sub[b]|sub[c])&g);
   v[19]+=p*(p-1)+q*(q-1)+r*(r-1);
   v[20]+=p*q+q*r+p*r;
   v[21]+=p*(p-1)*(p-2)+q*(q-1)*(q-2)+r*(r-1)*(r-2);
   v[22]+=s*(s-1)*(s-2);
   int t=p*(p-1)+q*(q-1)+r*(r-1);
   v[23]+=(5-s)*t;
   v[24]+=(5-s)*p*q*r;
 }
 return out;
}

}
