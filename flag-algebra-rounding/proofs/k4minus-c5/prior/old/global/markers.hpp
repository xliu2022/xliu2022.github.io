// Vertices on the five-point anchor are named using the five lowest
// positions of the double Fano. All choices are equivalent by symmetry.
namespace stat8 {
int color[1024][1024],edge7[7][7][7];
U withone[256][3];
void markers(){
 for(auto&row:color)fill(row,row+1024,-1);
 for(int m:sets[5]){
    int j=0;for(int v=0;v<8;v++)if(!(m>>v&1))withone[m][j++]=sub[m|(1<<v)]^sub[m];
 }
 for(string w:{"124","137","156","235","267","346","457","126","134","157","237","245","356","467"}){
    sort(w.begin(),w.end());
    do{edge7[w[0]-'1'][w[1]-'1'][w[2]-'1']=1;}while(next_permutation(w.begin(),w.end()));
 }
 // All maps from a labelled 5-point anchor to the 7-template. Check
 // the full colouring table, not just the isomorphism of the 5-graphs.
 int p[7]={0,1,2,3,4,5,6},seen[1024]{};
 do{
    int g=0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
        if(edge7[p[i]][p[j]][p[k]])g|=1<<tri(i,j,k);
    assert(fig5[g]);
    int t[7],perm[7];
    for(int h=0;h<7;h++){
       int r=0;
       for(int i=0;i<5;i++)for(int j=0;j<i;j++)if(edge7[h][p[i]][p[j]])r|=1<<pairid(i,j);
       t[h]=r;
       if(!seen[g]){assert(color[g][r]<0);color[g][r]=h;}
       perm[h]=color[g][r];assert(perm[h]>=0);
    }
    for(int i=0;i<7;i++)for(int j=0;j<i;j++){
       assert(t[i]!=t[j]);
       for(int k=0;k<j;k++)assert(edge7[i][j][k]==edge7[perm[i]][perm[j]][perm[k]]);
    }
    seen[g]++;
 }while(next_permutation(p,p+7));
 for(int g=0;g<1024;g++)assert(seen[g]==84*fig5[g]);
}
struct Mark{int z[16]{};};
Mark mark(U g){
 Mark r;auto&v=r.z;
 for(int m:sets[5]){
   int j=pack(g,sub[m]);if(!fig5[j])continue;
   int x[3],s=0;
   for(int a=0;a<3;a++){
     x[a]=color[j][pack(g,withone[m][a])];s+=(x[a]>=0);
   }
   int a=x[0],b=x[1],c=x[2],same=(a>=0&&a==b)+(a>=0&&a==c)+(b>=0&&b==c);
   int complete=s==3&&edge7[a][b][c];
   int count=(s==3?49*complete:(s==2?14*(!same):12));
   v[0]+=s;v[1]+=s*(s-1);v[2]+=same;
   if(g&sub[255^m]){v[3]+=complete;v[4]+=count;}
 }
 int link[8][8]{};
 for(int i=0;i<8;i++)for(int j=0;j<i;j++)link[i][j]=link[j][i]=links_back[i][j][pack(g,view[i][j])];
 for(U f=g;f;f&=f-1){
   auto [i,j,k]=triples[low(f)];int m=(1<<i)|(1<<j)|(1<<k);
   int a=link[j][k]&~m,b=link[i][k]&~m,c=link[i][j]&~m;
   int p=pc(a),q=pc(b),h=pc(c),s=p+q+h,w=a|b|c;
   U tr=sub[w]&~(sub[a|b]|sub[b|c]|sub[c|a]);
   v[5]+=s*(s-1);v[11]+=s;
   v[6]+=(s==5)*p*q*h;
   v[7]+=(s==5)*pc(tr&g);
   v[8]+=s*(s-1)*(s-2)*(s-3);
   for(U z=g&sub[m^255];z;z&=z-1){
     auto [d,e,l]=triples[low(z)];int vtx=(1<<d)|(1<<e)|(1<<l);
     if(pc(a&vtx)>1||pc(b&vtx)>1||pc(c&vtx)>1)continue;
     int hit=pc(vtx&w),coef=(hit<=1?2:hit==2?3:9);
     v[9]+=coef;v[12]+=pc(w&~vtx)*coef;
     if(pc(w&~vtx)==2)v[10]+=coef;
   }
 }
 return r;
}
}
