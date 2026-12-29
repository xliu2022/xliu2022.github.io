// Independent degree- and neighbourhood-based count.
// No vertex bit masks, graph class tables or isomorphism library are used.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using V=vector<int>;
bool edge[9][9];
bool adj(int i,int j){return i!=j&&(i/5==j/5||i%5==j%5);}
int degree(int i,const V& a){int d=0;for(int j:a)d+=edge[i][j];return d;}
bool clique(const V& a){for(int i:a)if(degree(i,a)+1!=(int)a.size())return false;return true;}
int penalty(const V& r,const V& s){
 V hi,lo;
 for(int a:r){int d=degree(a,r);if(d==4)hi.push_back(a);else if(d==3)lo.push_back(a);else return 0;}
 if(hi.size()!=3||!clique(hi))return 0;
 V base=hi,tail;
 for(int a:lo){int k=degree(a,hi);if(k==3)base.push_back(a);else if(k==1)tail.push_back(a);else return 0;}
 if(base.size()!=4||!clique(tail))return 0;
 for(int a:hi)for(int b:tail)if(edge[a][b])base.push_back(b);
 assert(base.size()==7);
 int t[7]={0,1,2,3,5,6,7};
 for(int a=0;a<7;a++)for(int b=0;b<7;b++)assert(edge[base[a]][base[b]]==adj(t[a],t[b]));
 V labels;
 for(int a:s){
    for(int k=0;k<10;k++){
       bool ok=true;for(int l=0;l<7;l++)if(edge[a][base[l]]!=adj(k,t[l]))ok=false;
       if(ok)labels.push_back(k);
    }
 }
 if(labels.size()<2)return 1;
 return 2*(adj(labels[0],labels[1])!=edge[s[0]][s[1]]);
}
int main(){
 V fives,sixes,sevens;
 V sub[512];
 for(int m=0;m<512;m++){
    for(int j=0;j<9;j++)if(m>>j&1)sub[m].push_back(j);
    if(sub[m].size()==5)fives.push_back(m);
    if(sub[m].size()==6)sixes.push_back(m);
    if(sub[m].size()==7)sevens.push_back(m);
 }
 int nz=0;
 for(int v=0;v<32768;v++){
    int q=0;
    for(int i=0;i<9;i++)for(int j=0;j<i;j++){
       bool x;
       if(i>=7)x=(v>>q++)&1;
       else x=i<4||j>=4||i==j+4;
       edge[i][j]=edge[j][i]=x;
    }
    assert(q==15);
    int bad=0;
    for(int m:sevens)bad+=penalty(sub[m],sub[511-m]);
    nz+=(bad>0);
    int paw=0,near=0,tri=0;
    for(int m:fives){
       auto &a=sub[m];
       array<int,5> d;
       for(int k=0;k<5;k++)d[k]=degree(a[k],a);
       sort(d.begin(),d.end());
       paw+=(d==array<int,5>{0,1,2,2,3});
       near+=(d==array<int,5>{2,3,3,4,4});
    }
    for(int m:sixes){
       auto &a=sub[m];
       bool all=true;for(int k:a)if(degree(k,a)!=2)all=false;
       if(!all)continue;
       V t;
       for(int k:a)if(edge[a[0]][k])t.push_back(k);
       tri+=edge[t[0]][t[1]];
    }
    assert(bad<=4*paw+6*near+6*tri);
 }
 assert(nz==32668);
 cout<<"Independent nine-vertex count passed, "<<nz<<" extensions with positive cost.\n";
}
