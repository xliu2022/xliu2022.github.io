// Cross-check independent sampling by canonicalizing each labelled six-graph
// by every permutation, then choosing a deleted edge in each host.
#include <array>
#include <vector>
#include <algorithm>
#include <fstream>
#include <cassert>
#include <iostream>
#include <cstdint>
using namespace std;
int index2(int i,int j){return max(i,j)*(max(i,j)-1)/2+min(i,j);}
int main(int argc,char**argv){
    assert(argc==3);
    constexpr int size=1<<15;
    array<int,size> best;
    for(int i=0;i<size;i++)best[i]=i;
    int a[6]={0,1,2,3,4,5},loc[15];
    do{
        for(int i=0;i<6;i++)for(int j=0;j<i;j++)
            loc[index2(i,j)]=1<<index2(a[i],a[j]);
        int v[size]={};
        for(int i=1;i<size;i++){
            v[i]=v[i&(i-1)]|loc[__builtin_ctz(i)];
            best[i]=min(best[i],v[i]);
        }
    }while(next_permutation(a,a+6));
    int ids[size],n=0;
    for(int i=0;i<size;i++)ids[i]=(best[i]==i?n++:ids[best[i]]);
    assert(n==156);
    ifstream in(argv[1]);ofstream out(argv[2],ios::binary);
    string t;int seen=0;
    while(in>>t){
        assert(t.size()==6&&t[0]==71);
        unsigned G=0;
        for(int j=27;j>=0;j--)G=2*G+(((t[j/6+1]-63)>>(5-j%6))&1);
        int16_t c[2][156]{};
        for(int r=0;r<8;r++)for(int s=0;s<r;s++){
            int m=0,k=0;
            for(int i=0;i<8;i++)if(i!=s&&i!=r)for(int j=0;j<i;j++)if(j!=s&&j!=r)
                m|=((G>>index2(i,j))&1)<<k++;
            assert(k==15);
            c[G>>index2(r,s)&1][ids[m]]++;
        }
        out.write((char*)c,sizeof c);++seen;
    }
    assert(seen==12346&&out);
}
