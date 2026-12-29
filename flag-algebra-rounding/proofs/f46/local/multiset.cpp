// Independent proof of the orbit table by all permutations, no canonical form.
// Each nondecreasing 8-tuple over 28 positions has a unique combinadic rank.
#include <array>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <vector>
#include <iostream>
#include <fstream>
using namespace std;
int choose[36][9], edge[8][8], marks[28], isF[32768];
using word=array<int,8>;
int rank8(word t){
    sort(t.begin(),t.end());
    int r=0;
    for(int i=0;i<8;i++) r+=choose[t[i]+i][i+1];
    assert(0<=r && r<choose[35][8]);
    return r;
}
int bit(int a,int b){
    if(a>b)swap(a,b);
    return 1<<((b*(b-1))/2+a);
}
int main(int argc,char**argv){
    assert(argc==2);
    ifstream in(argv[1]);
    for(int i=0;i<=35;i++){
        choose[i][0]=1;
        for(int j=1;j<=8&&j<=i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
    }
    int n=0;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
        edge[i][j]=edge[j][i]=n;marks[n++]=(1<<i)|(1<<j);
    }
    array<int,6>a{0,1,2,3,4,5};
    do{
        int g=0;
        for(int t:{1,2,3,13,15,45})g|=bit(a[t/10],a[t%10]);
        isF[g]=1;
    }while(next_permutation(a.begin(),a.end()));
    const int size=choose[35][8];
    assert(size==23535820);
    vector<uint16_t>index(size,65535);
    vector<array<int,28>> perm;
    word p{0,1,2,3,4,5,6,7};
    do{
        array<int,28> q{};
        for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)q[edge[i][j]]=edge[p[i]][p[j]];
        perm.push_back(q);
    }while(next_permutation(p.begin(),p.end()));
    assert(perm.size()==40320);
    int seen=0;
    for(int h=0;h<1806;h++){
        word m;
        for(int&v:m){in>>v;assert(in&&0<=v&&v<28);}
        long long A;int B,C,H;
        in>>A>>B>>C>>H;assert(in);
        int o=0;
        for(auto const&q:perm){
            word s;
            for(int i=0;i<8;i++)s[i]=q[m[i]];
            auto&r=index[rank8(s)];
            if(r==65535){r=h;o++;}
            else assert(r==h);
        }
        seen+=o;
        long long mult=40320;
        int repeat[28]{};
        for(int i:m)mult/=++repeat[i];
        assert(mult*o==A);
        int b=0,c=0,t=0;
        for(int i=0;i<8;i++)for(int j=0;j<i;j++){
            int u[6],k=0,d=0,mask=0;
            for(int l=0;l<8;l++)if(l!=i&&l!=j){int y=m[l];mask|=1<<y;u[k++]=y;}
            if(__builtin_popcount(mask)>1)b++;
            if(__builtin_popcount(mask)!=6)continue;
            for(int z=0;z<6;z++)for(int r=0;r<z;r++)
                if(marks[u[r]]&marks[u[z]])d|=bit(z,r);
            if(isF[d]){c++;t+=m[i]==m[j];}
        }
        assert(b==B&&c==C&&t==H);
    }
    assert(seen==size);
    for(int h=0;h<197;h++){
        word t;
        for(int i=0;i<6;i++){in>>t[i];assert(in&&0<=t[i]&&t[i]<28);}
        for(int a=0;a<28;a++)for(int b=0;b<28;b++){
            int v;in>>v;assert(in);
            t[6]=a;t[7]=b;
            assert(index[rank8(t)]==v);
        }
    }
    int remaining;
    assert(!(in>>remaining));
    cout<<"All "<<seen<<" monomials covered once, checked "<<197*28*28<<" products."<<endl;
}
