// Complete all 64 transversal choices in the six double cells of an F seed.
// The Walsh transform evaluates every one of the 2^21 probe words for each choice.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;
int bit(int i,int j){return 1<<(j*(j-1)/2+i);}
void walsh(int *v,int n){
    for(int h=1;h<n;h*=2) for(int b=0;b<n;b+=2*h) for(int j=0;j<h;j++){
        int x=v[b+j],y=v[b+h+j];v[b+j]=x+y;v[b+h+j]=x-y;
    }
}
int main(int argc,char**argv){
    assert(argc==4);ifstream in(argv[1]),f(argv[2],ios::binary);
    int n;in>>n;assert(n==27);array<string,27>B;for(auto&s:B)in>>s;
    array<unsigned char,32768> lut;f.read((char*)lut.data(),lut.size());assert(f);
    array<int,15> singles{3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    array<array<int,2>,6> pairs{{{0,24},{1,4},{2,5},{6,17},{9,11},{19,20}}};
    array<array<int,10>,64> results{};
    #pragma omp parallel for schedule(dynamic,1)
    for(int selector=0;selector<64;selector++){
        array<int,21>S;
        copy(singles.begin(),singles.end(),S.begin());
        for(int a=0;a<6;a++)S[a+15]=pairs[a][(selector>>a)&1];
        const int N=1<<21;
        vector<int> v(N);
        for(int a=0;a<21;a++)for(int b=a+1;b<21;b++)for(int c=b+1;c<21;c++)
        for(int d=c+1;d<21;d++)for(int e=d+1;e<21;e++){
            array<int,5> t{a,b,c,d,e};int base=0,weight=1;
            for(int j=0;j<5;j++){
                if(t[j]>=15)weight*=2;
                for(int i=0;i<j;i++)if(B[S[t[i]]][S[t[j]]]=='1')base|=bit(i,j);
            }
            array<int,32> terms,masks{};for(int m=0;m<32;m++){
                terms[m]=!!(lut[base+(m<<10)]&2);
                if(m)masks[m]=masks[m&(m-1)]|(1<<t[__builtin_ctz(m)]);
            }
            walsh(terms.data(),32);
            for(int m=0;m<32;m++)v[masks[m]]+=weight*terms[m];
        }
        walsh(v.data(),N);
        set<int> standard{0,N-1};array<int,29> row{},own{};
        for(int i=0;i<27;i++){
            for(int j=0;j<21;j++){
                if(B[i][S[j]]=='1')row[i]|=1<<j;
                if(i==S[j])own[i]=1<<j;
            }
            standard.insert(row[i]);standard.insert(row[i]|own[i]);
        }
        row[28]=N-1;assert(standard.size()==50);
        int positive=10000000,zeros=0,lim=0;
        for(int m=0;m<N;m++){
            assert(v[m]>=0 && v[m]%32==0);
            if(v[m]==0){zeros++;assert(standard.count(m));}
            else if(v[m]/32<positive){positive=v[m]/32;lim=m;}
        }
        assert(zeros==50);
        array<int,3> low{1000000,1000000,1000000}, low_avoid=low;
        for(int i=0;i<27;i++)for(int j=i+1;j<29;j++){
            int cls=max(0,j-26),bad=(j<27?B[i][j]=='0':j==27);
            array<int,4> ns{};int avoid=0;
            for(int a=0;a<21;a++)for(int b=a+1;b<21;b++)for(int c=b+1;c<21;c++)for(int d=c+1;d<21;d++){
                array<int,4> t{a,b,c,d};int core=bad<<14,wi=1,hit_i=0,hit_j=0;
                for(int h=0;h<4;h++){
                    if(t[h]>=15)wi*=2;
                    for(int l=0;l<h;l++)if(B[S[t[l]]][S[t[h]]]=='1')core|=bit(l,h);
                    if((row[i]>>t[h])&1)core|=bit(h,4);
                    if((row[j]>>t[h])&1)core|=bit(h,5);
                    if(S[t[h]]==i)hit_i=bit(h,4);
                    if(S[t[h]]==j)hit_j=bit(h,5);
                }
                for(int h=0;h<4;h++)if(lut[core|((h&1)?hit_i:0)|((h&2)?hit_j:0)]&2)ns[h]+=wi;
                if(!hit_i&&!hit_j&&(lut[core]&2))avoid+=wi;
            }
            low[cls]=min(low[cls],*min_element(ns.begin(),ns.end()));
            low_avoid[cls]=min(low_avoid[cls],avoid);
        }
        results[selector]={selector,positive,lim,zeros,low[0],low[1],low[2],low_avoid[0],low_avoid[1],low_avoid[2]};
    }
    ofstream out(argv[3]);for(const auto&r:results){for(auto val:r)out<<val<<' ';out<<'\n';}assert(out.good());
}
