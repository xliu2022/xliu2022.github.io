// Test four-landmark recognisability after up to one changed probe bit.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char**argv){
    assert(argc==4||argc==5);ifstream f(argv[1]),c(argv[2],ios::binary);int n;f>>n;assert(n==27);
    array<string,27>B;for(auto&v:B)f>>v;array<unsigned char,32768>cls;c.read((char*)cls.data(),32768);assert(c);
    array<int,15>S{3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    array<vector<int>,29> centers;for(int i=0;i<27;i++){int word=0,own=0;for(int j=0;j<15;j++){word|=(B[i][S[j]]=='1')<<j;own|=(S[j]==i)<<j;}
        centers[i].push_back(word);if(own)centers[i].push_back(word|own);}centers[27]={0};centers[28]={32767};
    vector<array<int,4>> four;vector<int>bases;
    for(int a=0;a<15;a++)for(int b=a+1;b<15;b++)for(int c=b+1;c<15;c++)for(int d=c+1;d<15;d++){
        array<int,4>ix{a,b,c,d};four.push_back(ix);int g=0;for(int j=1;j<4;j++)for(int i=0;i<j;i++)g|=(B[S[ix[i]]][S[ix[j]]]=='1')<<(j*(j-1)/2+i);
        bases.push_back(g);
    }
    vector<int> words;array<vector<int>,29> compatible;vector<vector<unsigned char>> attached;
    int ambiguous=0,ambOrd=0,balls=0;
    for(int s=0;s<32768;s++){
        array<int,29>d;for(int i=0;i<29;i++){d[i]=30;for(int z:centers[i])d[i]=min(d[i],__builtin_popcount((unsigned)(s^z)));}
        int m=*min_element(d.begin(),d.end());if(m>1)continue;
        const vector<int> kept{433,528,532,596,604,1536,7202,9728,9736,9800};
        if(argc==5&&m==1&&find(kept.begin(),kept.end(),s)==kept.end())continue;
        int idx=words.size();words.push_back(s);balls+=m;
        for(int i=0;i<29;i++)if(d[i]==m)compatible[i].push_back(idx);
        ambiguous+=count(d.begin(),d.end(),m)>1;ambOrd+=count(d.begin(),d.begin()+27,m)>1;
        vector<unsigned char> at;for(auto ix:four){int t=0;for(int k=0;k<4;k++)t|=((s>>ix[k])&1)<<k;at.push_back(t);}
        attached.push_back(at);
    }
    int zero=0,systems=0,minPos=10000,examples=0;
    ofstream out(argv[3]);out<<"codes "<<words.size()<<" one "<<balls<<" tied "<<ambiguous<<" ordinary_ties "<<ambOrd<<"\n";
    for(int i=0;i<27;i++)for(int j=i+1;j<29;j++){
        int wrong=(j==28?0:j==27?1:B[i][j]=='0');int minOne=10000,none=0;
        for(int a:compatible[i])for(int b:compatible[j]){
            int h=0;for(size_t k=0;k<four.size();k++){
                int g=bases[k]+(attached[a][k]<<6)+(attached[b][k]<<10)+(wrong<<14);h+=!!(cls[g]&2);
            }
            minOne=min(minOne,h);
            if(!h){none++;if(examples++<15)out<<"example "<<i<<" "<<j<<" "<<words[a]<<" "<<words[b]<<" "<<wrong<<"\n";}
            else minPos=min(minPos,h);
        }
        if(argc==5)out<<"rule "<<i<<" "<<j<<" "<<minOne<<"\n";
        zero+=none;systems+=minOne==0;
    }
    out<<"rules_with_unwitnessed_pair "<<systems<<" unwitnessed_pairs "<<zero<<" smallest_positive "<<minPos<<"\n";
}
