// For every sorted colour layout examine every feasible labelled tail graph
// before the root profile is grouped. The target is read from its permutation orbit.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace std;
int bit(int i,int j){return 1<<(max(i,j)*(max(i,j)-1)/2+min(i,j));}
int rule(int i,int j){return i==j?-1:(i<5&&j<5&&(abs(i-j)==1||abs(i-j)==4));}
int main(int argc,char**argv){
    if(argc!=2)return 1;int hit[32768]={},fact[6]={1,1,2,6,24,120};array<int,6> p{0,1,2,3,4,5};
    do{int g=0;for(int k=0;k<5;k++)g|=bit(p[k],p[(k+1)%5]);hit[g]=1;}while(next_permutation(p.begin(),p.end()));
    using Key=array<int,12>;using Val=array<int,8>;map<Key,Val> rows;
    for(int id=0;id<7776;id++){
        int tail=id;array<int,5> c;for(auto &v:c){v=tail%6;tail/=6;}if(!is_sorted(c.begin(),c.end()))continue;
        Key k{};for(auto i:c)k[i]++;int mult=120;for(int i=0;i<6;i++)mult/=fact[k[i]];
        int cross=0,correct=0;for(int i=0;i<5;i++)for(int j=0;j<i;j++){
            int t=rule(c[i],c[j]);if(t>=0)cross|=bit(i,j);if(t==1)correct|=bit(i,j);}
        for(int h=0;h<32;h++){
            auto key=k;array<int,6> repaired{};for(int j=0;j<5;j++){
                key[6+c[j]]+=h>>j&1;for(int t=0;t<6;t++){
                    int v=rule(c[j],t);if(v<0?(h>>j&1):v)repaired[t]|=1<<j;}
            }
            Val val{mult,0,1,1,1,1,1,1};for(int g=0;g<1024;g++)if((g&cross)==correct){
                int f=hit[g|(h<<10)];val[1]=max(val[1],f);for(int t=0;t<6;t++)val[t+2]=min(val[t+2],hit[g|(repaired[t]<<10)]-f);
            }
            if(all_of(val.begin()+1,val.end(),[](int v){return !v;}))continue;
            if(rows.count(key)){auto& v=rows.at(key);if(!equal(val.begin()+1,val.end(),v.begin()+1))throw runtime_error("bad orbit");v[0]+=mult;}
            else rows[key]=val;
        }
    }
    ifstream in(argv[1]);map<Key,Val> expected;Key k;Val v;while(in>>k[0]){
        for(int i=1;i<12;i++)in>>k[i];for(int &i:v)in>>i;if(!expected.emplace(k,v).second)return 2;}
    if(rows!=expected||rows.size()!=224)throw runtime_error("signed root data differ");
    cout<<"Rebuilt all 224 signed terms from actual labelled graphs.\n";return 0;
}
