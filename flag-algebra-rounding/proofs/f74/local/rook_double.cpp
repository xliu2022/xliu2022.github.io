// Enumerate ordered assignments and internal graphs to bound the loss when
// two specified free vertices have incorrect adjacency to a root.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using Key=array<int,20>;using Values=array<int,11>;using Table=map<Key,Values>;
int problem;array<bool,32768> target{};int wire[6][6];
int rule(int i,int j){return i==j?-1:int(i/3==j/3||i%3==j%3);}
void require(bool v){if(!v)throw runtime_error("local census mismatch");}
void set_target(){
    vector<int> edges={1,3,4,12,13,35,45};
    array<int,6> p{0,1,2,3,4,5};
    do{int m=0;for(int e:edges)m|=wire[p[e/10]][p[e%10]];target[m]=true;}
    while(next_permutation(p.begin(),p.end()));
}
vector<int> graphs(const vector<int>& c,int end,int fixed=0){
    vector<int> result{fixed};
    for(int v=0;v<end;v++)for(int u=0;u<v;u++){
        int t=rule(c[u],c[v]);if(t==1){for(int &z:result)z|=wire[u][v];}
        if(t<0){int n=result.size();for(int k=0;k<n;k++)result.push_back(result[k]|wire[u][v]);}
    }return result;
}
vector<int> decode(int number,int count){
    vector<int> c(count);for(int &x:c){x=number%9;number/=9;}return c;
}
int prefer(int g,int good){
    return (2*good-1)*(int(target[g|wire[4][5]])-int(target[g]));
}
void double_bad(int i,int j,ostream&out){
    int good=rule(i,j);map<vector<int>,int> coeff;
    for(int id=0;id<6561;id++){
        auto c=decode(id,4);auto free=graphs(c,4);
        auto packed=[](int h,int v){return ((v&1)?wire[h][4]:0)|((v&2)?wire[h][5]:0);};
        auto fix=[&](int h,int bits){int z=0;for(int r=0;r<2;r++){int t=rule(c[h],r?j:i);z|=(t<0?((bits>>r)&1):t)<<r;}return z;};
        for(int b0=0;b0<4;b0++)for(int b1=0;b1<4;b1++){
            int f0=fix(0,b0),f1=fix(1,b1);if(f0==b0||f1==b1)continue;
            int gain=0,bef=packed(0,b0)|packed(1,b1),aft=packed(0,f0)|packed(1,f1);
            for(int b2=0;b2<4;b2++)if(fix(2,b2)==b2)for(int b3=0;b3<4;b3++)if(fix(3,b3)==b3){
                int tail=packed(2,b2)|packed(3,b3);
                for(int g:free)gain=max(gain,prefer(g|tail|aft,good)-prefer(g|tail|bef,good));
            }
            vector<int> k{i,j,c[0],b0,c[1],b1};array<int,9> n{};n[c[2]]++;n[c[3]]++;k.insert(k.end(),n.begin(),n.end());coeff[k]+=gain;
        }
    }
    for(auto&[k,v]:coeff)if(v){for(int a:k)out<<a<<' ';out<<v<<'\n';}
}
int main(int argc,char**argv){
    if(argc!=3)return 1;problem=stoi(argv[1]);
    for(int j=0;j<6;j++)for(int i=0;i<j;i++)wire[i][j]=wire[j][i]=1<<(j*(j-1)/2+i);
    set_target();ofstream out(argv[2]);double_bad(0,1,out);double_bad(0,4,out);return !out;
}
