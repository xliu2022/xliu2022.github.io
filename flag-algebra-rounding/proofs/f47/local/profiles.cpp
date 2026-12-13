// Second implementation. Recognize each graph by degrees and its pendant pair;
// sum over every ordered assignment and every allowed internal graph.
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
constexpr array<int,10> labels{3,5,9,17,6,10,18,12,20,24};
int rule(int i,int j){return i==j?-1:!(labels[i]&labels[j]);}
void require(bool v){if(!v)throw runtime_error("local census mismatch");}
void set_target(){
    vector<int> edges=problem==26?vector<int>{1,2,5,13,45}:vector<int>{2,3,4,13,15,45};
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
    vector<int> c(count);for(int &x:c){x=number%10;number/=10;}return c;
}
void roots(Table &T){
    for(int ix=0;ix<100000;ix++){
        auto c=decode(ix,5);auto tails=graphs(c,5);
        for(int pat=0;pat<32;pat++){
            Key key{};for(int j=0;j<5;j++){key[c[j]]++;key[10+c[j]]+=(pat>>j)&1;}
            array<int,10> newp{};
            for(int i=0;i<10;i++)for(int j=0;j<5;j++){
                int t=rule(i,c[j]);if(t<0)t=(pat>>j)&1;newp[i]|=t<<(10+j);
            }
            Values coef;coef.fill(1);coef[0]=0;
            for(int t:tails){int v=target[t|(pat<<10)];coef[0]=max(coef[0],v);
                for(int i=0;i<10;i++)coef[i+1]=min(coef[i+1],int(target[t|newp[i]])-v);
            }
            if(any_of(coef.begin(),coef.end(),[](int a){return a!=0;}))for(int j=0;j<11;j++)T[key][j]+=coef[j];
        }
    }
}
int prefer(int g,int good){
    return (2*good-1)*(int(target[g|wire[4][5]])-int(target[g]));
}
void pairs(int i,int j,map<vector<int>,int>&B,map<vector<int>,int>&D){
    const int good=rule(i,j);
    for(int h=0;h<10000;h++){
        auto c=decode(h,4);auto gs=graphs(c,4);array<int,10> n{};for(int k:c)n[k]++;
        // Distribution of the two internal rooted degrees; external root bits are prescribed.
        for(int bits=0;bits<256;bits++){
            int mask=0,internal[4]={};bool pass=true;
            for(int r=0;r<2;r++)for(int u=0;u<4;u++){
                int v=(bits>>(4*r+u))&1,t=rule(c[u],r?j:i);
                if(t>=0&&v!=t)pass=false;
                if(t<0){internal[2*r]++;internal[2*r+1]+=v;}
                if(v)mask|=wire[u][4+r];
            }if(!pass)continue;
            int mn=1;for(int g:gs)mn=min(mn,prefer(g|mask,good));if(!mn)continue;
            vector<int> key{i,j};key.insert(key.end(),n.begin(),n.end());key.insert(key.end(),internal,internal+4);B[key]+=mn;
        }
        // Vertex zero is the only incorrectly attached free vertex.
        for(int bits=0;bits<4;bits++){
            int corrected=0;for(int r=0;r<2;r++){int v=(bits>>r)&1,t=rule(c[0],r?j:i);corrected|=(t<0?v:t)<<r;}
            if(corrected==bits)continue;
            int worst=0;
            for(int rest=0;rest<64;rest++){
                bool ok=true;int z=0;
                for(int v=1;v<4;v++)for(int r=0;r<2;r++){
                    int a=(rest>>(2*(v-1)+r))&1,t=rule(c[v],r?j:i);if(t>=0&&a!=t)ok=false;
                    if(a)z|=wire[v][4+r];
                }
                if(!ok)continue;
                auto m=[](int v){return ((v&1)?wire[0][4]:0)|((v&2)?wire[0][5]:0);};
                for(int g:gs)worst=max(worst,prefer(g|z|m(corrected),good)-prefer(g|z|m(bits),good));
            }
            if(worst){
                vector<int> key{i,j,c[0],bits&1,bits>>1};for(int k=0;k<10;k++)key.push_back(n[k]-(c[0]==k));D[key]+=worst;
            }
        }
    }
}
template<class K,class A>void emit(ostream &o,const K&k,const A&val){
    for(auto v:k)o<<v<<' ';
    for(auto v:val)o<<v<<' ';
    o<<'\n';
}
int main(int argc,char**argv){
    if(argc!=3)return 1;problem=stoi(argv[1]);if(problem!=26&&problem!=47)return 1;string f=argv[2];
    for(int j=0;j<6;j++)for(int i=0;i<j;i++)wire[i][j]=wire[j][i]=1<<(j*(j-1)/2+i);
    set_target();require(count(target.begin(),target.end(),true)==360);
    Table T;roots(T);ofstream r(f+"-root.tsv");
    for(auto& [k,v]:T)emit(r,k,v);
    map<vector<int>,int>B,D;for(int j:{1,7})pairs(0,j,B,D);
    ofstream b(f+"-pair.tsv"),d(f+"-sensitivity.tsv");
    for(auto & [k,v]:B)if(v)emit(b,k,array<int,1>{v});
    for(auto & [k,v]:D)if(v)emit(d,k,array<int,1>{v});
    cout<<problem<<" root "<<T.size()<<" pair "<<B.size()<<" sensitivity "<<D.size()<<"\n";
}
