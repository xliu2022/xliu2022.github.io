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
using Key=array<int,12>;using Values=array<int,7>;using Table=map<Key,Values>;
int problem;array<bool,32768> target{};int wire[6][6];
int rule(int i,int j){if(i==j)return i<3?-1:problem==62;if(i/3==j/3)return i<3;return abs(i-j)!=3;}
void require(bool v){if(!v)throw runtime_error("local census mismatch");}
bool recognize(int g){
    int a=-1,b=-1;array<int,6> deg{};auto adj=[&](int u,int v){return bool(g&wire[u][v]);};
    for(int u=0;u<6;u++)for(int v=0;v<6;v++)if(u!=v&&adj(u,v))deg[u]++;
    for(int i=0;i<6;i++){if(deg[i]==4){if(a>=0)return false;a=i;}if(deg[i]==3){if(b>=0)return false;b=i;}}
    if(a<0||b<0||!adj(a,b))return false;
    vector<int> common,atA,atB;
    for(int u=0;u<6;u++)if(u!=a&&u!=b){
        if(adj(a,u)&&adj(b,u))common.push_back(u);else if(adj(a,u))atA.push_back(u);else if(adj(b,u))atB.push_back(u);else return false;
    }
    return common.size()==1&&atA.size()==2&&atB.size()==1&&deg[common[0]]==2&&deg[atB[0]]==1&&
        deg[atA[0]]==(problem==34?1:2)&&deg[atA[1]]==(problem==34?1:2)&&adj(atA[0],atA[1])==(problem==62);
}
vector<int> graphs(const vector<int>& c,int end,int fixed=0){
    vector<int> result{fixed};
    for(int v=0;v<end;v++)for(int u=0;u<v;u++){
        int t=rule(c[u],c[v]);if(t==1){for(int &z:result)z|=wire[u][v];}
        if(t<0){int n=result.size();for(int k=0;k<n;k++)result.push_back(result[k]|wire[u][v]);}
    }return result;
}
vector<int> decode(int number,int count){
    vector<int> c(count);for(int &x:c){x=number%6;number/=6;}return c;
}
void roots(Table &T){
    for(int ix=0;ix<7776;ix++){
        auto c=decode(ix,5);auto tails=graphs(c,5);
        for(int pat=0;pat<32;pat++){
            Key key{};for(int j=0;j<5;j++){key[c[j]]++;key[6+c[j]]+=(pat>>j)&1;}
            array<int,6> newp{};
            for(int i=0;i<6;i++)for(int j=0;j<5;j++){
                int t=rule(i,c[j]);if(t<0)t=(pat>>j)&1;newp[i]|=t<<(10+j);
            }
            Values coef{0,1,1,1,1,1,1};
            for(int t:tails){int v=target[t|(pat<<10)];coef[0]=max(coef[0],v);
                for(int i=0;i<6;i++)coef[i+1]=min(coef[i+1],int(target[t|newp[i]])-v);
            }
            if(any_of(coef.begin(),coef.end(),[](int a){return a!=0;}))for(int j=0;j<7;j++)T[key][j]+=coef[j];
        }
    }
}
int prefer(int g,int good){
    return (2*good-1)*(int(target[g|wire[4][5]])-int(target[g]));
}
void pairs(int i,int j,map<vector<int>,int>&B,map<vector<int>,int>&D){
    const int good=rule(i,j);
    for(int h=0;h<1296;h++){
        auto c=decode(h,4);auto gs=graphs(c,4);array<int,6> n{};for(int k:c)n[k]++;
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
                vector<int> key{i,j,c[0],bits&1,bits>>1};for(int k=0;k<6;k++)key.push_back(n[k]-(c[0]==k));D[key]+=worst;
            }
        }
    }
}
void compare(const map<vector<int>,int>& actual,string path,int keys){
    ifstream f(path);map<vector<int>,int> expected;vector<int> row(keys);
    while(f>>row[0]){for(int k=1;k<keys;k++)f>>row[k];int v;f>>v;require(!expected.count(row));expected[row]=v;}
    require(actual==expected);
}
int main(int argc,char**argv){
    if(argc!=3)return 1;problem=stoi(argv[1]);string f=argv[2];
    for(int j=0;j<6;j++)for(int i=0;i<j;i++)wire[i][j]=wire[j][i]=1<<(j*(j-1)/2+i);
    int masks=0;for(int m=0;m<32768;m++){target[m]=recognize(m);masks+=target[m];}require(masks==360);
    Table data,reference;roots(data);ifstream root(f+"-root.tsv");Key key;
    while(root>>key[0]){for(int r=1;r<12;r++)root>>key[r];int m;root>>m;Values row{};for(auto &x:row){root>>x;x*=m;}
        require(!reference.count(key));reference[key]=row;}
    require(data==reference);
    map<vector<int>,int>B,D;for(auto [i,j]:array<pair<int,int>,5>{{{0,1},{0,3},{0,4},{3,4},{3,3}}})pairs(i,j,B,D);
    for(auto it=B.begin();it!=B.end();)if(!it->second)it=B.erase(it);else it++;
    compare(B,f+"-pair.tsv",12);compare(D,f+"-sensitivity.tsv",11);
    cout<<"{\"case\":"<<problem<<",\"labelled_target_graphs\":"<<masks<<",\"root_rows\":"<<data.size()<<",\"pair_rows\":"<<B.size()<<",\"sensitivity_rows\":"<<D.size()<<"}\n";
}
