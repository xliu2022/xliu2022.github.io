// Invert the counting order: start from actual labelled graphs, erase their
// cross-part errors, and compare the resulting gains. Recognise F by degrees.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
int ebit(int i,int j){int w=max(i,j);return 1<<(w*(w-1)/2+min(i,j));}
int adjacency(int x,int y){return x==y?-1:int(x<5 && y<5 && (abs(x-y)==1 || abs(x-y)==4));}
int pop(int i){return __builtin_popcount(unsigned(i));}
int accepts[32768],charge[1024];
void init(){
    for(int g=0;g<32768;g++){
        int n[6]={};for(int i=0;i<6;i++){int k=0;for(int j=0;j<6;j++)if(i!=j && (g&ebit(i,j)))++k;n[k]++;}
        accepts[g]=n[0]==1&&n[2]==5;
    }
    for(int g=1;g<1024;g++){
        int common=31,touched=0;
        for(int j=1;j<5;j++)for(int i=0;i<j;i++)if(g&ebit(i,j)){int pair=(1<<i)|(1<<j);common&=pair;touched|=pair;}
        if(common || pop(touched)==3){if(12%pop(g))throw runtime_error("charge divisor");charge[g]=12/pop(g);}
    }
}
map<vector<int>,vector<int>> read(const char *path,int keysize){
    map<vector<int>,vector<int>> ans;ifstream in(path);string line;
    while(getline(in,line)){istringstream stream(line);vector<int> k(keysize),v;for(int& i:k)if(!(stream>>i))throw runtime_error("key");for(int x;stream>>x;)v.push_back(x);
        if(!ans.emplace(k,v).second)throw runtime_error("duplicate key");}
    return ans;
}
using Table=map<vector<int>,vector<int>>;
void tailcharge(Table& out){
    for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=0;c<6;c++)for(int d=c;d<6;d++)for(int f=d;f<6;f++){
        vector<int> colors{a,b,c,d,f};int cross=0,base=0;for(int i=0;i<5;i++)for(int j=0;j<i;j++){
            int t=adjacency(colors[i],colors[j]);if(t>=0)cross|=ebit(i,j);if(t==1)base|=ebit(i,j);
        }
        int replacement[32][6]{},worst[32][7]{};
        for(int h=0;h<32;h++)for(int k=0;k<6;k++)for(int i=0;i<5;i++){
            int t=adjacency(k,colors[i]);if(t<0 ? (h>>i&1) : t)replacement[h][k]|=ebit(5,i);
        }
        for(int actual=0;actual<1024;actual++){
            int ideal=(actual&~cross)|base,err=actual^ideal,m=charge[err];if(!(err&1)||!m)continue;
            for(int h=0;h<32;h++){
                int diff=accepts[actual|(h<<10)]-accepts[ideal|(h<<10)];worst[h][0]=max(worst[h][0],m*diff);
                for(int k=0;k<6;k++){int q=replacement[h][k];worst[h][k+1]=max(worst[h][k+1],m*(diff+accepts[ideal|q]-accepts[actual|q]));}
            }
        }
        for(int h=0;h<32;h++)if(any_of(worst[h],worst[h]+7,[](int x){return x>0;})){
            auto key=colors;key.push_back(h);out[key]={worst[h],worst[h]+7};
        }
    }
}
void pair_and_free(Table& mixed,Table& freepair){
    for(int b:{1,2,5})for(int code=0;code<1296;code++){
        int z=code;array<int,6> c{0,0,0,0,0,b};for(int j=0;j<4;j++){c[j]=z%6;z/=6;}
        int fixed=0,allowed=0;for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(i<4){
            int t=adjacency(c[i],c[j]);if(t>=0)fixed|=ebit(i,j);if(t==1)allowed|=ebit(i,j);
        }
        auto gain=[&](int g){return (adjacency(0,b)?1:-1)*(accepts[g|ebit(4,5)]-accepts[g]);};
        for(int g=0;g<(1<<14);g++){
            int wrong=(g^allowed)&fixed;if(wrong&63)continue;
            int shifts[4],k=0,profile=0,w=1;
            for(int i=0;i<4;i++){
                int mask=ebit(i,4)|ebit(i,5);shifts[i]=wrong&mask;
                if(shifts[i]){++k;w*=pop(shifts[i]);}
                profile|=int(bool(g&ebit(i,4)))<<(2*i);profile|=int(bool(g&ebit(i,5)))<<(2*i+1);
            }
            if(!k){
                if(gain(g)<0)throw runtime_error("negative clean pair");
                if(set<int>(c.begin(),c.end()).size()==6 && gain(g)!=1)throw runtime_error("transversal gain");
            }
            if(c[0]!=c[1]&&c[2]<=c[3] && !(shifts[2]|shifts[3])){
                int v=gain(g)-gain(g^1);if(v>0){
                    vector<int> key{b,c[0],c[1],profile&15,c[2],c[3]};auto& row=freepair[key];if(row.empty())row={v};else row[0]=max(row[0],v);
                }
            }
            if(!k||!is_sorted(c.begin(),c.begin()+k)||!is_sorted(c.begin()+k,c.begin()+4))continue;
            bool ordered=true;for(int i=0;i<k;i++)if(!shifts[i])ordered=false;if(!ordered)continue;
            int sum=0;for(int state=0;state<(1<<k);state++){
                int g1=g;for(int i=0;i<k;i++)if(state&(1<<i))g1^=shifts[i];
                sum+=(pop(state)%2?-1:1)*gain(g1);
            }
            if(sum<0){
                vector<int> key{b,k,profile&((1<<(2*k))-1),w,c[0],c[1],c[2],c[3]};auto &row=mixed[key];if(row.empty())row={-sum};else row[0]=max(row[0],-sum);
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc!=4)return 1;init();Table a,b,c;tailcharge(a);pair_and_free(b,c);
    if(a!=read(argv[1],6)||b!=read(argv[2],8)||c!=read(argv[3],6))throw runtime_error("incidence table disagreement");
    cout<<"All "<<a.size()<<" star/triangle, "<<b.size()<<" mixed and "<<c.size()<<" disjoint charges agree. All clean cross-pair gains checked.\n";return 0;
}
