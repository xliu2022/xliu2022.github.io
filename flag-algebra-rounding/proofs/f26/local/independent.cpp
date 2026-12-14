// An independent census. Generate multisets in lexicographic order, choose how many
// neighbors come from each occupied color, and multiply by the number of labellings.
// For the pair tables, re-use the *target test* only, with multiset enumeration of tails.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
#include <stdexcept>
#include <string>
using namespace std;
int edgebit(int a,int b){if(a>b)swap(a,b);return 1<<(b*(b-1)/2+a);}
array<int,10> mask{};
int rule(int a,int b){return a==b?-1:!(mask[a]&mask[b]);}
bool targets[32768];int problem;
bool identify(int m,int f){
    int degree[6]={},total=0;for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(m&edgebit(i,j)){degree[i]++;degree[j]++;total++;}
    int high=-1,l=0;for(int i=0;i<6;i++){if(degree[i]==3){if(high>=0)return false;high=i;}else if(degree[i]==1)++l;else if(degree[i]!=2)return false;}
    if(high<0||l!=(f==26?3:1)||total!=(f==26?5:6))return false;
    int near=0;for(int i=0;i<6;i++)if(degree[i]==1&&(m&edgebit(i,high)))++near;
    if(near!=1)return false;
    // Removing the unique leaf leaves a 2-regular simple graph on five vertices for F47.
    if(f==47)return true;
    int seen=1<<high;for(int n=0;n<6;n++)for(int i=0;i<6;i++)if(seen>>i&1)for(int j=0;j<6;j++)
        if(i!=j&&(m&edgebit(i,j)))seen|=1<<j;return seen==63;
}
using Key=vector<int>;using Tab=map<Key,vector<int>>;
int fact(int n){int v=1;for(int i=2;i<=n;i++)v*=i;return v;}
vector<int> completions(const Key&c,int n){
    int base=0,free=0;for(int j=1;j<n;j++)for(int i=0;i<j;i++){int k=rule(c[i],c[j]);if(k>0)base|=edgebit(i,j);if(k<0)free|=edgebit(i,j);}
    vector<int> out;for(int s=free;;s=(s-1)&free){out.push_back(s|base);if(!s)break;}return out;
}
void tally(Tab&T,const Key&k,const vector<int>&v,int w){
    if(none_of(v.begin(),v.end(),[](int x){return x;}))return;
    auto &row=T[k];if(row.empty())row.resize(v.size());for(size_t j=0;j<v.size();j++)row[j]+=w*v[j];
}
void root(Tab&T){
    Key c(5);auto choose=[&](auto&&self,int at,int lower)->void{
        if(at<5){for(int i=lower;i<10;i++){c[at]=i;self(self,at+1,i);}return;}
        Key n(10);for(int j:c)n[j]++;auto gs=completions(c,5);
        for(int bits=0;bits<32;bits++){
            // For each equal-color run list all non-neighbors first.
            bool canonical=true;for(int j=1;j<5;j++)if(c[j]==c[j-1]&&(bits>>(j-1)&3)==1)canonical=false;
            if(!canonical)continue;
            Key k(10);for(int j=0;j<5;j++)k[c[j]]+=(bits>>j)&1;int mult=120;
            for(int h=0;h<10;h++)mult/=fact(k[h])*fact(n[h]-k[h]);
            Key key=n;key.insert(key.end(),k.begin(),k.end());vector<int> v(11,1);v[0]=0;
            for(int g:gs){int original=targets[g|(bits<<10)];v[0]=max(v[0],original);
                for(int h=0;h<10;h++){int m=g;for(int j=0;j<5;j++){
                    int t=rule(h,c[j]);if(t<0)t=(bits>>j)&1;if(t)m|=edgebit(5,j);}
                    v[h+1]=min(v[h+1],int(targets[m])-original);}
            }tally(T,key,v,mult);
        }
    };choose(choose,0,0);
}
int pref(int base,int good){return targets[base|(good?edgebit(4,5):0)]-targets[base|(good?0:edgebit(4,5))];}
void pair_census(int i,int j,int marked,Tab&T){
    Key c(4);auto choose=[&](auto&&self,int at,int lo)->void{
        if(at<4){for(int k=(at<marked?0:lo);k<10;k++){c[at]=k;self(self,at+1,at+1<=marked?0:k);}return;}
        Key n(10);for(int s=marked;s<4;s++)n[c[s]]++;int mult=fact(4-marked);for(int v:n)mult/=fact(v);
        auto gs=completions(c,4);int good=rule(i,j);
        if(!marked){
            // Each free vertex in the same class as a root has an unprescribed bit to that root.
            // Enumerate all those bits separately, without ordering within a color.
            vector<pair<int,int>> wild;int m=0;
            for(int r=0;r<2;r++)for(int k=0;k<4;k++){int t=rule(r?j:i,c[k]);if(t<0)wild.emplace_back(r,k);else if(t)m|=edgebit(4+r,k);}
            for(int pat=0;pat<(1<<(int)wild.size());pat++){
                Key internal(4);int base=m;for(size_t t=0;t<wild.size();t++){auto[r,k]=wild[t];internal[2*r]++;internal[2*r+1]+=pat>>t&1;if(pat>>t&1)base|=edgebit(4+r,k);}
                int v=1;for(int g:gs)v=min(v,pref(g|base,good));
                Key key{i,j};key.insert(key.end(),n.begin(),n.end());key.insert(key.end(),internal.begin(),internal.end());tally(T,key,{v},mult);
            }return;
        }
        for(int head=0;head<(1<<(2*marked));head++){
            Key key{i,j};int a=0,b=0;bool allbad=true;
            for(int k=0;k<marked;k++){int bits=(head>>(2*k))&3;key.push_back(c[k]);
                if(marked==1){key.push_back(bits&1);key.push_back(bits>>1);}else key.push_back(bits);
                bool bad=false;for(int r=0;r<2;r++){int act=bits>>r&1,t=rule(r?j:i,c[k]);if(t<0)t=act;bad|=act!=t;
                    if(act)a|=edgebit(r+4,k);if(t)b|=edgebit(r+4,k);}allbad&=bad;}
            if(!allbad)continue;key.insert(key.end(),n.begin(),n.end());int vmax=0;
            for(int z=0;z<(1<<(2*(4-marked)));z++){
                int m=0;bool ok=true;for(int k=marked;k<4;k++)for(int r=0;r<2;r++){int t=rule(r?j:i,c[k]),val=z>>(2*(k-marked)+r)&1;
                    if(t>=0&&t!=val)ok=false;if(val)m|=edgebit(r+4,k);}if(!ok)continue;
                for(int g:gs)vmax=max(vmax,pref(g|m|b,good)-pref(g|m|a,good));
            }tally(T,key,{vmax},mult);
        }
    };choose(choose,0,0);
}
void check(Tab t,string file,int keys,int outputs){
    ifstream in(file);if(!in)throw runtime_error(file);Tab want;Key k(keys);while(in>>k[0]){
        for(int j=1;j<keys;j++)in>>k[j];auto&v=want[k];if(!v.empty())throw runtime_error("duplicate");
        v.resize(outputs);for(int &a:v)in>>a;
    }
    for(auto it=t.begin();it!=t.end();)if(all_of(it->second.begin(),it->second.end(),[](int k){return k==0;}))it=t.erase(it);else ++it;
    if(t!=want)throw runtime_error("mismatched census: "+file);
}
int main(int argc,char**argv){
    if(argc!=3)return 1;problem=stoi(argv[1]);string prefix=argv[2];int id=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)mask[id++]=(1<<i)|(1<<j);
    for(int g=0;g<32768;g++)targets[g]=identify(g,problem);
    if(count(targets,targets+32768,true)!=360)throw runtime_error("target orbit");
    Tab T;root(T);check(T,prefix+"-root.tsv",20,11);
    for(int j=0;j<=2;j++){Tab P;pair_census(0,1,j,P);pair_census(0,7,j,P);
        check(P,prefix+(j==0?"-pair.tsv":j==1?"-sensitivity.tsv":"-double.tsv"),j==0?16:j==1?15:16,1);}
    cout<<"PASS independent multiset and target-recognition census for F"<<problem<<"\n";return 0;
}
