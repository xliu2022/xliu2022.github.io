// Exhaust all one-entry extensions of simple frame words. Coordinates start at zero.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
#include <set>
#include <string>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using V=vector<int>;
const vector<string> B={"25314","41352","251364","314625","315264","351642","415263","416253","425163","463152","526413","531624","531642","536142"};
bool simple(const V&a) {
    int n=a.size();
    for(int i=0;i<n;i++) {
        int l=a[i],r=l;
        for(int j=i+1;j<n && j-i<n-1;j++) {
            l=min(l,a[j]);r=max(r,a[j]);
            if(r-l==j-i)return false;
        }
    }
    return true;
}
set<V> frames(int n){
    set<V> out;
    for(int k=0;k<=n;k++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        V x,y,a(n),inv(n);
        for(int z=0;z<3;z++)for(int h=0;h<n;h++){
            if((z==1&&h>=k)||(h<k&&2*((i+h)%2)==z))x.push_back(h);
            int g=z==1?h:n-1-h;
            if((z==1&&g<k)||(g>=k&&2*((j+g)%2)==z))y.push_back(g);
        }
        for(int h=0;h<n;h++)inv[y[h]]=h;
        for(int h=0;h<n;h++)a[h]=inv[x[h]];
        if(simple(a))out.insert(a);
    }
    return out;
}
struct Rect{int x,y;};
int name(const int* a,int k){
    int h=0;
    for(int i=0;i<k;i++){
        int j=1;
        for(int b=0;b<k;b++)j+=a[b]<a[i];
        h=h*10+j;
    }
    return h;
}
vector<Rect> hits[55556];
void build(){
    for(auto s:B)for(int i=0;i<int(s.size());i++){
        int a[6],n=0;for(int j=0;j<int(s.size());j++)if(i!=j)a[n++]=s[j]-'1';
        hits[name(a,n)].push_back({i,s[i]-'1'});
    }
}
struct Test{
    int diff[40][40]{};
    int x[5],y[5],m;
    void record(int k){
        auto&v=hits[name(y,k)];
        if(v.empty())return;
        int a[5];copy(y,y+k,a);sort(a,a+k);
        for(auto [i,j]:v){
            int l=i?x[i-1]+1:0,r=i==k?m:x[i],b=j?a[j-1]+1:0,t=j==k?m:a[j];
            diff[l][b]++;diff[r+1][t+1]++;diff[l][t+1]--;diff[r+1][b]--;
        }
    }
    void visit(const V&p,int k=0){
        if(k>=4)record(k);
        if(k==5)return;
        for(int i=k?x[k-1]+1:0;i<m;i++){
            x[k]=i;y[k]=p[i];visit(p,k+1);
        }
    }
    array<int,3> run(const V&p,const set<V>&target){
        m=p.size(); visit(p);
        int cnt=0,rej=0,ok=0;
        for(int i=0;i<=m;i++) for(int j=0;j<=m;j++){
            int &a=diff[i][j];
            if(i)a+=diff[i-1][j];
            if(j)a+=diff[i][j-1];
            if(i&&j)a-=diff[i-1][j-1];
            V q=p;
            for(int&d:q)d+=d>=j;
            q.insert(q.begin()+i,j);
            if(!simple(q))continue;
            cnt++;
            bool f=target.count(q);
            if(a)rej++;else ok++;
            if(f!=(a==0)){
                cerr<<"FAIL at "<<m+1<<" "<<i<<" "<<j<<endl;
                abort();
            }
        }
        return {cnt,rej,ok};
    }
};
int main(){
    build();
    for(auto s:B){
        V a; for(char d:s)a.push_back(d-'1');
        assert(simple(a) && !frames(a.size()).count(a));
    }
    assert(frames(4).size()==2);
    long long N=0,C=0;
    for(int n=5;n<=37;n++){
        auto from=frames(n-1),to=frames(n);
        vector<V> sources(from.begin(),from.end());
        int cnt=0,rej=0,ok=0;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:cnt,rej,ok)
        for(int i=0;i<int(sources.size());i++){
            Test t{};auto a=t.run(sources[i],to);cnt+=a[0];rej+=a[1];ok+=a[2];
        }
        cout<<n<<" parents "<<from.size()<<" children "<<to.size()<<" simple insertions "<<cnt<<" bad "<<rej<<" good "<<ok<<endl;
        N+=cnt;C+=rej;
    }
    cout<<"PASS total "<<N<<" bad "<<C<<" good "<<N-C<<endl;
    assert(N==1415658 && C==1407074);
    return 0;
}
