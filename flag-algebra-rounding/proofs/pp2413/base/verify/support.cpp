// A second count by direct interval contraction on each permutation.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <string>
#include <set>
using namespace std;
#ifdef NDEBUG
#error Must keep assertions
#endif
using Word=array<int,10>;
int fact[11];
vector<char> ok[11];
int label(const Word& a, int n) {
    int rank=0,mask=0;
    for (int j=n-1;j>=0;j--) {
        rank+=__builtin_popcount(unsigned(mask&((1<<a[j])-1)))*fact[n-j-1];
        mask|=1<<a[j];
    }
    return rank;
}
bool grid(const Word& a,int n){
    // Assign a consecutive prefix to L, suffix to R, remaining highest/lowest to T/B.
    for(int l=0;l<=n;l++)for(int r=0;r<=n-l;r++)for(int b=0;b<=n-l-r;b++){
        int top=n-1,bot=b-1;
        bool pass=true;
        for(int i=0;i<n;i++){
            if(i<l||i>=n-r){
                if(a[i]<b||a[i]>=b+l+r||(i>0&&(i<l||i>n-r)&&a[i]<=a[i-1])){pass=false;break;}
            }else if(a[i]>=b+l+r){
                if(a[i]!=top--){pass=false;break;}
            }else if(a[i]!=bot--){pass=false;break;}
        }
        if(pass)return true;
    }
    return false;
}
bool contract(const Word& a,int n){
    Word b{};
    for(int i=0;i<n-1;i++){
        int lo=a[i],hi=lo;
        for(int j=i+1;j<n && j-i<n-1;j++){
            lo=min(lo,a[j]);hi=max(hi,a[j]);
            if(j-i!=hi-lo)continue;
            for(int k=i;k<=j;k++)b[k-i]=a[k];
            if(!ok[j-i+1][label(b,j-i+1)])continue;
            int z=0;
            for(int k=0;k<n;k++)if(k<=i||k>j)b[z++]=a[k];
            if(ok[z][label(b,z)])return true;
        }
    }
    return false;
}
int main(){
    set<string> misses;
    int count[]={0,1,2,6,24,118,656,3882,23720,147854,936128};
    fact[0]=1;
    for(int n=1;n<=10;n++){
        fact[n]=fact[n-1]*n;ok[n].resize(fact[n]);
        int total=0;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
        for(int start=0;start<n;start++){
            Word a{};a[0]=start;
            for(int i=1;i<n;i++)a[i]=i-(i<=start);
            int num=start*fact[n-1];
            do{
                assert(num==label(a,n));
                bool yes=contract(a,n)||grid(a,n);
                ok[n][num++]=yes;total+=yes;
                bool all=true;
                for(int i=0;i<n&&n>=2;i++){
                    Word b{};
                    for(int j=0;j<n;j++)if(i!=j)b[j-(j>i)]=a[j];
                    if(!ok[n-1][label(b,n-1)]){all=false;break;}
                }
                if(yes)assert(all);
                if(!yes&&all){
                    string s;
                    for(int j=0;j<n;j++)s+=to_string(a[j]+1);
                    #pragma omp critical
                    misses.insert(s);
                }
            }while(next_permutation(a.begin()+1,a.begin()+n));
        }
        assert(total==count[n]);
        cout<<n<<" support "<<total<<" minimal absences so far "<<misses.size()<<endl;
    }
    set<string> ref={"25314","41352","251364","314625","315264","351642","415263","416253","425163","463152","526413","531624","531642","536142"};
    assert(misses==ref);
}
