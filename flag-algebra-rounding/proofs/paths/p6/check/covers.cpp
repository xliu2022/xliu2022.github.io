// Independent calculation of the six-vertex remainder bounds.
// Reversed edge digits, path recognition by connectivity, Boolean closure,
// and cost derived by partitions into star components.
#include <array>
#include <cassert>
#include <vector>
#include <algorithm>
#include <iostream>
#include <cstdio>
using namespace std;
using Six=array<int,6>;
int E[6][6], induced[64], pt[32768], pc[32768], rev[32768];
vector<int> ed[32768], sub3[32768];
vector<unsigned char> ext[32768];  // edge mask allowed to vary -> can become a path
bool ispath(int x){
    Six d{};
    int end=0;
    for(int i=0;i<6;i++){
        for(int j=0;j<6;j++)if(x&E[i][j])d[i]++;
        if(!d[i]||d[i]>2)return false;
        end+=d[i]==1;
    }
    if(end!=2)return false;
    int s=1;
    for(int i=0;i<5;i++)for(int j=0;j<6;j++)if(s>>j&1)
        for(int k=0;k<6;k++)if(x&E[j][k])s|=1<<k;
    return s==63;
}
void extend(int allow){
    if(!ext[allow].empty())return;
    int p=allow&-allow;
    extend(allow-p);
    ext[allow]=ext[allow-p];
    for(int i=0;i<32768;i++)if(i&p)ext[allow][i]=ext[allow][i-p]=(ext[allow][i]||ext[allow][i-p]);
}
void init(){
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)E[i][j]=E[j][i]=1<<(14-i*(i-1)/2-j);
    for(int m=0;m<64;m++)for(int i=0;i<6;i++)for(int j=0;j<i;j++)
        if((m>>i&1)&&(m>>j&1))induced[m]|=E[i][j];
    ext[0].resize(32768);
    for(int a=0;a<32768;a++){
        ext[0][a]=ispath(a);
        pc[a]=__builtin_popcount(a);
        for(int i=0;i<6;i++)for(int j=0;j<i;j++)if(a&E[i][j]){
            pt[a]|=(1<<i)|(1<<j);
            ed[a].push_back(E[i][j]);
            rev[a]|=1<<(i*(i-1)/2+j);
        }
        for(int h=1;h<64;h++)if(__builtin_popcount(h)==3&&pc[induced[h]&a]>=2)
            sub3[a].push_back(induced[h]&a);
    }
    assert(count(ext[0].begin(),ext[0].end(),1)==360);
    // All possible within-colour masks (including unmarked submasks).
    for(int a=1;a<32768;a++){
        bool ok=true;
        for(int i=0;i<6&&ok;i++)for(int j=0;j<6&&ok;j++)if(a&E[i][j])
            for(int k=0;k<6;k++)if(k!=i&&k!=j&&bool(a&E[i][k])!=bool(a&E[j][k]))ok=false;
        if(ok)extend(a);
    }
}
int stars(int J,int vertices){
    if(pc[vertices]==2)return (J&induced[vertices])!=0;
    int r=0;
    for(int i=0;i<6;i++)if((vertices>>i)&1){
        int k=0;
        for(int j=0;j<6;j++)if((vertices>>j&1)&&(J&E[i][j]))k++;
        r+=k==pc[vertices]-1;
    }
    return r;
}
// Unordered partitions into groups of at least two vertices.
int price(int J,int m){
    int mask=(1<<m)-1,pairs=0,other=0;
    for(int x=mask;x;x=(x-1)&mask)if(pc[x]>=2&&pc[mask^x]>=2){
        if(pc[x]==2&&pc[mask^x]==2&&x<(mask^x))pairs+=stars(J,x)*stars(J,mask^x);
        if(pc[x]==2&&m==5)pairs+=stars(J,x)*stars(J,mask^x);
        if(m!=6)continue;
        if(pc[x]==3&&x<(mask^x))other+=8*stars(J,x)*stars(J,mask^x);
        if(pc[x]!=2)continue;
        other+=16*stars(J,x)*stars(J,mask^x);
        for(int y=mask^x;y;y=(y-1)&(mask^x))
            if(pc[y]==2&&x<y&&y<(mask^x^y))pairs+=stars(J,x)*stars(J,y)*stars(J,mask^x^y);
    }
    if(m==4)return pairs?20*pairs:14*stars(J,mask);
    if(m==5)return pairs?11*pairs:23*stars(J,mask);
    return 10*pairs+other+16*stars(J,mask);
}
inline int lost(int J,int g,int intra){
    auto path=[&](int h){
        int clear=intra&induced[63-pt[h]];
        return int(ext[clear][g^h]);
    };
    const int u=path(0);
    auto excess=[&](int h){
        int p=path(h)-u;
        for(int e:ed[h])p+=u-path(e);
        return p;
    };
    int ans=4*excess(J);
    for(int t:sub3[J]){
        int z=excess(t);
        ans-=z>=0?4*z:3*z;
    }
    return max(0,ans);
}
bool adj(int i,int j){
   int d=(i+10-j)%10;
   return d==5 || (i/5==j/5 && (d==1||d==9||d==4||d==6));
}
void make(const Six &l,int m,int &g,int &a){
    g=a=0;
    for(int i=0;i<m;i++)for(int j=0;j<i;j++){
        if(l[i]==l[j])a|=E[i][j];
        else if(adj(l[i],l[j]))g|=E[i][j];
    }
}
int test(int J,int m){
    int maxv=0,top=m==4?1000:10000;
    #pragma omp parallel for schedule(dynamic,16) reduction(max:maxv)
    for(int row=0;row<top;row++){
        int a=row;Six l{};
        for(int i=1;i<m;i++)l[i]=a%10,a/=10;
        int g,inside;
        make(l,m,g,inside);
        if(inside&J)continue;
        // max per fixed within-group setting on the marked vertices
        vector<int> scores(1<<pc[inside]);
        for(int p=0;p<(m==4?100:10);p++){
            l[m]=p%10;if(m==4)l[5]=p/10;
            int all,labels;
            make(l,6,all,labels);
            int missing=labels&~inside;
            int q=0;
            for(int h=0;;h=(h-inside)&inside){
                int worst=0;
                for(int l0=0;;l0=(l0-missing)&missing){
                    worst=max(worst,lost(J,all|h|l0,labels));
                    if(l0==missing)break;
                }
                scores[q++]+=worst;
                if(h==inside)break;
            }
            assert(q==int(scores.size()));
        }
        maxv=max(maxv,*max_element(scores.begin(),scores.end())*(m-3));
    }
    return maxv;
}
int main(){
    init();
    for(int m:{4,5}){
        int cnt=0;
        for(int J=1;J<32768;J++)if(pt[J]==(1<<m)-1){
            Six s{0,1,2,3,4,5};
            int rep=rev[J];
            do{
                int x=0;
                for(int i=0;i<m;i++)for(int j=0;j<i;j++)if(J&E[i][j])x|=E[s[i]][s[j]];
                rep=min(rep,rev[x]);
            }while(next_permutation(s.begin(),s.begin()+m));
            if(rep!=rev[J])continue;
            int result=test(J,m),cap=price(J,m);
            assert(result<=8*cap);
            cout<<m<<" "<<rep<<" "<<result<<" "<<cap<<endl;
            cnt++;
        }
        assert(cnt==(m==4?7:23));
    }
    int cnt=0;
    for(int J=1;J<32768;J++)if(pt[J]==63){
        int lim=price(J,6);
        int u=1,v=pc[J];
        for(int e:ed[J]){
            int t=0;
            for(int a:sub3[J])t+=bool(a&e);
            u+=max(t-1,0);
        }
        for(int a:sub3[J])v+=1-pc[a];
        assert(lim>=max(u,v));
        cnt++;
    }
    assert(cnt==27449);
    cout<<"PASS independent cost bounds on "<<cnt<<" six-point error graphs."<<endl;
}
