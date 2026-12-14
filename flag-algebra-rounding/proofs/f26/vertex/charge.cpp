// Upper-bound the change in a rooted indicator or comparison by assigning its
// positive part to the actual erroneous pairs, after both root rows are fixed.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Tails = array<int,5>;
constexpr array<int,10> labels{3,5,9,17,6,10,18,12,20,24};
constexpr int unit=60; // 1,2,3,4 divide this; an intersecting five-point family has size at most four.
int wire(int i,int j){if(i>j)swap(i,j);return 1<<(j*(j-1)/2+i);}
int target[32768],star[1024];
int relation(int i,int j){return i==j ? -1 : !(labels[i]&labels[j]);}
void prepare(){
    array<int,6> p{0,1,2,3,4,5};
    do{target[wire(p[0],p[1])|wire(p[0],p[2])|wire(p[0],p[5])|wire(p[1],p[3])|wire(p[4],p[5])]=1;}
    while(next_permutation(p.begin(),p.end()));
    for(int m=1;m<1024;m++){
        bool ok=true;
        for(int a=0;a<5;a++)for(int b=0;b<a;b++)if(m&wire(b,a))
            for(int c=0;c<5;c++)for(int d=0;d<c;d++)if(c!=a&&c!=b&&d!=a&&d!=b&&(m&wire(d,c)))ok=false;
        if(ok)star[m]=unit/__builtin_popcount(unsigned(m));
    }
}
int image(const array<int,5>&p,int color){
    int t=0;for(int i=0;i<5;i++)if(labels[color]>>i&1)t|=1<<p[i];
    return find(labels.begin(),labels.end(),t)-labels.begin();
}
bool representative(int a,int b){
    array<int,5> p{0,1,2,3,4};
    do{if(image(p,0))continue;int i=image(p,a),j=image(p,b);if(i>j)swap(i,j);
        if(make_pair(i,j)<make_pair(a,b))return false;
    }while(next_permutation(p.begin(),p.end()));
    return true;
}
void write_tail(ofstream &out,const Tails&col){
    int base=0,inner=0,own=0,repair=0;
    for(int i=0;i<5;i++){
        if(!col[i])own|=1<<i;
        if(relation(0,col[i])==1)repair|=1<<i;
        for(int j=0;j<i;j++){
            int r=relation(col[i],col[j]);
            if(r==1)base|=wire(j,i);
            if(r<0)inner|=wire(j,i);
        }
    }
    int cross=1023^inner;
    int variants=col[2]==col[4]?1:(col[2]==col[3]||col[3]==col[4]?3:6);
    for(int h=0;h<32;h++){
        int after=(repair|(h&own))<<10,before=h<<10;
        int ub=0,jb=1;
        for(int bits=inner;;bits=(bits-1)&inner){
            int z=base|bits;
            int u=target[z|before];ub=max(ub,u);jb=min(jb,target[z|after]-u);
            if(!bits)break;
        }
        // First two channels use the indicator upper and profit lower envelopes.
        // The last two compare against the same realized internal edges.
        array<int,4> cap{};
        for(int e=cross;e;e=(e-1)&cross){
            if(!(e&1)||!star[e])continue;
            for(int bits=inner;;bits=(bits-1)&inner){
                int z=base|bits,g=z^e;int u=target[g|before],j=target[g|after]-u;
                int ui=target[z|before],ji=target[z|after]-ui;
                array<int,4> d{u-ub,jb-j,u-ui,ji-j};
                for(int v=0;v<4;v++)cap[v]=max(cap[v],d[v]*star[e]);
                if(!bits)break;
            }
        }
        if(*max_element(cap.begin(),cap.end())==0)continue;
        for(int i:col)out<<i<<' ';
        out<<h;
        for(int v:cap)out<<' '<<variants*v;
        out<<'\n';
    }
}
int main(int argc,char**argv){
    if(argc!=2)return 1;prepare();ofstream out(argv[1]);if(!out)throw runtime_error("output");
    int count=0;
    for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)if(representative(a,b)){
        count++;
        for(int c=0;c<10;c++)for(int d=c;d<10;d++)for(int f=d;f<10;f++)write_tail(out,{a,b,c,d,f});
    }
    cout<<count<<" pair orbits\n";
}
