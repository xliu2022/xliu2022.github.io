// Compute the elevated charge from ordered triples of colours at their three
// actual prefix slots, then compare against the grouped polynomial computation.
#include <array>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace std;
int weight[6][6][6][6][6][32][7];
struct Sample{array<int,3> color,idx;};
int main(int argc,char**argv){
    if(argc!=3)return 1;ifstream data(argv[1]),coeff(argv[2]);int a,b,c,d,f,h;
    while(data>>a>>b>>c>>d>>f>>h)for(int &v:weight[a][b][c][d][f][h])data>>v;
    array<Sample,216> samples;int n=0;
    for(int u=0;u<6;u++)for(int v=0;v<6;v++)for(int w=0;w<6;w++){
        Sample s{{u,v,w},{0,1,2}};stable_sort(s.idx.begin(),s.idx.end(),[&](int i,int j){return s.color[i]<s.color[j];});samples[n++]=s;
    }
    for(int k=0;k<4096;k++){
        int z=k,threshold[6];for(int j=5;j>=0;j--){threshold[j]=z%4;z/=4;}
        int result[7]={};
        for(a=0;a<6;a++)for(b=a+1;b<6;b++)for(h=0;h<4;h++){
            int sum[7]={};
            for(auto t:samples){
                auto p=t.idx;auto C=t.color;int mark=h;
                for(int j=0;j<3;j++)if(threshold[C[p[j]]]>p[j])mark|=1<<(2+j);
                auto &q=weight[a][b][C[p[0]]][C[p[1]]][C[p[2]]][mark];
                for(int j=0;j<7;j++)sum[j]+=6*q[j];
            }
            for(int j=0;j<7;j++)result[j]=max(result[j],sum[j]);
        }
        for(int v:result){int read=-1;if(!(coeff>>read)||v!=read)throw runtime_error("ordered cubic polarization mismatch");}
    }
    cout<<"All 4096 ordered cubic prefix configurations agree in seven channels.\n";return 0;
}
