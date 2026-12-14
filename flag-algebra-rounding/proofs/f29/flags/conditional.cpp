// Unordered tail sets, including every possible acceptance rule on three anchors.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
int pos(int i,int j){int hi=max(i,j),lo=min(i,j);return hi*(hi-1)/2+lo;}
int edge(unsigned g,int i,int j){return (g>>pos(i,j))&1;}
bool cycle_plus_isolate(unsigned g,int n){
    int isolates=0,two=0;
    for(int i=0;i<n;i++){int d=0;for(int j=0;j<n;j++)if(j!=i)d+=edge(g,i,j);isolates+=d==0;two+=d==2;}
    return two==5 && isolates==n-5;
}
unsigned induced(unsigned g,const int *p,int n){unsigned v=0;for(int j=1;j<n;j++)for(int i=0;i<j;i++)v|=edge(g,p[i],p[j])<<pos(i,j);return v;}
int main(int argc,char**argv){
    if(argc!=4)return 1;ifstream in(argv[1]);vector<unsigned> graphs;string code;
    while(in>>code){unsigned g=0;for(int j=0;j<28;j++)if((code[1+j/6]-63)&(32>>(j%6)))g|=1<<j;graphs.push_back(g);}
    vector<int> all(32768),demand(1024,-1);for(int g=0;g<32768;g++)if((all[g]=cycle_plus_isolate(g,6))){if(demand[g&1023]!=-1)throw runtime_error("multiple extensions");demand[g&1023]=g>>10;}
    vector<vector<int>> accepted(256),realized(65536);
    for(int need=0;need<256;need++)for(int h=0;h<256;h++)if((h&need)==need)accepted[need].push_back(h);
    for(int p=0;p<256;p++)for(int n=0;n<256;n++)if(!(p&n))for(int h:accepted[p])if(!(h&n))realized[256*n+p].push_back(h);
    vector<array<int,8>> triples,quads;
    array<int,8> p{0,1,2,3,4,5,6,7};
    do{if(is_sorted(p.begin()+3,p.end()))triples.push_back(p);if(is_sorted(p.begin()+4,p.end()))quads.push_back(p);}while(next_permutation(p.begin(),p.end()));
    vector<int> counts(graphs.size()*2120),conditional(graphs.size()*2048);
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t row=0;row<graphs.size();row++){
        unsigned g=graphs[row];int *local=&counts[2120*row],*weighted=&conditional[2048*row];
        for(auto r:quads){
            array<int,6> s{r[0],r[1],r[4],r[5],r[6],r[7]};int f=induced(g,s.data(),6);
            if(all[f]!=all[f^1])local[induced(g,r.data(),4)]+=24*(all[f]-all[f^1]);
        }
        for(auto r:triples){
            int ar=induced(g,r.data(),3),tail=induced(g,r.data()+3,5),req=demand[tail];
            int seen=0,y=0,no=0;for(int j=0;j<5;j++){
                int sig=0;for(int i=0;i<3;i++)sig|=edge(g,r[3+j],r[i])<<i;
                int mask=1<<sig;seen|=mask;if(req>=0){if(req&(1<<j))y|=mask;else no|=mask;}
            }
            local[2112+ar]+=120;
            if(req>=0 && !(y&no))for(int h:realized[256*no+y])local[64+256*ar+h]+=120;
            int coefficient=120*(1-26*int(cycle_plus_isolate(tail,5)));
            for(int h:accepted[seen])weighted[256*ar+h]+=coefficient;
        }
    }
    ofstream s(argv[2],ios::binary),f(argv[3],ios::binary);s.write((char*)counts.data(),counts.size()*sizeof(int));f.write((char*)conditional.data(),conditional.size()*sizeof(int));if(!s||!f)return 1;
    cout<<"Checked "<<graphs.size()<<" hosts using subsets; computed conditional pentagon inequalities.\n";
}
