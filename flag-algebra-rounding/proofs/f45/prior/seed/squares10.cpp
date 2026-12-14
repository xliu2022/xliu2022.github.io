#include "deck.hpp"
#include <cstring>
#include <map>
#include <omp.h>
using namespace std;
struct Row{int64_t above;uint16_t cell[126];uint32_t fill;};static_assert(sizeof(Row)==264);
int main(int argc,char**argv){
    require(argc>=7,"map8, scores9, focus, work directory, optional integer Gram scale, chunks");
    ifstream l(argv[1],ios::binary),nine(argv[2]);vector<uint16_t> lu(1<<28);l.read((char*)lu.data(),2*lu.size());require(bool(l),"lookup");
    array<Word,9> d9;for(int i=0;i<9;i++)d9[i]=positions(9,511^(1<<i));
    array<Word,12346> lab;for(int i=0;i<12346;i++)lab[i]=mix(i+197);
    Index index;vector<Int> scores;string h,x,y;int s;while(nine>>h>>x>>y>>s){auto g=decode(h,9);Word code=0;for(Word d:d9)code+=lab[lu[extract(g,d)]];index.add(code,scores.size());scores.push_back(integer(x));}require(scores.size()==274668,"nine table");
    array<Word,45> cuts;int c=0;for(int j=1;j<10;j++)for(int i=0;i<j;i++)cuts[c++]=positions(10,1023^(1<<i)^(1<<j));
    array<array<Word,2>,126> split;int k=0;for(int m=1;m<1024;m+=2)if(__builtin_popcount(m)==5)split[k++]={positions(10,m),positions(10,1023^m)};
    int five[1024],id=0;fill(five,five+1024,-1);for(int g=0;g<1024;g++)if(five[g]<0){array<int,5> p{0,1,2,3,4};do{int m=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++)if(g>>pos(i,j)&1)m|=1<<pos(p[i],p[j]);five[m]=id;}while(next_permutation(p.begin(),p.end()));id++;}require(id==34,"five-point catalogue");
    const Int unit=Int(1)<<65,center=integer(argv[3]);array<int64_t,595> gram{};vector<int64_t> correction(12346);string config=argv[5];bool checking=config!="-";if(checking){ifstream f(config);for(auto &u:gram)f>>u;for(auto &u:correction)f>>u;require(bool(f),"Gram");}
    vector<Int> tops(argc-6);vector<string> peak(argc-6);vector<int> counts(argc-6);
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=6;t<argc;t++){
        string path=argv[t],name=path.substr(path.find_last_of('/')+1);ifstream in(path);ofstream out;
        if(!checking)out.open(string(argv[4])+"/"+name+".sq",ios::binary);string host;
        while(in>>host){
            Word g=decode(host,10);array<Word,10> hashes{};Int totalcorr=0;int k=0;for(int j=1;j<10;j++)for(int i=0;i<j;i++){int idx=lu[extract(g,cuts[k++])];Word z=lab[idx];if(checking)totalcorr+=correction[idx];hashes[i]+=z;hashes[j]+=z;}
            Int sum=0;for(Word h:hashes)sum+=scores[index.get(h)];Row row{};Int delta=sum-center;
            row.above=(delta>=0?(delta+unit-1)/unit:delta/unit);
            int64_t change=0;for(int i=0;i<126;i++){int u=five[extract(g,split[i][0])],v=five[extract(g,split[i][1])];if(u>v)swap(u,v);
                row.cell[i]=v*(v+1)/2+u;if(checking)change+=gram[row.cell[i]];}
            if(!checking)out.write((char*)&row,sizeof(row));
            // Gram entries are multiplied by 2^64 in the normalized 126*lift-denominator numerator.
            else{Int value=630*sum+5*(Int(1)<<64)*change+14*(Int(1)<<50)*totalcorr;if(!counts[t-6]||value>tops[t-6]){tops[t-6]=value;peak[t-6]=host;}}
            counts[t-6]++;
        }require(in.eof()&&counts[t-6]&&(checking||out.good()),"scan");
    }
    int total=0,at=0;for(size_t j=0;j<tops.size();j++){total+=counts[j];if(tops[j]>tops[at])at=j;}
    require(total==12005168,"ten-point coverage");cout<<total<<' '<<decimal(tops[at])<<' '<<peak[at]<<'\n';
}
