// Exact integer evaluations of the two polynomials on rational lattices of denominators 1,...,5.
// These evaluations are later polarized to give simplex Bernstein coefficients.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;using Z=int64_t;using Row=array<Z,2>;using Exp=array<int,10>;
using Route=array<int,6>;array<vector<Exp>,11> terms;array<vector<Route>,10> routes;
int power(int x,int d){int r=1;while(d--)r*=x;return r;}
void init(int k){
    Exp e{};auto gen=[&](auto&& self,int j,int left)->void{
        if(j==10){terms[k].push_back(e);return;}for(int n=0;n<=left;n++){e[j]=n;self(self,j+1,left-n);}
    };gen(gen,k,5);
}
int main(int argc,char**argv){
    if(argc!=3)return 1;ifstream in(argv[1]);map<Exp,Row> poly;Exp e;
    while(in>>e[0]){for(int j=1;j<10;j++)in>>e[j];Row r;in>>r[0]>>r[1];poly[e]=r;}
    for(int k=0;k<=10;k++)init(k);
    for(int k=0;k<10;k++){
        map<Exp,int> index;for(int h=0;h<(int)terms[k].size();h++)index[terms[k][h]]=h;
        for(auto a:terms[k+1]){
            Route v;v.fill(-1);for(int t=0;t<=5;t++){a[k]=t;auto i=index.find(a);if(i!=index.end())v[t]=i->second;}
            routes[k].push_back(v);
        }
    }
    for(int d=1;d<=5;d++){
        vector<Row> grid(power(d+1,10));
        vector<Row> seed;
        for(auto a:terms[0]){auto v=poly[a];int deg=0;for(int x:a)deg+=x;for(Z&b:v)b*=power(d,5-deg);seed.push_back(v);}
        auto descend=[&](auto&& self,int k,int code,const vector<Row>&p)->void{
            if(k==10){grid[code]=p[0];return;}
            vector<Row> child(routes[k].size());
            for(int q=0;q<=d;q++){
                for(size_t i=0;i<child.size();i++){auto&r=routes[k][i];Row v{};
                    for(int j=5;j>=0;j--)if(r[j]>=0)for(int c=0;c<2;c++)v[c]=v[c]*q+p[r[j]][c];child[i]=v;}
                self(self,k+1,code*(d+1)+q,child);
            }
        };
        #pragma omp parallel for schedule(dynamic,1)
        for(int i=0;i<(d+1)*(d+1);i++){
            vector<Row> v=seed;for(int k=0;k<2;k++){
                int q=k?i%(d+1):i/(d+1);vector<Row> child(routes[k].size());
                for(size_t j=0;j<child.size();j++){auto&r=routes[k][j];Row z{};
                    for(int a=5;a>=0;a--)if(r[a]>=0)for(int c=0;c<2;c++)z[c]=z[c]*q+v[r[a]][c];child[j]=z;}v.swap(child);
            }descend(descend,2,i,v);
        }
        ofstream out(string(argv[2])+to_string(d),ios::binary);out.write((const char*)grid.data(),grid.size()*sizeof(Row));
        if(!out)throw runtime_error("grid write");cout<<d<<' '<<grid.size()<<'\n';
    }
}
