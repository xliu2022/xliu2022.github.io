#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <numeric>
using namespace std;
int pairs(int n){return n*(n-1)/2;}
int bit(int a,int b){return pairs(max(a,b))+min(a,b);}
int main(int argc,char**argv){
 int n=stoi(argv[1]),bits=pairs(n),chunks=(bits+6)/7;ifstream in(argv[2]);vector<unsigned> hs;string s;
 while(in>>s){unsigned m=0;for(int i=0;i<bits;i++)m|=unsigned((s[1+i/6]-63)>>(5-i%6)&1)<<i;hs.push_back(m);}
 int np=1;for(int i=2;i<=n;i++)np*=i;vector<unsigned> tab(chunks*128*np);array<int,8> p{0,1,2,3,4,5,6,7};int iy=0;
 do{unsigned mv[32]{};for(int j=1;j<n;j++)for(int i=0;i<j;i++)mv[bit(i,j)]=1U<<bit(p[i],p[j]);
 for(int c=0;c<chunks;c++)for(int z=1;z<128;z++)tab[(128*c+z)*np+iy]=tab[(128*c+(z&(z-1)))*np+iy]|mv[7*c+__builtin_ctz(z)];
 iy++;}while(next_permutation(p.begin(),p.begin()+n));
 vector<uint16_t> ids(1U<<bits,65535);vector<int> orbit(hs.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int h=0;h<int(hs.size());h++){unsigned m=hs[h];const unsigned* a[4];for(int c=0;c<chunks;c++)a[c]=&tab[(128*c+((m>>(7*c))&127))*np];
 int au=0;for(int j=0;j<np;j++){unsigned w=0;for(int c=0;c<chunks;c++)w|=a[c][j];ids[w]=h;au+=m==w;}
 orbit[h]=np/au;}
 if(accumulate(orbit.begin(),orbit.end(),0)!=int(ids.size())||find(ids.begin(),ids.end(),65535)!=ids.end())return 2;
 ofstream o(argv[3],ios::binary);o.write((char*)ids.data(),ids.size()*2);ofstream d(argv[4]);for(int v:orbit)d<<v<<"\n";
 cout<<n<<" "<<hs.size()<<" "<<ids.size()<<"\n";
}
