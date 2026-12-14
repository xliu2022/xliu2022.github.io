// Cross-check the signed probe table using sorted tails and forward differences.
#define main historical_census
#include "independent.cpp"
#undef main
void check_mixed(string path){
 map<Key,int> expected,actual;ifstream f(path);int k;
 while(f>>k){Key key(2+2*k+14);key[0]=k;for(size_t i=1;i<key.size();i++)f>>key[i];int z;f>>z;if(!expected.emplace(key,z).second)throw runtime_error("duplicate mixed row");}
 for(int root:{1,7})for(k=1;k<=4;k++){
  Key colors(4),actual_pat(4);
  auto go=[&](auto&&s,int n,int lo)->void{
   if(n!=4){for(int h=lo;h<10;h++){colors[n]=h;s(s,n+1,n+1==k?0:h);}return;}
   auto gs=completions(colors,4);Key counts(10);for(int n=k;n<4;n++)counts[colors[n]]++;
   int multiplicity=fact(4-k);for(int n:counts)multiplicity/=fact(n);
   for(int raw=0;raw<256;raw++){
    int specified=0,changes[4]={};Key key{k,root},tail(4);bool valid=true;
    for(int n=0;n<4;n++){
      int p=(raw>>(2*n))&3;actual_pat[n]=p;
      if(n<k){key.push_back(colors[n]);key.push_back(p);if(n&&colors[n-1]==colors[n]&&actual_pat[n-1]>p)valid=false;}
      for(int r=0;r<2;r++){
        int a=(p>>r)&1,b=rule(r?root:0,colors[n]);
        if(b<0){b=a;if(n>=k){tail[2*r]++;tail[2*r+1]+=a;}}
        if(a!=b)changes[n]|=edgebit(n,4+r);if(b)specified|=edgebit(n,4+r);
      }if((changes[n]!=0)!=(n<k))valid=false;
    }
    if(!valid)continue;key.insert(key.end(),counts.begin(),counts.end());key.insert(key.end(),tail.begin(),tail.end());
    int worst=-20;
    for(int g:gs){int val[16]={},gm[16]={specified|g};for(int z=0;z<(1<<k);z++){
       if(z){int low=__builtin_ctz((unsigned)z);gm[z]=gm[z^(1<<low)]^changes[low];}
       val[z]=pref(gm[z],rule(0,root));
     }for(int h=0;h<k;h++)for(int z=0;z<(1<<k);z++)if(z&(1<<h))val[z]-=val[z^(1<<h)];
     worst=max(worst,-val[(1<<k)-1]);}
    actual[key]+=multiplicity*worst;
   }
  };go(go,0,0);
 }
 for(auto it=actual.begin();it!=actual.end();)if(!it->second)it=actual.erase(it);else ++it;
 if(actual!=expected)throw runtime_error("signed forward differences differ");
}
int main(int argc,char**v){if(argc!=2)return 1;int n=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)mask[n++]=(1<<i)|(1<<j);
 for(int h=0;h<32768;h++)targets[h]=identify(h,26);check_mixed(v[1]);cout<<"PASS independent signed multilinear census\n";}
