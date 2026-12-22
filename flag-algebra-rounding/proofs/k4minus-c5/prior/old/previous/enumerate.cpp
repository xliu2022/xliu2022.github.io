// Independent enumeration by exact local capacities, colex labelling.
#define main smallmain
#include "templates.cpp"
#undef main
using masks=vector<U>;
struct Adjoin{
 int r,upper,cap[256],av[256],deg[8],pos[28];U g;
 vector<int> meet[28]; masks raw;
 void solve(int a,int x){
    int d=__builtin_popcount(x);if(d>upper)return;
    bool good=true;
    for(int i=0;i<r;i++)if(d>deg[i]+__builtin_popcount(x&pos[i])){good=false;break;}
    if(good)raw.push_back(g|(U(x)<<(r*(r-1)*(r-2)/6)));
    for(;a;a&=a-1){
       int b=__builtin_ctz(a),w=a&(a-1);
       bool ok=true;
       for(int k:meet[b]){
          int m=__builtin_popcount(x&av[k])+1;
          if(m>cap[k]){ok=false;break;}
          if(m==cap[k])w&=~av[k];
       }
       if(ok)solve(w,x|(1<<b));
    }
 }
 void init(int n){
   r=n;for(int i=0;i<r;i++)pos[i]=int(inc[i]>>56);
   for(int s:{3,4})for(int t:Q[r][s]){
     av[t]=ls[t];for(int u=av[t];u;u&=u-1)meet[__builtin_ctz(u)].push_back(t);
   }
 }
 void run(U b){
    g=b;upper=3*pc(b)/max(r-2,1);
    if(r==2)upper=1;
    for(int i=0;i<r;i++)deg[i]=pc(g&inc[i]);
    for(int s:{3,4})for(int t:Q[r][s]){
       cap[t]=2*(s-2)-pc(g&S[t]);
       assert(cap[t]>=1);
    }
    solve((1<<pid(r,0))-1,0);
 }
};
int main(int argc,char**argv){
 assert(argc==2);setup();masks parents{0};
 for(int n=2;n<=8;n++){
   masks raw;
   #pragma omp parallel
   {
    Adjoin a;a.init(n-1);
    #pragma omp for schedule(dynamic,1)
    for(int j=0;j<int(parents.size());j++)a.run(parents[j]);
    #pragma omp critical
    raw.insert(raw.end(),a.raw.begin(),a.raw.end());
   }
   if(n==8){
       assert(raw.size()==12050826);
       ofstream out(string(argv[1])+".raw",ios::binary);out.write((char*)raw.data(),8*raw.size());assert(out.good());
   }
   cerr<<n<<" extensions "<<raw.size();
   #pragma omp parallel for schedule(dynamic,128)
   for(int j=0;j<int(raw.size());j++)raw[j]=U(canon(raw[j],n));
   sort(raw.begin(),raw.end());raw.erase(unique(raw.begin(),raw.end()),raw.end());
   cerr<<" classes "<<raw.size()<<endl;swap(parents,raw);
 }
 assert(parents.size()==5704357);
 ofstream out(argv[1],ios::binary);out.write((char*)parents.data(),8*parents.size());assert(out.good());
}
