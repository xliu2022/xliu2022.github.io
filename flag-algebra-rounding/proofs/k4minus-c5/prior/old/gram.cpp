#include "basic.hpp"
struct Rot {int p,q;};
struct Orb {int id=-1; vector<Rot> v;};
Orb orb[3][2401][16]; // root canonical maps, fixing extension indices
int no=0,flagbase=0;
vector<map<int,int>> tabs;
vector<int> types;
int flag(int block,int j){
 auto&d=tabs[block];
 auto it=d.find(j);if(it!=d.end())return it->second;
 d[j]=flagbase;types.push_back(block);return flagbase++;
}
void roots(int k){
 for(int c=0;c<pw[k];c++)for(int g=0;g<1<<dim[k];g++)if(valid(g)&&orb[k/2][c][g].id<0){
   int b=no++;tabs.emplace_back();
   for(int pi:ps[0][k])for(int qi=0;qi<42;qi++){
     auto&p=perm[pi];auto&q=aut[qi];
     auto&x=orb[k/2][change(c,p,q,k)][fast(g,pi)];
     assert(x.id<0||x.id==b); x.id=b;
     Perm inv;Aut iq;for(int j=0;j<6;j++)inv[p[j]]=j;
     for(int j=0;j<7;j++)iq[q[j]]=j;
     x.v.push_back({int(lower_bound(perm.begin(),perm.end(),inv)-perm.begin()),int(find(aut.begin(),aut.end(),iq)-aut.begin())});
   }
 }
}
struct Term{int r,x,y,w;};
vector<Term> mat;
int code[3][16807][1024];int opp[3];
int get(int k,int c,int g){
 int n=(6+k)/2;
 c=c%pw[n];g&=(1<<dim[n])-1;
 int& a=code[k/2][c][g];if(a)return a;
 bool ok=false;for(int j=0;j<dim[n];j++)ok|=def(c,g,j);
 if(!ok)return a=-1;
 int z=(c<<10)|g;
 if(n-k==2){
   Perm p=perm[0];swap(p[k],p[k+1]);
   z=min(z,(change(c,p,aut[0],n)<<10)|image(g,p));
 }
 return a=z+1;
}
void gen(int k){
 roots(k);
 int n=(6-k)/2;
 vector<pair<int,int>> ls;
 for(int r=0;r<64;r++)if(bits(r)==k)
    for(int a=0;a<64;a++)if(!(a&r)&&bits(a)==n&&a<(63^r^a)){
       int b=63^r^a;
       auto which=[&](int i,int j){
          Perm p;int s=0;for(int v:{r,i,j})for(int u=v;u;u&=u-1)p[ct(u)]=s++;
          return int(lower_bound(perm.begin(),perm.end(),p)-perm.begin());
       };
       ls.push_back({which(a,b),which(b,a)});
    }
 long long n0=mat.size();
 for(int i=0;i<int(rows.size());i++){
    auto&h=rows[i];
    vector<array<int,3>> out;
    for(auto [p,q]:ls){
       int x=change(h.c,perm[p],aut[0],6),y=change(h.c,perm[q],aut[0],6);
       int a=fast(h.g,p),b=fast(h.g,q);
       if(get(k,x,a)<0||get(k,y,b)<0)continue;
       auto& v=orb[k/2][x%pw[k]][a&((1<<dim[k])-1)];
       assert(v.id>=0&&!v.v.empty()&&1008%v.v.size()==0);
       for(auto [pi,qi]:v.v){
          auto z=[&](int c,int g){int t=get(k,change(c,perm[pi],aut[qi],3+k/2),fast(g,pi));assert(t>0);return flag(v.id,t);};
          int l=z(x,a),m=z(y,b);
          out.push_back({min(l,m),max(l,m),1008/int(v.v.size())});
       }
    }
    sort(out.begin(),out.end());
    for(auto [x,y,w]:out)if(!mat.empty()&&mat.back().r==i&&mat.back().x==x&&mat.back().y==y)mat.back().w+=w;else mat.push_back({i,x,y,w});
 }
 cerr<<"r="<<k<<" columns "<<flagbase<<" root orbits "<<no<<" terms "<<mat.size()-n0<<endl;
}
int main(){
 init();generate();gen(4);int start2=no;gen(2);
 stable_sort(mat.begin(),mat.end(),[](const Term&a,const Term&b){return a.r<b.r;});
 dump("gram.bin",mat);dump("flags.bin",types);
 ofstream fp("flags.txt");for(int i=0;i<no;i++)for(auto &z:tabs[i])fp<<(i<start2?4:2)<<" "<<((z.first-1)>>10)<<" "<<((z.first-1)&1023)<<" "<<z.second<<"\n";assert(fp);
 for(auto&t:tabs)cerr<<t.size()<<" ";cerr<<endl;
}
