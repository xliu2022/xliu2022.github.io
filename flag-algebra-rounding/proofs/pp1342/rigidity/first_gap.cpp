// Exclude a nonempty prefix Z before the first complete right layer.
// Box coordinates: left width, top width, first right layer width.
#include "grid.hpp"
using Box=array<I,3>;
I span(I x,I y){return {x.l,y.h};}
I positive(I x){return {max(x.l,L(0)),max(x.h,L(0))};}
I greater(I x,I y){return {max(x.l,y.l),max(x.h,y.h)};}
I smaller(I x,I y){return {min(x.l,y.l),min(x.h,y.h)};}
int check(Box box){
 auto [l,d,b]=box;
 I t=l+d;
 if(!t.trim(span(R(714,1000),R(742,1000))))return 0;
 I h=smaller(R(1,5),d-l+R(3,1000))-b;
 if(!h.trim(pos))return 0;
 I D=d*(l-d*half);
 I F=D-b*l+b*b*half+R(3462,100000000)+R(1,10)*b*h;
 I c1=ratio(4*positive(d-2*b)*positive(d-2*b)*positive(l-2*b),R(3,100));
 if((F-R(112,1000)*c1).h<0)return 1;
 I cut=l-b*half;
 I A=(l+h)*b*half+ratio(b*cut*cut,4*(d-l*half+b));
 I c2=smaller(R(1,12),ratio(b*positive(D-A),D));
 if((F-R(112,1000)*c2).h<0)return 2;
 return -1;
}
uint64_t cnt[3];
void run(Box x,int depth){
 int c=check(x);
 if(c>=0){++cnt[c];return;}
 assert(depth<100);
 int k=0;for(int i=1;i<3;i++)if(x[i].h-x[i].l>x[k].h-x[k].l)k=i;
 L m=(x[k].h+x[k].l)/2;
 Box y=x;x[k].h=m;y[k].l=m;
 run(x,depth+1);run(y,depth+1);
}
int main(){
 run({span(R(270,1000),R(335,1000)),span(R(395,1000),R(469,1000)),span(R(1,12),R(1,5))},0);
 cout<<"PASS Z empty, leaves "<<cnt[0]<<" "<<cnt[1]<<" "<<cnt[2]<<", nodes "<<2*(cnt[0]+cnt[1]+cnt[2])-1<<endl;
}
