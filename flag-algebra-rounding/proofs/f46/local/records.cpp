// Export ONLY the result of the row-pattern generator.
#define main oldmain
#include "root.cpp"
#undef main
int main(int argc,char**argv) {
 assert(argc==2);init();ofstream f(argv[1]);
 for(auto t:sky) f<<"-1 "<<t.h<<" "<<t.v<<" "<<t.b<<" 0 -1\n";
 for(int i=0;i<28;i++)
    for(auto t:fees[i]) f<<i<<" "<<t.h<<" "<<t.v<<" "<<t.val<<" "<<t.t<<" "<<t.partner<<"\n";
 assert(f);return 0;
}
