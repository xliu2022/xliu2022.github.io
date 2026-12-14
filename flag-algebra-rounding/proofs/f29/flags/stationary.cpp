// Eight-vertex necessary conditions for a maximizer, obtained by integrating
// pair flips and by trying all 256 row functions relative to three anchors.
#define main catalogue_verification_driver
#include "products_permutation.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=3)return 1;
    std::ifstream in(argv[1]);std::vector<unsigned> hosts;std::string code;
    while(in>>code){unsigned g=0;for(int j=0;j<28;j++)if((code[1+j/6]-63)&(32>>(j%6)))g|=1u<<j;hosts.push_back(g);}
    const auto perm=build_actions();std::vector<int> required(1024,-2),hits(32768);
    for(int p=0;p<32768;p++){
        int degrees[6]={};for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(p&(1<<bit(i,j))){degrees[i]++;degrees[j]++;}
        std::sort(degrees,degrees+6);
        if(std::equal(degrees,degrees+6,std::array<int,6>{0,2,2,2,2,2}.begin())){
            hits[p]=1;int &r=required[p&1023];if(r!=-2)throw std::runtime_error("nonunique C5 extension");r=p>>10;
        }
    }
    unsigned pairmask=(1u<<bit(0,1))|(1u<<bit(0,6))|(1u<<bit(1,6))|(1u<<bit(0,7))|(1u<<bit(1,7))|(1u<<bit(6,7));
    unsigned tailmask=0,sigmask[5]={};for(int j=3;j<8;j++){for(int i=3;i<j;i++)tailmask|=1u<<bit(i,j);for(int i=0;i<3;i++)sigmask[j-3]|=1u<<bit(i,j);}
    std::array<std::vector<int>,65536> models;
    for(int neg=0;neg<256;neg++)for(int pos=0;pos<256;pos++)if(!(pos&neg)){
        for(int h=0;h<256;h++)if((h&pos)==pos&&!(h&neg))models[(neg<<8)|pos].push_back(h);
    }
    const int width=64+8*256+8;
    std::vector<int> table(hosts.size()*width);
    #pragma omp parallel for schedule(dynamic,2)
    for(unsigned row=0;row<hosts.size();row++){
        int *out=table.data()+row*width;unsigned m=hosts[row];const unsigned* piece[4];
        for(int i=0;i<4;i++)piece[i]=&perm[(128*i+((m>>(7*i))&127))*orders];
        for(int p=0;p<orders;p++){
            unsigned g=piece[0][p]|piece[1][p]|piece[2][p]|piece[3][p];
            unsigned f=g&32767;int h=hits[f]-hits[f^1];if(h)out[compress(g,pairmask)]+=h;
            auto anchor=g&7;++out[64+2048+anchor];
            int demand=required[compress(g,tailmask)];if(demand<0)continue;
            int pos=0,neg=0;for(int i=0;i<5;i++){
                int j=1<<compress(g,sigmask[i]);if(demand>>i&1)pos|=j;else neg|=j;
            }
            if(pos&neg)continue;
            for(auto h:models[(neg<<8)|pos])++out[64+anchor*256+h];
        }
    }
    std::ofstream file(argv[2],std::ios::binary);file.write(reinterpret_cast<char*>(table.data()),table.size()*sizeof(int));
    check(bool(file)&&hosts.size()==12346,"output");std::cout<<"Checked pair changes and three-root replacement on all "<<hosts.size()<<" hosts.\n";return 0;
}
