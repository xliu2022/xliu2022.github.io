// Retain all root rates when charging a non-disjoint family of tail errors.
// Reuse the original positive-mixture test and the independently verified mass bounds.
#define main previous_cover_entry
#ifdef F26_DIRECT_BASE
#include F26_DIRECT_BASE
#else
#include "../local/refined_cover.cpp"
#endif
#undef main

vector<array<int32_t,2>> charge;
vector<array<int,10>> elevation;
int mass_depth=0;
vector<Grid> remainders[6];
int negppm=-1,posppm=0;
Z box_support(array<Z,10> v,bool upper,int depth){
    if(!upper)for(Z &x:v)x=-x;
    sort(v.begin(),v.end(),greater<Z>());
    Z mass=10*Z(negppm),width=negppm+posppm;
    Z value=-Z(negppm)*accumulate(v.begin(),v.end(),Z(0));
    for(Z x:v){Z add=min(width,mass);value+=add*x;mass-=add;}
    if(mass||value<0)throw runtime_error("box support error");
    return value+10*Z(min(negppm,posppm))*depth;
}

void charge_loss(const V &ord,int type,vector<Z> &lower){
    int place[10],prefix[11]={};
    place[9]=1;
    for(int i=8;i>=0;i--)place[i]=4*place[i+1];
    for(int i=0;i<10;i++)prefix[i+1]=prefix[i]+place[type<0?ord[i]:mp[type][ord[i]]];
    vector<int> cubic;
    for(auto a:mon[3])cubic.push_back(charge[prefix[a[0]]+prefix[a[1]]+prefix[a[2]]][type>=0]);
    for(size_t k=0;k<lower.size();k++){
        Z sum=0;
        for(int i:elevation[k])sum+=cubic[i];
        lower[k]-=24*Z(eps)*sum;
    }
}

Family mass_data(const V&o,int c){
    bool upper=c<0;int offset=upper?3:0;
    auto center=values(o,upper?nullptr:mp[c],0,extra[offset]);
    auto rem=values(o,upper?nullptr:mp[c],1,extra[offset]);
    for(size_t k=0;k<center.size();k++){
        Z base=upper?lim0-center[k]*1000000:center[k]*1000000-minGain;
        center[k]=base-(rem[k]*taylor_error+4)/5;
    }
    if(negppm>=0){
        auto r=values(o,upper?nullptr:mp[c],!upper,remainders);
        for(size_t k=0;k<center.size();k++)
            center[k]=max(center[k],upper?lim0-r[k]:r[k]-minGain);
    }
    charge_loss(o,c,center);
    Family res{center};
    for(int i=0;i<10;i++){
        if(upper)res.push_back(values(o,mp[i],0,extra[4]));
        else{
            int rep=i==c?0:(labels[i]&labels[c])?1:7;
            res.push_back(values(o,maps[c][i],rep==1,extra[rep==7?2:1]));
        }
    }
    return res;
}

// Floor each coordinate after a midpoint operation. Lower channels stay lower.
// Each true gradient coordinate differs from the floored one by less than depth.
bool visit_mass(const Family&f,const Shape&sh,int depth,int &nodes){
    Table lo(3003);
    for(int col=0;col<2;col++){
        int u=43+11*col;
        for(int k=0;k<3003;k++){
            W sum=0,sq=0;array<Z,10> grads{};
            for(int j=1;j<=10;j++){Z x=f[u+j][k];sum+=x;sq+=W(x)*x;grads[j-1]=x;}
            W var=10*sq-sum*sum;
            // Each of the 45 pairwise differences has uncertainty at most depth.
            // Using the centered differences avoids a loss at equal class gradients.
            if(depth){
                Z mx=0,mn=numeric_limits<Z>::max();Z high=numeric_limits<Z>::min();
                for(int j=1;j<=10;j++){mn=min(mn,f[u+j][k]);high=max(high,f[u+j][k]);}
                mx=high-mn;
                var+=45*W(depth)*(2*mx+depth);
            }
            Z pen=ceil_sqrt(W(10000000)*massppm*var);
            if(negppm>=0)pen=min(pen,10*box_support(grads,col==0,depth));
            Z val=max(f[col][k],f[u][k]-pen);
            for(int j=0;j<10;j++){
                int a=3+20*col+2*j;
                val+=shared_floor*min(f[a][k],f[a+1][k]);
            }
            lo[k][col]=val;
        }
    }
    for(int k=0;k<3003;k++)lo[k][2]=f[2][k];
    if(closed(lo)){++nodes;return true;}
    if(depth==mass_depth){
        int n=0;bool ok=visit(lo,sh,0,n);nodes+=n;return ok;
    }
    // Alternate subdivision along high-variation edges with the long diagonal.
    int ai=0,bi=10;
    if(depth>=2){
        double best=-1;
        for(int i=0;i<11;i++)for(int j=0;j<i;j++){
            double a=0;for(int c=0;c<10;c++){double x=sh[i][c]-sh[j][c];a+=x*x;}
            if(a>best){best=a;ai=i;bi=j;}
        }
    }
    for(int side=0;side<2;side++){
        int i=side?ai:bi,j=side?bi:ai;
        auto shape=sh;
        for(int c=0;c<10;c++)shape[i][c]=(sh[i][c]+sh[j][c])/2;
        Family next(f.size(),vector<Z>(3003));
        for(size_t channel=0;channel<f.size();channel++)for(int h=0;h<3003;h++){
            auto& r=routes[i][j][h];Z val=0;
            for(int v=0;v<=r.len;v++)val+=bin[r.len][v]*f[channel][r.ix[v]];
            next[channel][h]=floorDiv(val,1<<r.len);
        }
        if(!visit_mass(next,shape,depth+1,nodes))return false;
    }
    return true;
}
Table comparisons(const V&o,int j,const vector<Z>&u,const vector<Z>&gain){
    Table t(3003);
    for(size_t n=0;n<t.size();n++){
        int sum=0,sq=0;array<Z,10> ds{};
        for(int k=0;k<10;k++)if(j!=o[k]){
            int v=0;for(int h:mon[5][n])v+=((k<h)!=(!(labels[j]&labels[o[k]])));
            ds[o[k]]=v;sq+=v*v;sum+=v;
        }
        constexpr Z den=250000000;
        W r2=W(unit)*unit*massppm*(10*sq-sum*sum);
        Z pen=ceil_sqrt((r2+den-1)/den);
        Z d=min((unit/5000000)*(100000+radius)*sum,unit/50*sum+pen);
        if(negppm>=0)d=min(d,unit/50*sum+(unit/5000000)*box_support(ds,true,0));
        t[n]={u[n],gain[n],unit/1000000*delta-d};
    }
    return t;
}
int classify(int index,int&nodes){
    auto o=orders[index];auto u=polar(o,-1);sharpen(o,-1,u);charge_loss(o,-1,u);
    if(shared_floor&&!refine_depth)common_pair(o,-1,u);
    if(*min_element(u.begin(),u.end())>0)return 1;
    Family up,um;
    if(refine_depth)up=pair_data(o,-1);
    if(mass_depth)um=mass_data(o,-1);
    Shape sh{};
    for(int h=0;h<10;h++){sh[h+1]=sh[h];sh[h+1][o[h]]=1;}
    array<pair<int,int>,10> candidates{};
    for(int j=0;j<10;j++){
        int dist[11]={};
        for(int h=0;h<11;h++)for(int k=0;k<10;k++)if(o[k]!=j)
            dist[h]+=((k<h)!=(!(labels[j]&labels[o[k]])));
        candidates[j]={100*(*min_element(dist,dist+11))+dist[3]+dist[4],j};
    }
    sort(candidates.begin(),candidates.end());
    for(auto [score,j]:candidates){
        if(score>candidates[0].first+100)break;
        auto g=polar(o,j);sharpen(o,j,g);charge_loss(o,j,g);
        if(shared_floor&&!refine_depth)common_pair(o,j,g);
        auto t=comparisons(o,j,u,g);
        if(refine_depth){
            Family f{u,g,{}};
            for(auto&r:t)f[2].push_back(r[2]);
            f.insert(f.end(),up.begin(),up.end());
            auto gp=pair_data(o,j);f.insert(f.end(),gp.begin(),gp.end());
            if(mass_depth){
                f.insert(f.end(),um.begin(),um.end());
                auto gm=mass_data(o,j);f.insert(f.end(),gm.begin(),gm.end());
                if(visit_mass(f,sh,0,nodes))return 3;
            }else if(split_check(f,sh,0,nodes))return 3;
        }else{
            if(closed(t))return 2;
            int num=0;bool good=visit(t,sh,0,num);nodes+=num;if(good)return 3;
        }
    }
    return 0;
}
void load_table(vector<Grid> &dst,string file,int d){
#ifdef F26_DIRECT_BASE
    if(d!=5)return;
    file=file.substr(0,file.size()-2)+".polar";
#endif
    size_t n=1;
    for(int i=0;i<10;i++)n*=d+1;
    dst.resize(n);ifstream in(file,ios::binary);
    in.read((char*)dst.data(),n*sizeof(Grid));
    if(!in)throw runtime_error("unreadable lattice "+file);
}
int main(int argc,char**argv){
    if(argc!=14)return 1;
    string dir=argv[1];massppm=stoi(argv[3]);eps=stoi(argv[4]);delta=stoi(argv[5]);
    radius=stoi(argv[6]);taylor_error=stoi(argv[7]);shared_floor=stoi(argv[8]);
    batch0=stoi(argv[9]);batch1=stoi(argv[10]);limit=stoi(argv[11]);refine_depth=stoi(argv[12]);
    int skip=stoi(argv[13]);if(skip<1)throw runtime_error("stride");
    if(refine_depth<0){mass_depth=-refine_depth;refine_depth=mass_depth;}
    lim0=Z(W(unit)*480/11111)-720*Z(eps)*eps;
    minGain=1440*Z(eps)*eps;
    initialize();
    if(getenv("F26_VERTEX_REMAINDER")){
        negppm=stoi(getenv("F26_NEG_PPM"));posppm=stoi(getenv("F26_POS_PPM"));
        string path=getenv("F26_VERTEX_REMAINDER");
        for(int d=1;d<=5;d++)load_table(remainders[d],path+to_string(d),d);
    }
    for(auto a:mon[5]){
        array<int,10> rec{};int n=0;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++)
            rec[n++]=dict[3].at({a[i],a[j],a[k],0,0});
        elevation.push_back(rec);
    }
    charge.resize(1<<20);ifstream inp(argv[2],ios::binary);
    inp.read((char*)charge.data(),charge.size()*sizeof(charge[0]));
    if(!inp)throw runtime_error("missing cubic polarizations");
    for(int d=1;d<=5;d++){
        string suffix="-"+to_string(d);
        load_table(grid[d],dir+"/root"+to_string(massppm)+suffix,d);
        for(int h=0;h<6;h++)load_table(extra[h][d],dir+"/d"+to_string(h)+suffix,d);
        for(int h=0;h<3;h++)load_table(shared_grid[h][d],dir+"/j"+to_string(h==2?7:h)+"b1"+suffix,d);
    }
    vector<int> selected;
    if(getenv("F26_VERTEX_INDICES")){
        ifstream in(getenv("F26_VERTEX_INDICES"));int i;
        while(in>>i){if(i<batch0||i>=batch1||i>=30240)throw runtime_error("index out of range");selected.push_back(i);}
        if(!in.eof()||!is_sorted(selected.begin(),selected.end())||
           adjacent_find(selected.begin(),selected.end())!=selected.end())throw runtime_error("invalid list of indices");
    }else for(int i=batch0;i<min(batch1,30240);i+=skip)selected.push_back(i);
    array<int,4> count{};Z nodes=0;vector<int> unresolved;
    #pragma omp parallel for schedule(dynamic,2)
    for(size_t z=0;z<selected.size();z++){int i=selected[z];
        int work=0,k=classify(i,work);
        #pragma omp critical
        {++count[k];nodes+=work;if(!k)unresolved.push_back(i);}
    }
    sort(unresolved.begin(),unresolved.end());
    cout<<"{\"mass_ppm\":"<<massppm<<",\"error_ppm\":"<<eps<<",\"deviation_ppm\":"<<delta
        <<",\"range\":["<<batch0<<","<<batch1<<"],\"stride\":"<<skip
        <<",\"budget\":"<<limit<<",\"split\":"<<(mass_depth?-mass_depth:refine_depth)
        <<",\"mass_box_ppm\":["<<negppm<<","<<posppm<<"],\"nodes\":"<<nodes
        <<",\"counts\":["<<count[0]<<","<<count[1]<<","<<count[2]<<","<<count[3]<<"],\"unresolved\":[";
    for(size_t i=0;i<unresolved.size();i++)cout<<(i?",":"")<<unresolved[i];
    cout<<"]}\n";
    return count[0]?2:0;
}
