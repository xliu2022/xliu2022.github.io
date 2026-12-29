#pragma once
// A bit code is a labelled graph on the eight ground symbols. Generate
// its orbit via (01) and (01234567) and check the entire census.
vector<uint16_t> orbit(const vector<M>& codes){
 M lut[2][4][256]={};
 for(int k:{0,1})for(int a=0;a<4;a++)for(int b=0;b<256;b++){
  auto f=[&](int u){return k?(u+1)%8:(u<=1?1-u:u);};
  for(int j=1;j<8;j++)for(int i=0;i<j;i++){
   int t=pos(i,j);
   if(t/8==a&&(b>>(t%8)&1))lut[k][a][b]|=1u<<pos(f(i),f(j));
  }
 }
 vector<uint16_t> mp(1u<<28,65535);
 M total=0;
 for(unsigned z=0;z<codes.size();z++){
  vector<M> q{codes[z]};assert(mp[q[0]]==65535);mp[q[0]]=z;
  for(unsigned a=0;a<q.size();a++)for(int k:{0,1}){
   M s=q[a];const auto&r=lut[k];
   M t=r[0][s&255]|r[1][s>>8&255]|r[2][s>>16&255]|r[3][s>>24];
   if(mp[t]==65535){mp[t]=z;q.push_back(t);}
   assert(mp[t]==z);
  }
  assert(40320%q.size()==0);
  total+=q.size();
 }
 assert(total==1u<<28);
 cout<<"Checked "<<total<<" labelled codes"<<endl;
 return mp;
}
