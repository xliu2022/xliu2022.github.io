#include "flag_basis.hpp"

int main() {
    vector<FlagBasis> bases;
    for (int t:{0,2,4,6}) bases.emplace_back(t);
    string line;
    while (getline(cin,line)) {
        if (line.size()!=6 || line[0]!='G') return 2;
        int mask=0;
        for (int i=0; i<28; ++i) mask |= (((line[1+i/6]-63) >> (5-i%6)) & 1) << i;

        vector<Entry> entries;
        Graph graph=from_mask(mask,8);
        for (const auto& basis:bases) basis.count(graph,entries);
        sort(entries.begin(),entries.end());
        vector<Entry> combined;
        for (const auto& entry:entries) {
            if (!combined.empty() && equal(entry.begin(),entry.begin()+3,combined.back().begin()))
                combined.back()[3]+=entry[3];
            else
                combined.push_back(entry);
        }
        int32_t count=combined.size();
        write_ints(&count,1);
        for (const auto& entry:combined) write_ints(entry.data(),entry.size());
    }
}
