// Conditional flag distributions and the one-edge differences used in the search.
#include "../certificate/flag_basis.hpp"
#include <map>
#include <set>

using Triple = array<int,3>;
using Distribution = map<int,Triple>;
using Rows = map<int,set<vector<Entry>>>;

bool exceptional(int a, int b) {
    if (a>b) swap(a,b);
    return (a==2 || a==3) && (b==6 || b==7);
}

void insert_row(Rows& rows, int type, const Distribution& values) {
    vector<Entry> row;
    for (const auto& [code,v]:values) {
        if (v!=Triple{}) row.push_back({code,v[0],v[1],v[2]});
    }
    if (!row.empty()) rows[type].insert(row);
}

void emit(const Graph& template_graph, const FlagBasis& basis) {
    int t=basis.t, q=basis.q;
    Rows rows;
    for (int assignment=0; assignment<(1<<(3*t)); ++assignment) {
        Order parts{};
        vector<int> eligible_pairs;
        for (int j=0; j<t; ++j) {
            parts[j]=(assignment>>(3*j))&7;
            for (int i=0; i<j; ++i)
                if (exceptional(parts[i],parts[j])) eligible_pairs.push_back(1<<(pairs(j)+i));
        }
        int initial=induced_mask(template_graph,parts,t);
        set<int> types;
        auto add_type=[&](int mask) {
            if (basis.roots[mask].representative==mask) types.insert((t<<16)|mask);
        };
        add_type(initial);
        bool unmarked=!types.empty();
        for (size_t i=0; i<eligible_pairs.size(); ++i) {
            add_type(initial^eligible_pairs[i]);
            for (size_t j=0; j<i; ++j) add_type(initial^eligible_pairs[i]^eligible_pairs[j]);
        }
        if (types.empty()) continue;
        Distribution base;
        map<int,Distribution> differences;
        for (int ext=0; ext<(1<<(3*q)); ++ext) {
            int power=0;
            for (int j=0; j<q; ++j) {
                parts[t+j]=(ext>>(3*j))&7;
                power+=(parts[t+j]&2)!=0;
            }
            int raw=induced_mask(template_graph,parts,t+q)>>pairs(t);
            int code=basis.extensions[raw], k=power%3, weight=1<<(power/3);
            base[code][k]+=weight;
            if (!unmarked) continue;
            for (int j=t; j<t+q; ++j) for (int i=0; i<j; ++i) {
                if (!exceptional(parts[i],parts[j])) continue;
                int group=i<t ? 8*i+parts[j] : 64+8*min(parts[i],parts[j])+max(parts[i],parts[j]);
                int changed=basis.extensions[raw^(1<<(pairs(j)-pairs(t)+i))];
                differences[group][changed][k]+=weight;
                differences[group][code][k]-=weight;
            }
        }
        for (int type:types) insert_row(rows,type,base);
        for (const auto& [group,values]:differences) insert_row(rows,(t<<16)|initial,values);
    }
    for (const auto& [type,unique]:rows) for (const auto& row:unique) {
        int32_t header[]={type,static_cast<int32_t>(row.size())};
        write_ints(header,2);
        for (const auto& entry:row) write_ints(entry.data(),4);
    }
}

int main() {
    Graph graph{};
    for (int j=1; j<8; ++j) for (int i=0; i<j; ++i) {
        bool edge_of_F=j-i==1 || j-i==7 || (i<=1 && j==i+4);
        graph[i][j]=graph[j][i]=!edge_of_F;
    }
    for (int t:{0,2,4,6}) emit(graph,FlagBasis(t));
}
