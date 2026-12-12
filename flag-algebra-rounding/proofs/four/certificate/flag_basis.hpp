#pragma once
// Count the two-flag products on an eight-vertex host. A flag keeps its roots
// individually labelled. Unlabelled vertices of each extension may permute.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;

using Order = array<int,8>;
using Graph = array<array<int,8>,8>;
using Entry = array<int32_t,4>; // type, first flag, second flag, count

struct RootType {
    int representative = -1;
    vector<Order> labellings;
};

int pairs(int n) { return n*(n-1)/2; }

int factorial(int n) {
    int result = 1;
    for (int i=2; i<=n; ++i) result *= i;
    return result;
}

Order identity() {
    Order order;
    iota(order.begin(),order.end(),0);
    return order;
}

int induced_mask(const Graph& graph, const Order& order, int n) {
    int mask = 0;
    for (int j=1; j<n; ++j) {
        for (int i=0; i<j; ++i) mask |= graph[order[i]][order[j]] << (pairs(j)+i);
    }
    return mask;
}

Graph from_mask(int mask, int n) {
    Graph graph{};
    for (int j=1; j<n; ++j) {
        for (int i=0; i<j; ++i) graph[i][j] = graph[j][i] = (mask >> (pairs(j)+i)) & 1;
    }
    return graph;
}

struct FlagBasis {
    int t, q;
    vector<RootType> roots;
    vector<int> extensions;

    explicit FlagBasis(int root_size) : t(root_size), q((8-t)/2), roots(1 << pairs(t)) {
        // The first mask encountered in each orbit is its canonical representative.
        for (int mask=0; mask<int(roots.size()); ++mask) {
            if (roots[mask].representative>=0) continue;
            Graph graph=from_mask(mask,t);
            Order order=identity();
            do {
                int labelled=induced_mask(graph,order,t);
                Order inverse=identity();
                for (int j=0; j<t; ++j) inverse[order[j]]=j;
                roots[labelled].representative=mask;
                roots[labelled].labellings.push_back(inverse);
            } while (next_permutation(order.begin(),order.begin()+t));
        }
        extensions.resize(1 << (pairs(t+q)-pairs(t)));
        for (int mask=0; mask<int(extensions.size()); ++mask) {
            Graph graph=from_mask(mask << pairs(t),t+q);
            Order order=identity();
            int best=mask;
            do {
                best=min(best,induced_mask(graph,order,t+q) >> pairs(t));
            } while (next_permutation(order.begin()+t,order.begin()+t+q));
            extensions[mask]=best;
        }
    }

    int flag(const Graph& graph, const Order& order) const {
        int mask=0;
        for (int j=t; j<t+q; ++j) {
            for (int i=0; i<j; ++i) mask |= graph[order[i]][order[j]] << (pairs(j)-pairs(t)+i);
        }
        return extensions[mask];
    }

    void count(const Graph& graph, vector<Entry>& entries) const {
        for (unsigned root_set=0; root_set<256; ++root_set) {
            if (__builtin_popcount(root_set)!=t) continue;
            Order root_vertices{}, remaining{};
            int nr=0, count_remaining=0;
            for (int i=0; i<8; ++i) {
                if (root_set & (1U<<i)) root_vertices[nr++]=i;
                else remaining[count_remaining++]=i;
            }
            const auto& type=roots[induced_mask(graph,root_vertices,t)];
            int weight=factorial(t)*factorial(q)*factorial(q)/type.labellings.size();
            int tag=(t<<16) | type.representative;
            unsigned all=(1U<<count_remaining)-1;
            for (const auto& labelling:type.labellings) {
                Order order{};
                for (int i=0; i<t; ++i) order[i]=root_vertices[labelling[i]];
                int flags[256];
                for (unsigned subset=0; subset<=all; ++subset) {
                    if (__builtin_popcount(subset)!=q) continue;
                    int end=t;
                    for (int j=0; j<count_remaining; ++j) {
                        if (subset & (1U<<j)) order[end++]=remaining[j];
                    }
                    flags[subset]=flag(graph,order);
                }
                // Exactly one side of each partition contains remaining[0].
                // The symmetric Gram entry accounts for both orders.
                for (unsigned subset=1; subset<=all; subset+=2) {
                    if (__builtin_popcount(subset)!=q) continue;
                    int a=flags[subset], b=flags[all^subset];
                    entries.push_back({tag,min(a,b),max(a,b),2*weight});
                }
            }
        }
    }
};

void write_ints(const int32_t* data, size_t count) {
    if (fwrite(data,sizeof(int32_t),count,stdout)!=count) abort();
}

