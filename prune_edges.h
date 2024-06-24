#ifndef PRUNE_H
#define PRUNE_H

#include <iostream>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <functional>
#include <boost/functional/hash.hpp>
#include "flat_hash_map/flat_hash_map.hpp"

// #include <vector>
// #include <unordered_map>
// #include <unordered_set>
// #include <queue>
// #include <functional>
// #include <algorithm>
// #include <boost/functional/hash.hpp>
// #include <iostream>
// #include <flat_hash_map/flat_hash_map.hpp>



struct Edge {
    int u, v;
    double weight;
    bool operator>(const Edge& other) const {
        return weight > other.weight;
    }
};

std::vector<Edge> _prune_edges(const std::vector<int>& nodes, const std::vector<std::pair<int, int>>& ij, const std::vector<double>& weight);

#endif // PRUNE_H