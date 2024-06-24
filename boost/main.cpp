#include <iostream>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <functional>
#include <boost/functional/hash.hpp>

struct Edge {
    int u, v;
    double weight;
    bool operator>(const Edge& other) const {
        return weight > other.weight;
    }
};

std::vector<Edge> prune_edges(const std::vector<int>& nodes, const std::vector<std::pair<int, int>>& ij, const std::vector<double>& weight) {
    std::unordered_map<int, int> node_degrees;
    std::vector<Edge> pruned_edges;
    std::vector<Edge> mandatory_edges;
    std::unordered_set<std::pair<int, int>, boost::hash<std::pair<int, int>>> added_edges;

    // Initialize node degrees
    for (const auto& node : nodes) {
        node_degrees[node] = 0;
    }

    // Enforce the mandatory connections for even i
    for (int i = 0; i <= *std::max_element(nodes.begin(), nodes.end()); i += 2) {
        if (std::find(nodes.begin(), nodes.end(), i) != nodes.end() && std::find(nodes.begin(), nodes.end(), i + 1) != nodes.end()) {
            mandatory_edges.push_back({i, i + 1, -1.0});
            node_degrees[i]++;
            node_degrees[i + 1]++;
            added_edges.insert({i, i + 1});
        }
    }

    // Priority queue for edges sorted by weight
    std::priority_queue<Edge, std::vector<Edge>, std::greater<Edge>> edge_queue;
    for (size_t k = 0; k < ij.size(); ++k) {
        auto [u, v] = ij[k];
        if (added_edges.find({u, v}) == added_edges.end() && added_edges.find({v, u}) == added_edges.end()) {
            edge_queue.push({u, v, weight[k]});
        }
    }

    // Union-Find data structure for tracking connected components
    std::unordered_map<int, int> parent;
    for (const auto& node : nodes) {
        parent[node] = node;
    }

    std::function<int(int)> find = [&parent, &find](int node) -> int {
        if (parent[node] != node) {
            parent[node] = find(parent[node]);
        }
        return parent[node];
    };

    auto union_nodes = [&parent, &find](int node1, int node2) {
        int root1 = find(node1);
        int root2 = find(node2);
        if (root1 != root2) {
            parent[root2] = root1;
        }
    };

    // Add mandatory edges to pruned graph
    for (const auto& edge : mandatory_edges) {
        pruned_edges.push_back(edge);
        union_nodes(edge.u, edge.v);
    }

    // Add remaining edges while respecting degree constraints and maintaining connectivity
    while (!edge_queue.empty()) {
        Edge edge = edge_queue.top();
        edge_queue.pop();
        if (node_degrees[edge.u] < 2 && node_degrees[edge.v] < 2 && find(edge.u) != find(edge.v)) {
            pruned_edges.push_back(edge);
            node_degrees[edge.u]++;
            node_degrees[edge.v]++;
            union_nodes(edge.u, edge.v);
        }
    }

    return pruned_edges;
}


int main() {
    std::cout << "Hello, Boost!" << std::endl;
    std::size_t seed = 0;
    boost::hash_combine(seed, 42);
    std::cout << "Hash value: " << seed << std::endl;





    // Test the prune_edges function
    // std::vector<int> nodes = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    // std::vector<std::pair<int, int>> ij = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}, {2, 4}, {2, 5}, {3, 5}, {4, 5}, {4, 6}, {4, 7}, {5, 6}, {5, 7}, {6, 7}, {6, 8}, {6, 9}, {7, 9}, {8, 9}};
    // std::vector<double> weight = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8};

    // Scale up the test case, N = 100
    int N = 1000;
    std::vector<int> nodes;
    for (int i = 0; i < N; ++i) {
        nodes.push_back(i);
    }
    std::vector<std::pair<int, int>> ij;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            ij.push_back({i, j});
        }
    }
    std::vector<double> weight;
    // put random weight
    for (int i = 0; i < N * 99 / 2; ++i) {
        weight.push_back((double)rand() / RAND_MAX);
    }

    std::vector<Edge> pruned_edges = prune_edges(nodes, ij, weight);
    for (const auto& edge : pruned_edges) {
        std::cout << edge.u << " " << edge.v << " " << edge.weight << std::endl;
    }

    // list out valence of each node
    std::unordered_map<int, int> node_degrees;
    for (const auto& edge : pruned_edges) {
        node_degrees[edge.u]++;
        node_degrees[edge.v]++;
    }

    for (const auto& [node, degree] : node_degrees) {
        std::cout << "Node " << node << " has degree " << degree << std::endl;
    }

    return 0;

}