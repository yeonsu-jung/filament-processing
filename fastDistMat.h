#ifndef FASTDISTMAT_H
#define FASTDISTMAT_H

#include <vector>
#include <Eigen/Dense>

class FastDistMat {
public:
    FastDistMat(const std::vector<Eigen::VectorXd>& cylinders);
    void calculate_alignment_adjacency(double threshold,
                                       std::vector<std::pair<int, int>>& ij,
                                       std::vector<std::pair<double, double>>& scores);

    const std::vector<std::pair<int, int>>& get_ij() const { return ij_; }
    const std::vector<std::pair<double, double>>& get_scores() const { return scores_; }

private:
    std::vector<Eigen::VectorXd> svd_cylinders;
    std::vector<Eigen::Vector3d> orientations;
    std::vector<std::pair<int, int>> ij_;
    std::vector<std::pair<double, double>> scores_;

    void lumelsky_dist_vec(const Eigen::Vector3d& point1s, const Eigen::Vector3d& point1e,
                           const Eigen::Vector3d& point2s, const Eigen::Vector3d& point2e,
                           double* t, double* u, Eigen::Vector3d* d1, Eigen::Vector3d* d2, Eigen::Vector3d* d12);
    double fixbound(double x);
};

#endif // FASTDISTMAT_H
