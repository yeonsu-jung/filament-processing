// #ifndef FASTDISTMAT_H
// #define FASTDISTMAT_H

// fastDistMat.h

#include <vector>
#include <Eigen/Dense>

class FastDistMat {
public:
    FastDistMat(const std::vector<Eigen::VectorXd>& cylinders);
    void calculate_alignment_adjacency(double threshold,
                                       std::vector<std::pair<int, int> >& ij,
                                       std::vector<std::pair<double, double> >& scores);

private:
    std::vector<Eigen::VectorXd> svd_cylinders;
    std::vector<Eigen::Vector3d> orientations;

    void lumelsky_dist_vec(int &i, int &j, double &dist, double &alignment);
    static bool fixBound(double &x);
    
};
