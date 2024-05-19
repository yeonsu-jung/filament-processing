// fastDistMat.cpp
#include <iostream>
#include "fastDistMat.h"

FastDistMat::FastDistMat(const std::vector<Eigen::VectorXd>& cylinders) : svd_cylinders(cylinders) {
    for (const auto& cylinder : svd_cylinders) {
        orientations.push_back(cylinder.segment<3>(4));
    }
}

bool FastDistMat::fixBound(double &x)
{
    if (x > 1)
    {
        x = 1;
        return true;
    }
    else if (x < 0)
    {
        x = 0;
        return true;
    }
    return false;
}


void FastDistMat::lumelsky_dist_vec(int &i, int &j, double &dist, double &alignment)
{
    Eigen::Vector3d x1s = svd_cylinders[i].head(3);
    Eigen::Vector3d x1e = svd_cylinders[i].segment(3, 3);
    Eigen::Vector3d x2s = svd_cylinders[j].head(3);
    Eigen::Vector3d x2e = svd_cylinders[j].segment(3, 3);

    Eigen::Vector3d e1 = x1e - x1s;
    Eigen::Vector3d e2 = x2e - x2s;
    Eigen::Vector3d e12 = x2s - x1s;

    double D1 = e1.dot(e1);
    double D2 = e2.dot(e2);
    double S1 = e1.dot(e12);
    double S2 = e2.dot(e12);
    double R = e1.dot(e2);

    double den = D1 * D2 - R * R;

    double t = 0.0;
    double u = 0.0;
    double uf = -1.0;
    
    if (den == 0) {
        t = 0;
        u = -S2/D2;
        uf = u;
        fixBound(uf);

        if (uf!=u) {
            t = (uf*R + S1)/D1;
            fixBound(t);
            u = uf;
        }
    } else {
        t = (S1*D2 - S2*R)/den;
        fixBound(t);
        u = (t*R - S2)/D2;
        uf = u;
        fixBound(uf);

        if (uf!=u) {
            t = (uf*R + S1)/D1;
            fixBound(t);
            u = uf;
        }        
    }

    dist = (e1 * t - e2 * u - e12).norm();
    alignment = abs(e1.dot(e2));


}

void FastDistMat::calculate_alignment_adjacency(double threshold,
                                                std::vector<std::pair<int, int> >& ij,
                                                std::vector<std::pair<double, double> >& scores) {
    int N = svd_cylinders.size();

    for (int i = 0; i < N; ++i) {
        Eigen::Vector3d orientation1 = orientations[i];
        for (int j = i + 1; j < N; ++j) {
            Eigen::Vector3d orientation2 = orientations[j];
            double dist = 0;
            double alignment = 0;
            lumelsky_dist_vec(i,j,dist,alignment);
            
            if (alignment < threshold) {
                ij.push_back(std::make_pair(i, j));
                scores.push_back(std::make_pair(alignment, dist));
            }
        }
        if (i % 1000 == 0) {
            std::cout << "Processed " << i << " out of " << N << " cylinders" << std::endl;
        }
    }
}
