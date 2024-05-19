#include "fastDistMat.h"
#include <iostream>

FastDistMat::FastDistMat(const std::vector<Eigen::VectorXd>& cylinders) : svd_cylinders(cylinders) {
    orientations = std::vector<Eigen::Vector3d>(cylinders.size());
    for (int i = 0; i < cylinders.size(); ++i) {
        Eigen::Vector3d point1s = cylinders[i].segment<3>(0);
        Eigen::Vector3d point1e = cylinders[i].segment<3>(3);
        orientations[i] = (point1e - point1s).normalized();
    }
}

double FastDistMat::fixbound(double x) {
    if (x < 0.0) {
        return 0.0;
    } else if (x > 1.0) {
        return 1.0;
    } else {
        return x;
    }
}

void FastDistMat::lumelsky_dist_vec(const Eigen::Vector3d& point1s, const Eigen::Vector3d& point1e,
                                    const Eigen::Vector3d& point2s, const Eigen::Vector3d& point2e,
                                    double* t, double* u, Eigen::Vector3d* d1, Eigen::Vector3d* d2, Eigen::Vector3d* d12) {
    *d1 = point1e - point1s;
    *d2 = point2e - point2s;
    *d12 = point2s - point1s;

    double D1 = d1->dot(*d1);
    double D2 = d2->dot(*d2);
    double S1 = d1->dot(*d12);
    double S2 = d2->dot(*d12);
    double R = d1->dot(*d2);

    double den = D1 * D2 - R * R;

    if (D1 == 0 || D2 == 0) {
        if (D1 != 0) {
            *u = 0;
            *t = fixbound(S1 / D1);
        } else if (D2 != 0) {
            *t = 0;
            *u = fixbound(-S2 / D2);
        } else {
            *t = *u = 0;
        }
    } else if (den == 0) {
        *t = 0;
        *u = (-S2 / D2);
        double uf = fixbound(*u);
        if (uf != *u) {
            *t = fixbound((uf * R + S1) / D1);
            *u = uf;
        }
    } else {
        *t = fixbound((S1 * D2 - S2 * R) / den);
        *u = ((*t * R - S2) / D2);
        double uf = fixbound(*u);
        if (uf != *u) {
            *t = fixbound((uf * R + S1) / D1);
            *u = uf;
        }
    }
}

void FastDistMat::calculate_alignment_adjacency(double threshold,
                                                std::vector<std::pair<int, int>>& ij,
                                                std::vector<std::pair<double, double>>& scores) {
    int N = svd_cylinders.size();

    for (int i = 0; i < N; ++i) {
        Eigen::Vector3d point1s = svd_cylinders[i].segment<3>(0);
        Eigen::Vector3d point1e = svd_cylinders[i].segment<3>(3);
        Eigen::Vector3d orientation1 = orientations[i];

        for (int j = i + 1; j < N; ++j) {
            Eigen::Vector3d point2s = svd_cylinders[j].segment<3>(0);
            Eigen::Vector3d point2e = svd_cylinders[j].segment<3>(3);
            Eigen::Vector3d orientation2 = orientations[j];
            
            double t, u;
            Eigen::Vector3d d1, d2, d12;
            lumelsky_dist_vec(point1s, point1e, point2s, point2e, &t, &u, &d1, &d2, &d12);

            Eigen::Vector3d vec = d1 * t - d2 * u - d12;
            double dist = vec.norm();
            vec /= dist;
            double score = (vec.cross(orientation1).norm() + vec.cross(orientation2).norm()) / 2;
            
            if (score < threshold) {
                ij.push_back(std::make_pair(i, j));
                scores.push_back(std::make_pair(score, dist));
                ij_.push_back(std::make_pair(i, j));
                scores_.push_back(std::make_pair(score, dist));
            }
        }

        if (i % 10 == 0) {
            std::cout << "Processed " << i << " out of " << N << " cylinders" << std::endl;
        }
    }
}
