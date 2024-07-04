#ifndef FILAMENTPROCESSING_H
#define FILAMENTPROCESSING_H

#include <vector>
#include <Eigen/Dense>
#include <tbb/tbb.h>
#include "prune_edges.h"


class FilamentProcessing {
public:
    FilamentProcessing(const std::vector<Eigen::MatrixXd>& filaments, double distance_threshold, double align_limit, double shrinkage);
    void update_filaments(const std::vector<Eigen::MatrixXd>& filaments);

    void calculate_svd_scores(double contact_limit, double align_limit);

    
    const std::vector<std::pair<int, int>>& get_ij() const { return ij_; }
    const std::vector<Eigen::Vector3d>& get_scores() const { return scores_; }


    const std::vector<Eigen::Vector<double,7>>& get_svd_cylinders() const { return svd_cylinders; }
    const std::vector<std::pair<int, int>>& get_svd_ij() const { return svd_ij_; }
    const std::vector<Eigen::Vector3d>& get_svd_scores() const { return svd_scores_; }    
    const std::vector<double>& get_fitting_scores() const { return fitting_scores_; }
    const std::vector<Eigen::Matrix<double,6,1>>& get_closest_points() const { return closest_points_; }

    void calculate_filament_distance_matrix(double dist_threshold, double align_threshold);
    void calculate_filament_fitting_matrix();

    Eigen::MatrixXd circlefit_rod(const Eigen::MatrixXd& rr, double linearity_threshold, double radius_curvature_threshold);

    void calculate_end_to_end_properties(int n, double shrinkage);
    const std::vector<Eigen::Vector3d>& get_end_points() const { return end_points; }
    const std::vector<Eigen::Vector3d>& get_end_tangents() const { return end_tangents; }
    const std::vector<Eigen::Vector3d>& get_corrected_end_points() const { return corrected_end_points; }

    void calculate_end_to_end_scores(double dist_threshold, double same_sideness_threshold);
    const std::vector<std::pair<int, int>>& get_end_ab() const { return end_ab_; }
    const std::vector<std::pair<double, double>>& get_end_scores() const { return end_scores_; }

    // const std::vector<std::pair<int, int>>& get_end_ab() const { return end_ab_; }
    // const std::vector<std::pair<double, double>>& get_end_scores() const { return end_scores_; }

    std::vector<Edge> prune_edges(double distance_threshold, double align_threshold);

    // std::vector<Edge> FilamentProcessing::prune_edges()

private:
    int num_filaments;
    double distance_threshold;
    double align_limit;
    double shrinkage;

    std::vector<Eigen::Vector<double,7>> svd_cylinders;
    std::vector<Eigen::MatrixXd> filaments;
    // Eigen::MatrixXd orientations;
    // Eigen::VectorXd projection;
    // Eigen::VectorXd distances;

    void prep_svd_cylinders();
    void detect_svd_cylinder_collisions(double contact_limit, double align_limit);
    std::vector<std::vector<int> > svd_cylinder_contact_points;
    bool fixBound(double &x);
    void broadLumelskyMinDist(int &i, int &j, double &dist, double &align_score);
    void lumelskyMindDist(int &i, int &j, int &k, int &l, double &dist, double& align_score, Eigen::Matrix<double,6,1>& closest_points);

    std::vector<std::pair<int, int>> ij_;
    std::vector<Eigen::Vector3d> scores_;

    std::vector<std::pair<int, int>> svd_ij_;
    std::vector<Eigen::Vector3d> svd_scores_;
    std::vector<double> fitting_scores_;

    std::vector<Eigen::Matrix<double,6,1>> closest_points_;


    Eigen::Vector3d CircleFitByTaubin(const Eigen::MatrixXd& XY, const Eigen::Vector2d& centroid);

    // end 2 end properties
    // end points; trivial
    // distance function for end points; parallelize
    // orientation; not so much trivial
    // distance function for orientation; parallelize

    std::vector<Eigen::Vector3d> end_points;
    std::vector<Eigen::Vector3d> corrected_end_points;
    std::vector<Eigen::Vector3d> end_tangents;

    std::vector<std::pair<int, int>> end_ab_;
    std::vector<std::pair<double, double>> end_scores_;


    

    // std::vector<Eigen::VectorXd> svd_cylinders;
    // std::vector<Eigen::Vector3d> orientations;
    // std::vector<std::pair<int, int>> ij_;
    // std::vector<std::pair<double, double>> scores_;
    

    // void lumelsky_dist_vec(const Eigen::Vector3d& point1s, const Eigen::Vector3d& point1e,
    //                        const Eigen::Vector3d& point2s, const Eigen::Vector3d& point2e,
    //                        double* t, double* u, Eigen::Vector3d* d1, Eigen::Vector3d* d2, Eigen::Vector3d* d12);
    // double fixbound(double x);
};

#endif // FILAMENTPROCESSING_H
