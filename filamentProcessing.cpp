#include "filamentProcessing.h"
#include <iostream>
#include <Eigen/Dense>
#include <numeric> // Add this line for std::iota
#include <chrono>


std::vector<Edge> _prune_edges(const std::vector<int>& nodes, const std::vector<std::pair<int, int>>& ij, const std::vector<double>& weight) {
    ska::flat_hash_map<int, int> node_degrees;
    std::vector<Edge> pruned_edges;
    std::vector<Edge> mandatory_edges;
    ska::flat_hash_set<std::pair<int, int>, boost::hash<std::pair<int, int>>> added_edges;

    std::vector<int> sorted_nodes = nodes;
    std::sort(sorted_nodes.begin(), sorted_nodes.end());

    // Initialize node degrees
    for (const auto& node : nodes) {
        node_degrees[node] = 0;
    }

    // Enforce the mandatory connections for even i
    for (int i = 0; i <= sorted_nodes.back(); i += 2) {
        if (std::binary_search(sorted_nodes.begin(), sorted_nodes.end(), i) &&
            std::binary_search(sorted_nodes.begin(), sorted_nodes.end(), i + 1)) {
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
    ska::flat_hash_map<int, int> parent;
    ska::flat_hash_map<int, int> rank;
    for (const auto& node : nodes) {
        parent[node] = node;
        rank[node] = 0;
    }

    std::function<int(int)> find = [&parent, &find](int node) -> int {
        if (parent[node] != node) {
            parent[node] = find(parent[node]);
        }
        return parent[node];
    };

    auto union_nodes = [&parent, &rank, &find](int node1, int node2) {
        int root1 = find(node1);
        int root2 = find(node2);
        if (root1 != root2) {
            if (rank[root1] > rank[root2]) {
                parent[root2] = root1;
            } else if (rank[root1] < rank[root2]) {
                parent[root1] = root2;
            } else {
                parent[root2] = root1;
                rank[root1]++;
            }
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


// FilamentProcessing(const std::vector<Eigen::MatrixXd>& filaments);
FilamentProcessing::FilamentProcessing(const std::vector<Eigen::MatrixXd>& filaments,
                                        double distance_threshold, double align_limit, double shrinkage)
                                        : filaments(filaments),
                                        distance_threshold(distance_threshold),
                                        align_limit(align_limit),
                                        shrinkage(shrinkage)
{
    // std::cout << "FilamentProcessing constructor" << std::endl;
    num_filaments = filaments.size();
    svd_cylinders.reserve(num_filaments);

    ij_.reserve(num_filaments);
    scores_.reserve(num_filaments);
    svd_ij_.reserve(num_filaments);
    svd_scores_.reserve(num_filaments);

    end_ab_.reserve(num_filaments*2);
    end_scores_.reserve(num_filaments*2);

    // prep_svd_cylinders();
    // detect_svd_cylinder_collisions(distance_threshold,align_limit);

}

void FilamentProcessing::calculate_svd_scores(double distance_threshold, double align_limit)
{
    prep_svd_cylinders();
    detect_svd_cylinder_collisions(distance_threshold, align_limit);


}

void FilamentProcessing::prep_svd_cylinders()
{
    // std::cout << "prepSvdCylinders" << std::endl;

    Eigen::Vector3d start_point, end_point, centroid;
    Eigen::Matrix<double,3,3> orientation;
    Eigen::Vector3d principal_orientation;

    Eigen::JacobiSVD<Eigen::MatrixXd> svd(filaments[0], Eigen::ComputeThinU | Eigen::ComputeThinV);

    double radius;
    svd_cylinders.clear();
    svd_cylinders.shrink_to_fit();

    int index = 0;
    for (int i = 0; i < num_filaments; i++)
    {
        Eigen::MatrixXd filament = filaments[i];
        centroid = filament.colwise().mean();
        filament = filament.rowwise() - centroid.transpose();
        
        svd.compute(filament, Eigen::ComputeThinU | Eigen::ComputeThinV);
        orientation = svd.matrixV();
        principal_orientation = orientation.col(0);

        // which one to use; projection of svals.
        // Eigen::Vector3d svals = svd.singularValues();
        // e1 = center + min_s*(v[0,:])*scale_factor 
        // e2 = center + max_s*(v[0,:])*scale_factor 
        // r1 = s[1]*max_s/s[]*2*scale_factor

        Eigen::MatrixXd projection = filament * principal_orientation;

        double min_proj = projection.minCoeff();
        double max_proj = projection.maxCoeff();

        start_point = centroid + shrinkage * min_proj * principal_orientation;
        end_point = centroid + shrinkage * max_proj * principal_orientation;

        Eigen::VectorXd distances = (filament - projection * principal_orientation.transpose()).rowwise().norm();
        radius = distances.maxCoeff();

        // r1 = s[1]*max_s/s[0]*2*scale_factor

        // svd_cylinders.row(index) << start_point.transpose(), end_point.transpose(), radius;

        svd_cylinders.emplace_back(start_point(0), start_point(1), start_point(2), end_point(0), end_point(1), end_point(2), radius);
        index++;
    }
}

void FilamentProcessing::detect_svd_cylinder_collisions(double contact_limit, double align_limit) {
    int num_filaments = svd_cylinders.size();
    svd_cylinder_contact_points.clear();    

    double dist = 0;
    double align = 0;
    double fitting_score = 0;

    for (int i=0; i<num_filaments; ++i) {
        std::vector<int> contact_points;


        for (int j=i+1; j<num_filaments; ++j) {

            
            broadLumelskyMinDist(i,j,dist,align);
            if ((dist < ( svd_cylinders[i](6) + svd_cylinders[j](6))*2 + contact_limit)
                    && (align < align_limit))
            {
                svd_cylinder_contact_points.push_back(contact_points);

                svd_ij_.push_back(std::make_pair(i, j));
                

                Eigen::MatrixXd filament_i = filaments[i];
                Eigen::MatrixXd filament_j = filaments[j];
                Eigen::MatrixXd joined = Eigen::MatrixXd::Zero(filament_i.rows() + filament_j.rows(), filament_i.cols());
                joined << filament_i, filament_j;
                Eigen::MatrixXd fitted = circlefit_rod(joined, 0.00001, 100000); // TO DO: 
                fitting_score = (joined-fitted).rowwise().norm().mean();

                // contact_points.push_back(j);
                // contact_pairs.push_back(make_pair(i, j)); // why is it slow?

                Eigen::Vector3d scrs(dist, align, fitting_score);
                svd_scores_.push_back(scrs);

            }
        }

        // if (i % 1000 == 0) {
        //     std::cout << "Processing filament " << i << " of " << num_filaments << std::endl;
        // }
    }

}


void FilamentProcessing::broadLumelskyMinDist(int &i, int &j, double &dist, double &align_score)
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

    double den = D1 * D2 - pow(R, 2);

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

    // dist = (e1 * t - e2 * u - e12).norm();
    // Eigen::Vector3d e12 = x2s - x1s;
    Eigen::Vector3d vec = e1 * t - e2 * u - e12;
    Eigen::Vector3d popt1 = x1s + t * e1;
    Eigen::Vector3d popt2 = x2s + u * e2;

    double t_opp = 1- t;
    fixBound(t_opp);
    double u_opp = 1 - u;
    fixBound(u_opp);

    
    Eigen::Vector3d popt1_opp = x1s + t_opp * e1;
    Eigen::Vector3d popt2_opp = x2s + u_opp * e2;

    Eigen::Vector3d axis1 = popt1_opp - popt1;
    axis1 /= axis1.norm();
    Eigen::Vector3d axis2 = popt2_opp - popt2;
    axis2 /= axis2.norm();

    dist = vec.norm();
    vec /= dist;
    align_score = (vec.cross(axis1).norm() + vec.cross(axis2).norm()) / 2;
    
}

void FilamentProcessing::lumelskyMindDist(int &i, int &j, int &k, int &l, double &dist, double& align_score, Eigen::Matrix<double,6,1>& closest_points)
{
    Eigen::Vector3d x1s = filaments[i].row(k).head(3);
    Eigen::Vector3d x1e = filaments[i].row(k+1).head(3);
    Eigen::Vector3d x2s = filaments[j].row(l).head(3);
    Eigen::Vector3d x2e = filaments[j].row(l+1).head(3);

    Eigen::Vector3d e1 = x1e - x1s;
    Eigen::Vector3d e2 = x2e - x2s;
    Eigen::Vector3d e12 = x2s - x1s;

    double D1 = e1.dot(e1);
    double D2 = e2.dot(e2);
    double S1 = e1.dot(e12);
    double S2 = e2.dot(e12);
    double R = e1.dot(e2);

    double den = D1 * D2 - pow(R, 2);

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

    // dist = (e1 * t - e2 * u - e12).norm();

    Eigen::Vector3d vec = e1 * t - e2 * u - e12;
    Eigen::Vector3d popt1 = x1s + t * e1;
    Eigen::Vector3d popt2 = x2s + u * e2;

    closest_points = Eigen::Matrix<double,6,1>(popt1(0), popt1(1), popt1(2), popt2(0), popt2(1), popt2(2));

    double t_opp = 1- t;
    fixBound(t_opp);
    double u_opp = 1 - u;
    fixBound(u_opp);

    Eigen::Vector3d popt1_opp = x1s + t_opp * e1;
    Eigen::Vector3d popt2_opp = x2s + u_opp * e2;

    Eigen::Vector3d axis1 = popt1_opp - popt1;
    axis1 /= axis1.norm();
    Eigen::Vector3d axis2 = popt2_opp - popt2;
    axis2 /= axis2.norm();

    dist = vec.norm();
    vec /= dist;
    align_score = (vec.cross(axis1).norm() + vec.cross(axis2).norm()) / 2;

}

bool FilamentProcessing::fixBound(double &x)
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

void FilamentProcessing::calculate_filament_distance_matrix(double dist_threshold,double align_threshold)
{   

    double curr_dist;

    int i_min, j_min;    
    double dist = 1e10;
    double align_score = 1e10;
    double min_dist = 1e10;
    double aling_score_to_store = 1e10;
    double fitting_score = 1e10;

    Eigen::Matrix<double,6,1> closest_points;
    Eigen::Matrix<double,6,1> closest_points_to_store;

    for (auto& ij: svd_ij_)
    {
        int i = ij.first;
        int j = ij.second;
        int num_edges_i = filaments[i].rows()-1;
        int num_edges_j = filaments[j].rows()-1;

        for (int k = 0; k < num_edges_i; k++)
        {
            for (int l = 0; l < num_edges_j; l++)
            {
                lumelskyMindDist(i, j, k, l, dist, align_score, closest_points);
                if (dist < min_dist)
                {
                    if (dist < dist_threshold && align_score < align_threshold)
                    {
                        min_dist = dist;
                        aling_score_to_store = align_score;
                        i_min = i;
                        j_min = j;
                        // TO DO: encapsualte below, this is ugly...
                        Eigen::MatrixXd filament_i = filaments[i];
                        Eigen::MatrixXd filament_j = filaments[j];
                        Eigen::MatrixXd joined = Eigen::MatrixXd::Zero(filament_i.rows() + filament_j.rows(), filament_i.cols());
                        joined << filament_i, filament_j;
                        Eigen::MatrixXd fitted = circlefit_rod(joined, 0.00001, 100000); // TO DO: 
                        fitting_score = (joined-fitted).rowwise().norm().mean();

                        closest_points_to_store = closest_points;
                    }
                    
                }
            }
        }

        if (min_dist < dist_threshold && aling_score_to_store < align_threshold)
        {
            Eigen::Vector3d scrs(min_dist, aling_score_to_store, fitting_score);
            ij_.push_back(std::make_pair(i_min, j_min));
            scores_.push_back(scrs);
            closest_points_.push_back(closest_points_to_store);
        }

        min_dist = 1e10;
        aling_score_to_store = 1e10;
        fitting_score = 1e10;
    }

}

Eigen::Vector3d FilamentProcessing::CircleFitByTaubin(const Eigen::MatrixXd& XY, const Eigen::Vector2d& centroid) {
    int n = XY.rows();
    double Mxx = 0, Myy = 0, Mxy = 0, Mxz = 0, Myz = 0, Mzz = 0;

    for (int i = 0; i < n; ++i) {
        double Xi = XY(i, 0) - centroid(0);
        double Yi = XY(i, 1) - centroid(1);
        double Zi = Xi * Xi + Yi * Yi;
        Mxy += Xi * Yi;
        Mxx += Xi * Xi;
        Myy += Yi * Yi;
        Mxz += Xi * Zi;
        Myz += Yi * Zi;
        Mzz += Zi * Zi;
    }

    Mxx /= n;
    Myy /= n;
    Mxy /= n;
    Mxz /= n;
    Myz /= n;
    Mzz /= n;

    double Mz = Mxx + Myy;
    double Cov_xy = Mxx * Myy - Mxy * Mxy;
    double A3 = 4 * Mz;
    double A2 = -3 * Mz * Mz - Mzz;
    double A1 = Mzz * Mz + 4 * Cov_xy * Mz - Mxz * Mxz - Myz * Myz - Mz * Mz * Mz;
    double A0 = Mxz * Mxz * Myy + Myz * Myz * Mxx - Mzz * Cov_xy - 2 * Mxz * Myz * Mxy + Mz * Mz * Cov_xy;
    double A22 = A2 + A2;
    double A33 = A3 + A3 + A3;

    double xnew = 0;
    double ynew = 1e+20;
    const double epsilon = 1e-12;
    const int IterMax = 20;

    for (int iter = 0; iter < IterMax; ++iter) {
        double yold = ynew;
        ynew = A0 + xnew * (A1 + xnew * (A2 + xnew * A3));
        if (std::abs(ynew) > std::abs(yold)) {
            xnew = 0;
            break;
        }
        double Dy = A1 + xnew * (A22 + xnew * A33);
        double xold = xnew;
        xnew = xold - ynew / Dy;
        if (xnew < 1e-15) {
            break;
        }
        if (std::abs((xnew - xold) / xnew) < epsilon) {
            break;
        }
    }

    double DET = xnew * xnew - xnew * Mz + Cov_xy;
    if (DET == 0) {
        return Eigen::Vector3d::Constant(NAN);
    }

    Eigen::Vector2d Center = Eigen::Vector2d(
        (Mxz * (Myy - xnew) - Myz * Mxy) / DET / 2,
        (Myz * (Mxx - xnew) - Mxz * Mxy) / DET / 2
    );
    double radius = std::sqrt(Center(0) * Center(0) + Center(1) * Center(1) + Mz + 2 * xnew);

    return Eigen::Vector3d(Center(0) + centroid(0), Center(1) + centroid(1), radius);
}

Eigen::MatrixXd FilamentProcessing::circlefit_rod(const Eigen::MatrixXd& rr, double linearity_threshold, double radius_curvature_threshold) {
    int n = rr.rows();
    if (n <= 2) {
        return rr;
    }

    Eigen::Vector3d centroid = rr.colwise().mean();
    Eigen::MatrixXd rr_centered = rr.rowwise() - centroid.transpose();

    Eigen::JacobiSVD<Eigen::MatrixXd> svd(rr_centered, Eigen::ComputeThinU | Eigen::ComputeThinV);
    Eigen::Vector3d v1 = svd.matrixV().col(0);
    Eigen::Vector3d v2 = svd.matrixV().col(1);
    Eigen::Vector3d v3 = svd.matrixV().col(2);

    Eigen::Vector3d orientation = v1 * ((rr_centered.row(n - 1) - rr_centered.row(0)).dot(v1) > 0 ? 1 : -1);
    Eigen::VectorXd slist = rr_centered * orientation;
    std::vector<int> sorted_indices(n);
    std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
    std::sort(sorted_indices.begin(), sorted_indices.end(), [&slist](int a, int b) { return slist[a] < slist[b]; });

    Eigen::MatrixXd rr_sorted(n, 3);
    for (int i = 0; i < n; ++i) {
        rr_sorted.row(i) = rr_centered.row(sorted_indices[i]);
    }

    Eigen::MatrixXd svd_line = slist * orientation.transpose();
    Eigen::MatrixXd line_fit_error = rr_sorted - svd_line;

    Eigen::MatrixXd rr_projected(n, 2);
    rr_projected.col(0) = rr_sorted * v1;
    rr_projected.col(1) = rr_sorted * v2;
    Eigen::Vector2d local_cen = rr_projected.colwise().mean();
    Eigen::Vector3d circle_params = CircleFitByTaubin(rr_projected, local_cen);
    double xm = circle_params(0);
    double ym = circle_params(1);
    double r0 = circle_params(2);

    if (std::isnan(r0)) {
        Eigen::MatrixXd best_estimation = centroid.transpose() + slist * orientation.transpose();
        return best_estimation;
    }

    Eigen::VectorXd x_projected = (rr_sorted * v1).array() - xm;
    Eigen::VectorXd y_projected = (rr_sorted * v2).array() - ym;
    Eigen::VectorXd phi_list(y_projected.size());

    for (int i = 0; i < phi_list.size(); ++i) {
        phi_list[i] = std::atan2(y_projected[i], x_projected[i]);
    }

    Eigen::VectorXd xpt = xm + r0 * phi_list.array().cos();
    Eigen::VectorXd ypt = ym + r0 * phi_list.array().sin();


    Eigen::MatrixXd best_estimation(n, 3);
    for (int i = 0; i < n; ++i) {
        best_estimation.row(i) = centroid + xpt[i] * v1 + ypt[i] * v2;
    }

    // vetorization possible? beter? worth?
    // Eigen::MatrixXd best_estimation = centroid.transpose() + xpt * v1.transpose() + ypt * v2.transpose();

    return best_estimation;
}

void FilamentProcessing::calculate_filament_fitting_matrix()
{
    std::cout << "calculate_filament_fitting_matrix" << std::endl;

    for (auto& ij: svd_ij_)
    {
        int i = ij.first;
        int j = ij.second;

        Eigen::MatrixXd filament_i = filaments[i];
        Eigen::MatrixXd filament_j = filaments[j];

        Eigen::MatrixXd joined = Eigen::MatrixXd::Zero(filament_i.rows() + filament_j.rows(), filament_i.cols());
        joined << filament_i, filament_j;

        Eigen::MatrixXd fitted = circlefit_rod(joined, 0.00001, 100000); // TO DO: 
        double error = (joined-fitted).rowwise().norm().mean();

        fitting_scores_.push_back(error);
    }


}

void FilamentProcessing::calculate_end_to_end_properties(int n, double shrinkage)
{
    end_points.clear();
    end_tangents.clear();
    corrected_end_points.clear();

    for (int i = 0; i < num_filaments; ++i)
    {
        Eigen::MatrixXd filament = filaments[i];

        Eigen::Vector3d start_point = filament.row(0);
        Eigen::Vector3d end_point = filament.row(filament.rows()-1);        

        end_points.push_back(start_point);
        end_points.push_back(end_point);

        int n_local = n;
        if (filament.rows() < n) {
            n_local = filament.rows();
        }

        // perform svd for first and last n points to get tangents
        Eigen::MatrixXd filament_start = filament.topRows(n_local);
        Eigen::Vector3d centroid_start = filament_start.colwise().mean();

        filament_start = filament_start.rowwise() - centroid_start.transpose();



        Eigen::MatrixXd filament_end = filament.bottomRows(n_local);
        Eigen::Vector3d centroid_end = filament_end.colwise().mean();

        filament_end = filament_end.rowwise() - centroid_end.transpose();
                

        Eigen::JacobiSVD<Eigen::MatrixXd> svd_start(filament_start, Eigen::ComputeThinU | Eigen::ComputeThinV);
        Eigen::JacobiSVD<Eigen::MatrixXd> svd_end(filament_end, Eigen::ComputeThinU | Eigen::ComputeThinV);
        Eigen::Vector3d tangent_start = svd_start.matrixV().col(0);
        Eigen::Vector3d tangent_end = svd_end.matrixV().col(0);

        end_tangents.push_back(tangent_start);
        end_tangents.push_back(tangent_end);


        // corrected_end_points by projecting each end point to the svd line

        // Corrected end points by projecting each end point to the SVD line
        Eigen::Vector3d corrected_start_point = centroid_start + tangent_start * (tangent_start.dot(start_point - centroid_start))*shrinkage;
        Eigen::Vector3d corrected_end_point = centroid_end + tangent_end * (tangent_end.dot(end_point - centroid_end))*shrinkage;

        corrected_end_points.push_back(corrected_start_point);
        corrected_end_points.push_back(corrected_end_point);

    }
}

void FilamentProcessing::calculate_end_to_end_scores(double dist_threshold, double same_sideness_threshold)
{
    int num_end_points = end_points.size();
    std::mutex mutex; // Mutex for protecting shared data structures

    tbb::parallel_for(tbb::blocked_range<int>(0, num_end_points), [&](const tbb::blocked_range<int>& range) {
        std::vector<std::pair<int, int>> local_end_ab;
        std::vector<std::pair<double, double>> local_end_scores;

        for (int i = range.begin(); i < range.end(); ++i)
        {
            for (int j = i + 1; j < num_end_points; ++j)
            {
                // zeroth test
                // if i and j are from the same filament, skip
                if (i % 2 == 0 && j == i + 1)
                {
                    local_end_ab.push_back(std::make_pair(i, j));
                    local_end_scores.push_back(std::make_pair(-1.0, -1.0));
                    continue;
                }

                Eigen::Vector3d end_point_i = end_points[i];
                Eigen::Vector3d end_point_j = end_points[j];
                Eigen::Vector3d dist_vec = end_point_j - end_point_i;
                dist_vec /= dist_vec.norm();
                double dist = (end_point_i - end_point_j).norm();
                // first test; distance test
                if (dist > dist_threshold) {
                    continue;
                }

                // second test; same side test
                Eigen::Vector3d tangent_i = end_tangents[i];
                Eigen::Vector3d tangent_j = end_tangents[j];

                int i_conj = (i % 2 == 0) ? i + 1 : i - 1;
                int j_conj = (j % 2 == 0) ? j + 1 : j - 1;

                Eigen::Vector3d x_i = corrected_end_points[i];
                Eigen::Vector3d x_j = corrected_end_points[j];

                Eigen::Vector3d x_i_conj = corrected_end_points[i_conj];
                Eigen::Vector3d x_j_conj = corrected_end_points[j_conj];

                Eigen::Vector3d end_to_end_vec = x_i - x_j;
                end_to_end_vec /= end_to_end_vec.norm();

                // Eigen::Vector3d inward_i = x_i - x_i_conj;
                Eigen::Vector3d inward_i = x_i_conj - x_i;
                inward_i /= inward_i.norm();
                // Eigen::Vector3d inward_j = x_j - x_j_conj;
                // inward_j /= inward_j.norm();

                // if the pair of end points (from different filaments) are on "the same side" of the filament, skip
                if (inward_i.dot(dist_vec) < same_sideness_threshold) {
                    continue;
                }

                // double align = (dist_vec.cross(tangent_i).norm() + dist_vec.cross(tangent_j).norm()) / 2;
                double align = (end_to_end_vec.cross(tangent_i).norm() + end_to_end_vec.cross(tangent_j).norm()) / 2;

                local_end_ab.push_back(std::make_pair(i, j));
                local_end_scores.push_back(std::make_pair(dist, align));
            }
        }

        // Lock the mutex before modifying the shared data structures
        std::lock_guard<std::mutex> lock(mutex);
        end_ab_.insert(end_ab_.end(), local_end_ab.begin(), local_end_ab.end());
        end_scores_.insert(end_scores_.end(), local_end_scores.begin(), local_end_scores.end());
    });

    // serial (out ot date)

    // int num_end_points = end_points.size();
    // for (int i = 0; i < num_end_points; i++)
    // {
    //     for (int j = i+1; j < num_end_points; j++)
    //     {
    //         // zeroth test
    //         // if i and j are from the same filament, skip
    //         if (i % 2 == 0 && j == i + 1)
    //         {
    //             end_ab_.push_back(std::make_pair(i, j));
    //             end_scores_.push_back(std::make_pair(-1.0, -1.0));
    //             continue;
    //         }

    //         Eigen::Vector3d end_point_i = end_points[i];
    //         Eigen::Vector3d end_point_j = end_points[j];
    //         Eigen::Vector3d dist_vec = end_point_i - end_point_j;
    //         dist_vec /= dist_vec.norm();
    //         double dist = (end_point_i - end_point_j).norm();
    //         // first test; distance test
    //         if (dist > dist_threshold) {
    //             continue;
    //         }
            
            
    //         // second test; same side test
    //         Eigen::Vector3d tangent_i = end_tangents[i];
    //         Eigen::Vector3d tangent_j = end_tangents[j];

    //         int i_conj = (i % 2 == 0) ? i + 1 : i - 1;
    //         int j_conj = (j % 2 == 0) ? j + 1 : j - 1;

    //         Eigen::Vector3d x_i = corrected_end_points[i];
    //         Eigen::Vector3d x_j = corrected_end_points[j];

    //         Eigen::Vector3d x_i_conj = corrected_end_points[i_conj];
    //         Eigen::Vector3d x_j_conj = corrected_end_points[j_conj];

    //         Eigen::Vector3d end_to_end_vec = x_i - x_j;
    //         end_to_end_vec /= end_to_end_vec.norm();

    //         Eigen::Vector3d inward_i = x_i - x_i_conj;
    //         inward_i /= inward_i.norm();
    //         Eigen::Vector3d inward_j = x_j - x_j_conj;
    //         inward_j /= inward_j.norm();

    //         // if the pair of end points (from different filaments) are on "the same side" of the filament, skip
    //         if (inward_i.dot(tangent_i) < same_sideness_threshold || inward_j.dot(tangent_j) < same_sideness_threshold) {
    //             continue;
    //         }

    //         // double align = (dist_vec.cross(tangent_i).norm() + dist_vec.cross(tangent_j).norm()) / 2;
    //         double align = (end_to_end_vec.cross(tangent_i).norm() + end_to_end_vec.cross(tangent_j).norm()) / 2;

    //         end_ab_.push_back(std::make_pair(i, j));
    //         end_scores_.push_back(std::make_pair(dist, align));
                
    //     }
    // }


}


void FilamentProcessing::update_filaments(const std::vector<Eigen::MatrixXd>& filaments)
{
    this->filaments = filaments;
}



std::vector<Edge> FilamentProcessing::prune_edges(double distance_threshold, double align_threshold)
{
    // prune_edges(const std::vector<int>& nodes, const std::vector<std::pair<int, int>>& ij, const std::vector<double>& weight)

    // nodes: up to num_filaments*2
    // edges: end_ab_
    // weights: end_scores_ (secon column: align score)

    std::vector<int> nodes(num_filaments*2);
    std::iota(nodes.begin(), nodes.end(), 0);

    // mask = (dist_score < dist_threshold) & (align_score < align_threshold)
    std::vector<std::pair<int, int>> masked_ij;
    std::vector<double> masked_weight;

    int num_pairs = end_ab_.size();
    for (int i = 0; i < num_pairs; i++)
    {
        double dist_score = end_scores_[i].first;
        double align_score = end_scores_[i].second;

        if (dist_score < distance_threshold && align_score < align_threshold)
        {
            masked_ij.push_back(end_ab_[i]);
            masked_weight.push_back(dist_score);
        }
    }
    
    // std::vector<Edge> pruned_edges;
    std::cout << "Number of edges: " << masked_ij.size() << std::endl;

    auto start_time = std::chrono::high_resolution_clock::now();
    std::vector<Edge> pruned_edges = _prune_edges(nodes, masked_ij, masked_weight);
    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_time = end_time - start_time;
    std::cout << "Elapsed time: " << elapsed_time.count() << " seconds" << std::endl;
    
    return pruned_edges;
}