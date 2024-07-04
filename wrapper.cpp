#define PYBIND11_DETAILED_ERROR_MESSAGES
#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>
#include <iostream>
#include "filamentProcessing.h"
#include <pybind11/eigen.h>

using namespace std;
namespace py = pybind11;

// PYBIND11_MODULE(fastdistmat, m) {
//     std::cout << "Module initialized" << std::endl;
//     py::class_<FastDistMat>(m, "FastDistMat")    
//         .def(py::init<const std::vector<Eigen::VectorXd>&>())
//         .def("calculate_alignment_adjacency", &FastDistMat::calculate_alignment_adjacency)
//         .def("get_ij", &FastDistMat::get_ij)
//         .def("get_scores", &FastDistMat::get_scores);
// }

PYBIND11_MODULE(filamentprocessing, m) {
    // std::cout << "Filament Processing module initialized" << std::endl;
    py::class_<Edge>(m, "Edge")
        .def(py::init<>())
        .def_readwrite("u", &Edge::u)
        .def_readwrite("v", &Edge::v)
        .def_readwrite("weight", &Edge::weight)
        .def(py::self > py::self)
        .def("__repr__",
            [](const Edge &e) {
                return "<Edge(u=" + std::to_string(e.u) +
                       ", v=" + std::to_string(e.v) +
                       ", weight=" + std::to_string(e.weight) + ")>";
            }
        );

    py::class_<FilamentProcessing>(m, "FilamentProcessing")    
        .def(py::init<const std::vector<Eigen::MatrixXd>&, double, double, double>())
        .def("update_filaments", &FilamentProcessing::update_filaments)
        .def("calculate_svd_scores", &FilamentProcessing::calculate_svd_scores)
        .def("get_svd_cylinders", &FilamentProcessing::get_svd_cylinders)
        .def("calculate_filament_distance_matrix", &FilamentProcessing::calculate_filament_distance_matrix)
        .def("get_ij", &FilamentProcessing::get_ij)
        .def("get_scores", &FilamentProcessing::get_scores)
        .def("get_closest_points", &FilamentProcessing::get_closest_points)
        .def("get_svd_ij", &FilamentProcessing::get_svd_ij)
        .def("get_svd_scores", &FilamentProcessing::get_svd_scores)
        .def("circlefit_rod", &FilamentProcessing::circlefit_rod)
        .def("calculate_filament_fitting_matrix", &FilamentProcessing::calculate_filament_fitting_matrix)
        .def("get_fitting_scores", &FilamentProcessing::get_fitting_scores)
        .def("calculate_end_to_end_properties", &FilamentProcessing::calculate_end_to_end_properties)
        .def("get_end_points", &FilamentProcessing::get_end_points)
        .def("get_end_tangents", &FilamentProcessing::get_end_tangents)
        .def("get_corrected_end_points", &FilamentProcessing::get_corrected_end_points)
        .def("calculate_end_to_end_scores", &FilamentProcessing::calculate_end_to_end_scores)
        .def("get_end_ab", &FilamentProcessing::get_end_ab)
        .def("get_end_scores", &FilamentProcessing::get_end_scores)
        .def("prune_edges", &FilamentProcessing::prune_edges);
}