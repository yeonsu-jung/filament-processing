#define PYBIND11_DETAILED_ERROR_MESSAGES
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <iostream>
#include "fastDistMat.h"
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
    py::class_<FilamentProcessing>(m, "FilamentProcessing")    
        .def(py::init<const std::vector<Eigen::MatrixXd>&, double, double, double>())
        .def("get_svd_cylinders", &FilamentProcessing::get_svd_cylinders)
        .def("calculate_filament_distance_matrix", &FilamentProcessing::calculate_filament_distance_matrix)
        .def("get_ij", &FilamentProcessing::get_ij)
        .def("get_scores", &FilamentProcessing::get_scores)
        .def("get_svd_ij", &FilamentProcessing::get_svd_ij)
        .def("get_svd_scores", &FilamentProcessing::get_svd_scores)
        .def("circlefit_rod", &FilamentProcessing::circlefit_rod)
        .def("calculate_filament_fitting_matrix", &FilamentProcessing::calculate_filament_fitting_matrix)
        .def("get_fitting_scores", &FilamentProcessing::get_fitting_scores);
}