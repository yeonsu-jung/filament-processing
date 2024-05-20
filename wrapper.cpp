#define PYBIND11_DETAILED_ERROR_MESSAGES
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <iostream>
#include "fastDistMat.h"
#include <pybind11/eigen.h>

using namespace std;
namespace py = pybind11;

PYBIND11_MODULE(fastdistmat, m) {
    std::cout << "Module initialized" << std::endl;
    py::class_<FastDistMat>(m, "FastDistMat")    
        .def(py::init<const std::vector<Eigen::VectorXd>&>())
        .def("calculate_alignment_adjacency", &FastDistMat::calculate_alignment_adjacency)
        .def("get_ij", &FastDistMat::get_ij)
        .def("get_scores", &FastDistMat::get_scores);
}