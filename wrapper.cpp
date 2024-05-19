#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "fastDistMat.h"

namespace py = pybind11;

PYBIND11_MODULE(fastdistmat, m) {
    py::class_<FastDistMat>(m, "FastDistMat")
        .def(py::init<const std::vector<Eigen::VectorXd>&>())
        .def("calculate_alignment_adjacency", &FastDistMat::calculate_alignment_adjacency)
        .def("get_ij", &FastDistMat::get_ij)
        .def("get_scores", &FastDistMat::get_scores);
}