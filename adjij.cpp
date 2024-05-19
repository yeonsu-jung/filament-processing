// adjij.cpp

#include <iostream>
#include <vector>
#include <fstream>
#include "fastDistMat.h"

void load_svd_cylinders(const std::string& filename, std::vector<Eigen::VectorXd>& svd_cylinders) {
    std::ifstream infile(filename);
    std::string line;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        Eigen::VectorXd cylinder(7);
        for (int i = 0; i < 7; ++i) {
            iss >> cylinder[i];
        }
        svd_cylinders.push_back(cylinder);
    }
}

int main() {
    // Load data from file
    std::vector<Eigen::VectorXd> svd_cylinders;
    load_svd_cylinders("svd_cylinders.txt", svd_cylinders);

    FastDistMat fdm(svd_cylinders);

    std::vector<std::pair<int, int> > ij;
    std::vector<std::pair<double, double> > scores;

    double threshold = 0.3;
    fdm.calculate_alignment_adjacency(threshold, ij, scores);

    std::ofstream outfile_ij("ij.bin", std::ios::binary);
    for (const auto& row : ij) {
        outfile_ij.write(reinterpret_cast<const char*>(&row), sizeof(row));
    }
    outfile_ij.close();

    std::ofstream outfile_scores("scores.bin", std::ios::binary);
    for (const auto& row : scores) {
        outfile_scores.write(reinterpret_cast<const char*>(&row), sizeof(row));
    }
    outfile_scores.close();

    std::cout << "Done!" << std::endl;

    return 0;
}
