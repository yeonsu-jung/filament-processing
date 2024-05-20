#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include "fastDistMat.h"
// #include <omp.h>

// Clamps a value to the range [0, 1]
void load_svd_cylinders(const std::string& filename, vector<VectorXd>& svd_cylinders) {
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
    double threshold = 0.3;

    vector<VectorXd> svd_cylinders;
    std::vector<std::pair<int, int> > ij;
    std::vector<std::pair<double, double> > scores;

    load_svd_cylinders("svd_cylinders.txt", svd_cylinders);
    cout << "Loaded " << svd_cylinders.size() << " cylinders" << endl;

    FastDistMat fdm(svd_cylinders);
    fdm.calculateDistMat(threshold, ij, scores);
    
}
