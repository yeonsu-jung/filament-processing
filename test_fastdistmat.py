import numpy as np
import fastdistmat

# Create example data as a list of NumPy arrays
dta = np.loadtxt("svd_cylinders.txt", delimiter=" ")

svd_cylinders = []
for i in range(dta.shape[0]):
    svd_cylinders.append(dta[i, :])
    if i == 10000:
        break

# Create an instance of FastDistMat
fdm = fastdistmat.FastDistMat(svd_cylinders)

# Calculate adjacency with a threshold of 0.3
fdm.calculate_alignment_adjacency(0.3)

ij = fdm.get_ij()
scores = fdm.get_scores()

len(ij)

# Get results
print("IJ:", ij)
print("Scores:", scores)

p1 = dta[0, 0:3]
p2 = dta[0, 3:6]
dta[21, 0:3]
q1 = dta[21, 0:3]
q2 = dta[21, 3:6]



