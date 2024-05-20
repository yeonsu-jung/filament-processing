import numpy as np
import fastdistmat




def lumelsky_dist(point1s, point1e, point2s, point2e):
    """ Calculate the shortest distance between two line segments. """
    d1 = point1e - point1s
    d2 = point2e - point2s
    d12 = point2s - point1s

    D1 = np.dot(d1, d1)
    D2 = np.dot(d2, d2)
    S1 = np.dot(d1, d12)
    S2 = np.dot(d2, d12)
    R = np.dot(d1, d2)

    den = D1 * D2 - R**2

    if D1 == 0 or D2 == 0:
        if D1 != 0:  # line1 is a segment and line2 is a point
            u = 0
            t = fixbound(S1 / D1)
        elif D2 != 0:  # line2 is a segment and line1 is a point
            t = 0
            u = fixbound(-S2 / D2)
        else:  # both segments are points
            t = u = 0
    elif den == 0:  # lines are parallel
        t = 0
        u = (-S2 / D2)
        uf = fixbound(u)
        if uf != u:
            t = fixbound((uf * R + S1) / D1)
            u = uf
    else:  # general case
        t = fixbound((S1 * D2 - S2 * R) / den)
        u = ((t * R - S2) / D2)
        uf = fixbound(u)
        if uf != u:
            t = fixbound((uf * R + S1) / D1)
            u = uf

    # Compute distance
    dist = np.linalg.norm(d1 * t - d2 * u - d12)
    return dist


# @jit(nopython=True)
def fixbound(x):
    if x < 0.:
        return 0.
    elif x > 1:
        return 1.
    else:
        return x
    
    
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

ij[1]
scores[1]

p1 = dta[1, 0:3]
p2 = dta[1, 3:6]
q1 = dta[4, 0:3]
q2 = dta[4, 3:6]

lumelsky_dist(p1,p2,q1,q2)

