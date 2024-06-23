from pathlib import Path
from scipy.io import loadmat
import numpy as np
import filamentprocessing

rod_data_root_dir = Path('/Users/yeonsu/Data/steel-rods-xray-data')
segments_file_path = rod_data_root_dir / 'alpha200_epsilon00' / 'segments.mat'

# "Literal" values - those are parameters
rod_length = 650
rod_length_margin = 30
max_nodes_each_cluster = 500
stairs = np.linspace(0.03,0.1,5)
# "Derived" values - those are calculated from the parameters

mat_obj = loadmat(segments_file_path)
segments = mat_obj['segments']
segments = [np.array(seg[0],dtype=np.float64) for seg in segments]
segments = segments[:1000]
# print(np.vstack(segments).shape[0]/650)

fp = filamentprocessing.FilamentProcessing(segments,1000,0.15)
fitted = fp.circlefit_rod(segments[0],0.0001,100000)

np.mean(segments[0],axis=0)
print(fitted.shape)
rr = segments[0]
print(rr.shape)

import time
start = time.time()
fp.calculate_filament_fitting_matrix()
print(f'Elapsed time: {time.time()-start}')

ij = fp.get_svd_ij()
len(ij)

fp.calculate_filament_distance_matrix(100,0.3) # dist and align
fp.get_fitting_scores()

scores = fp.get_scores()
scores[1]
scores[100]

ij[1]
ij[100]

from matplotlib import pyplot as plt
fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
for i in [1,41,188,482]:
    seg = segments[i]
    ax.plot(seg[:,0],seg[:,1],seg[:,2])
ax.axis('equal')
plt.show()

seg_1 = segments[1]
seg_41 = segments[41]
seg_188 = segments[188]
seg_482 = segments[482]


    

rr1 = segments[1]
rr2 = segments[3]

joined = np.vstack((rr1,rr2))
fit_rod = fp.circlefit_rod(joined,0.0001,100000)
np.mean(np.sqrt(np.sum((fit_rod - joined)**2,axis=1)))

from matplotlib import pyplot as plt
fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
ax.plot(segments[0][:,0],segments[0][:,1],segments[0][:,2],'o')
ax.plot(fitted[:,0],fitted[:,1],fitted[:,2])
ax.axis('equal')
plt.show()


np.sqrt(np.mean(np.sum((rr-fitted)**2,axis=1)))

def prep_svd_cylinder(cl,scale_factor = 1):
    N = len(cl)
    svd_cylinders = np.zeros((N,7))
    centroids = np.zeros((N,3))
    orientations = np.zeros((N,3))
    for i,c in enumerate(cl):
        center = c.mean(axis=0)
        centered = c - center
        
        u,s,v = np.linalg.svd(centered,full_matrices=False)
        orientation = v[0,:]
        slist = np.dot(centered, orientation)
        max_s = np.max(slist)
        min_s = np.min(slist)
        
        e1 = center + min_s*(v[0,:])*scale_factor 
        e2 = center + max_s*(v[0,:])*scale_factor 
        # r1 = s[1]*max_s/s[0]*2*scale_factor
        
        dlist = (centered - slist[:,None]*orientation)
        dlist = np.linalg.norm(dlist,axis=1)
        r1 = np.max(dlist)*scale_factor
        
        
        svd_cylinders[i,:] = np.hstack((e1,e2,r1))
        centroids[i,:] = center
        orientations[i,:] = orientation
        
    return svd_cylinders,centroids,orientations

svd_cyl,_,_ = prep_svd_cylinder(segments)
print(svd_cyl[9])


fp = filamentprocessing.FilamentProcessing(segments,1000,0.15)
svd_cyl_from_fp = fp.get_svd_cylinders()

ij = fp.get_svd_ij()
scores = fp.get_svd_scores()

import time
start = time.time()
fp.calculate_filament_distance_matrix(100,0.3) # dist and align
print(f'Elapsed time: {time.time()-start}')



ij = fp.get_ij()
scores = fp.get_scores()

print(len(ij))
print(len(scores))

import networkx as nx


ij = np.array(ij)
dist_score = np.array([x[0] for x in scores])
align_score = np.array([x[1] for x in scores])

mask = (align_score<0.01)
print(np.count_nonzero(mask))


Graph0 = nx.Graph()
Graph0.add_nodes_from(range(len(segments)))
# Graph0.add_weighted_edges_from(zip(ij[mask,0],ij[mask,1],dist_score[mask]))
Graph0.add_edges_from(zip(ij[mask,0],ij[mask,1]))

conncomp = list(nx.connected_components(Graph0))
print(len(conncomp))

cluster_size_list = [len(cc) for cc in conncomp]
np.argsort(cluster_size_list)[::-1]

from mpl_toolkits.mplot3d import Axes3D
import matplotlib.pyplot as plt

cc = conncomp[1997]
print(len(cc))
# fig=plt.figure()
# ax = fig.add_subplot(111, projection='3d')
fig,ax = plt.subplots(1,1,subplot_kw={'projection':'3d'})
for i in cc:
    seg_i = segments[i]
    ax.plot(seg_i[:,0],seg_i[:,1],seg_i[:,2])
ax.axis('equal')
plt.show()

# from matplotlib import pyplot as plt
# fig=plt.figure()
# ax = fig.add_subplot(111, projection='3d')
# for i,j in ij:
#     seg_i = segments[i]
#     seg_j = segments[j]
#     ax.plot(seg_i[:,0],seg_i[:,1],seg_i[:,2])
#     ax.plot(seg_j[:,0],seg_j[:,1],seg_j[:,2])
# plt.show()



print(svd_cyl_from_fp[9])
