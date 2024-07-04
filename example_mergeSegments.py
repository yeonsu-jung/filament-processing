# %%
# %matplotlib qt
from matplotlib import pyplot as plt
import pickle
import numpy as np
import networkx as nx
import os
import filamentprocessing
import pickle


# %%
# segment: continguously connected points; d < sqrt(3) 
# vertex: each point in the segment
# edge: two connected vertices

class Segment: # designed to give staticmethods
    def __init__(self,segment):
        # segment is a Nx3 numpy array
        assert segment.shape[1] == 3
        self.segment = segment
    # length, curvature, etc...
    
    @staticmethod
    def sort_curve(segment):
        centroid = np.mean(segment,axis=0)
        segment_centered = segment - centroid        
        _,_, V = np.linalg.svd(segment_centered, full_matrices=False)
        v1 = V[0,:]
        orientation = v1 * np.sign(np.sum(v1 * (segment_centered[-1, :] - segment_centered[0, :])))
        slist = np.dot((segment - centroid), orientation)
        sorted_indices = np.argsort(slist)
        return centroid + segment_centered[sorted_indices]

    @staticmethod
    def edge_lengths(segment):
        return (np.sqrt(np.sum(np.diff(segment,axis=0)**2,axis=1)))

    @staticmethod
    def seg_len(segment):
        return np.sum(np.sqrt(np.sum(np.diff(segment,axis=0)**2,axis=1)))

    @staticmethod
    def curvature_of_polygonal_curve(segment):
        tan2 = segment[2:,:] - segment[1:-1,:]    
        tan1 = segment[1:-1,:] - segment[:-2,:]
        
        nom = np.linalg.norm(2*np.cross(tan1,tan2,axis=1),axis=1)
        den = np.sum(tan1*tan2,axis=1)
        # curvature = np.sum(nom/den)
        return nom/den

    @staticmethod
    def break_curved_rods(segment,curvature_threshold):
        curvature = Segment.curvature_of_polygonal_curve(segment)
        break_points = np.where(np.abs(curvature)>curvature_threshold)[0]
        if len(break_points)==0:
            return [segment]
        else:
            segments = []
            start_idx = 0
            for bp in break_points:
                segments.append(segment[start_idx:bp+1])
                start_idx = bp
            segments.append(segment[start_idx:])
            return segments
        
    def plot(segment,ax=None):
        if ax is None:
            fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
            ax.plot(segment[:,0],segment[:,1],segment[:,2])
        else:
            ax.plot(segment[:,0],segment[:,1],segment[:,2])
        ax.axis('equal')
        return ax

class Segments:
    def __init__(self,segments):
        import filamentprocessing
        import networkx as nx        
        self.segments = segments
        
    def prune_segments(self,error_threshold,curvature_threshold):
        
        def break_segments(segs):
            new_segments = []
            for seg in segs:
                edge_len = Segment.edge_lengths(seg)
                grph = nx.Graph()
                grph.add_nodes_from(range(len(seg)))

                for i in range(len(seg)-1):
                    if edge_len[i] <= np.sqrt(3):
                        grph.add_edge(i,i+1)
                    
                clusters = list(nx.connected_components(grph))
                for i,cluster in enumerate(clusters):
                    if len(cluster) == 1:                
                        continue
                    rr = np.array(seg,dtype=np.float64)            
                    new_segments.append(rr[list(cluster)])
                
            return new_segments

        _segments = segm.initial_prune_segments()
        _segments = break_segments(_segments)
        for i,seg in enumerate(_segments):
            _segments[i] = Segment.sort_curve(seg)

        self.segments = _segments
        self.segments = self.break_curved_segments(1,10)
        self.inspect_segments(visualize=True)

        
    def initialize_filament_processing(self,dist_threshold=50,align_threshold=1,svd_cutoff=1.):
        self.fp = filamentprocessing.FilamentProcessing(self.segments,dist_threshold,align_threshold,svd_cutoff)
        
        
    def update_segments(self,segments):
        self.segments = segments
        self.fp.update_filaments(segments)
        
    def calculate_end_to_end_properties(self,dist_threshold,shrinkage=1):
        self.fp.calculate_end_to_end_properties(dist_threshold,shrinkage)
        
    def get_end_points(self):
        return self.fp.get_end_points()
    
    def get_corrected_end_points(self):
        return self.fp.get_corrected_end_points()
    
    def get_end_tangents(self):
        return self.fp.get_end_tangents()
    
    def calculate_end_to_end_scores(self,dist_threshold,same_sideness=0.5):
        self.fp.calculate_end_to_end_scores(dist_threshold,same_sideness)
        
    def get_end_ab(self):
        return self.fp.get_end_ab()
    
    def get_end_scores(self):
        return self.fp.get_end_scores()
    
    def get_svd_ij(self):
        return self.fp.get_svd_ij()
    
    def get_svd_scores(self):
        return self.fp.get_svd_scores()
    
    def get_svd_cylinders(self):
        return self.fp.get_svd_cylinders()
    
    def end_to_end_clustering(self,number_of_endpoint_averaging=10,dist_threshold=30,same_sideness=0.5,align_threshold=0.15,shrinkage=1):
        import time
        
        
        self.fp.calculate_end_to_end_properties(number_of_endpoint_averaging,shrinkage)
        self.endpoints = self.get_end_points()
        self.corrected_end_points = self.get_corrected_end_points()
        self.endtangents = self.get_end_tangents()
        
        start = time.time()
        self.fp.calculate_end_to_end_scores(dist_threshold,same_sideness)        
        print(f'Elapsed time for end-to-end distance calculation: {time.time() - start:.2f} s')
        
        _pruned_edges = self.fp.prune_edges(dist_threshold,align_threshold)
        pruned_edges = [(tmp.u,tmp.v,tmp.weight) for tmp in _pruned_edges]
        
        self.pruned_graph = nx.Graph()
        self.pruned_graph.add_nodes_from(range(len(self.segments)*2))
        self.pruned_graph.add_weighted_edges_from(pruned_edges)
        
        self.end_to_end_cluster = list(nx.connected_components(self.pruned_graph))
        self.cluster_size_list = [len(x) for x in self.end_to_end_cluster]
        
        print(f'Number of end points: {len(self.segments)*2}')
        print(f'Number of connected components: {len(self.end_to_end_cluster)}')
        print(f'Max. cluster size {np.max(self.cluster_size_list)} at {np.argmax(self.cluster_size_list)}')
        
        next_round = []
        self.length_list = []
        for i_,cc in enumerate(self.end_to_end_cluster):
            cc = list(cc)
            subgraph = self.pruned_graph.subgraph(cc)
            eps = [node for node in subgraph.nodes if subgraph.degree[node] == 1]

            if len(eps) != 2:
                print(f'Cluster {i_} does not have exactly two endpoints.')
                continue                
                # raise ValueError("The graph does not have exactly two endpoints.")


            # Find the shortest path between the two endpoints
            path = nx.shortest_path(subgraph, source=eps[0], target=eps[1])
            straight_curve = []
            for i_ in path[::2]:
                if i_ % 2 == 0:
                    straight_curve.append(self.segments[i_//2])
                elif i_ % 2 == 1:
                    straight_curve.append(self.segments[i_//2][::-1])
            straight_curve = np.vstack(straight_curve)
            straight_curve = Segment.sort_curve(straight_curve)
            next_round.append(straight_curve)            
            self.length_list.append(Segment.seg_len(straight_curve))
            
        # sort by length
        next_round = [x for _, x in sorted(zip(self.length_list, next_round), key=lambda pair: -pair[0])]
        
        self.next_round = next_round
            
        return next_round
        
        
    def inspect_clustering(self):
        plt.close('all')
        fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
        for i in range(len(self.segments)):
            ax.plot(self.segments[i][:,0],self.segments[i][:,1],self.segments[i][:,2],'-')
        
        fig,ax=plt.subplots(1,1)
        length_list = []
        for rr in self.segments:
            length_list.append(Segment.seg_len(rr))
        log_bins = np.logspace(np.log10(1),np.log10(2000),100)
        ax.hist(length_list,bins=log_bins)
        ax.set_xscale('log')
        
        return length_list
    def plot_length_histogram(self):
        bins = np.linspace(10,1000,100)
        fig,ax=plt.subplots(1,1)
        plt.hist(self.length_list,bins=bins,density=True)
        

    def plot_large_clusters(self,num_to_show):
        cluster_size_list = [len(x) for x in self.end_to_end_cluster]
        i_max_list = np.argsort(cluster_size_list)[-num_to_show:]
        
        plt.close('all')
        fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
        for i_max in i_max_list:            
            cc_max = self.end_to_end_cluster[i_max]
            
            joined = []
            for i_ in cc_max:
                if i_ % 2 == 1:
                    continue
                ax.plot(self.segments[i_//2][:,0],self.segments[i_//2][:,1],self.segments[i_//2][:,2],'.',alpha=0.2)
                joined.append(self.segments[i_//2])
                
            if len(joined) == 0:
                continue
            
            joined = np.vstack(joined)
            joined = Segment.sort_curve(joined)
            ax.plot(joined[:,0],joined[:,1],joined[:,2],linewidth=1,color='k',alpha=0.5)
            
        ax.axis('equal')
        return ax
            
    def check_nearby_segments(self,i_segment,search_radius):
        ep1 = self.endpoints[i_segment*2]
        ep2 = self.endpoints[i_segment*2+1]
        
        dist1 = np.linalg.norm(self.endpoints - ep1,axis=1)
        dist2 = np.linalg.norm(self.endpoints - ep2,axis=1)
        
        mask = (dist1 < search_radius) | (dist2 < search_radius)
        return np.where(mask)[0]
    
    def check_short_segments(self,length_threshold):
        short_segment_labels = np.where(np.array(self.length_list) < length_threshold)[0]
        nnz = np.count_nonzero(short_segment_labels)
        print(f'Number of short segments: {nnz}')
        trimmed = []
        fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
        for i in range(len(self.end_to_end_cluster)):
            cc_max = self.end_to_end_cluster[i]
            joined = []
            for i_ in cc_max:
                if i_ % 2 == 1:
                    continue
                # ax.plot(self.segments[i_//2][:,0],self.segments[i_//2][:,1],self.segments[i_//2][:,2],'.',alpha=0.2)
                joined.append(self.segments[i_//2])

            joined = np.vstack(joined)
            joined = Segment.sort_curve(joined)
            
            if (self.length_list[i] > length_threshold):
                trimmed.append(joined)
            else:            
                ax.plot(joined[:,0],joined[:,1],joined[:,2],linewidth=1,alpha=0.5)
            
        return trimmed
    
    def check_long_segments(self,length_threshold):
        long_segment_labels = np.where(np.array(self.length_list) > length_threshold)[0]
        nnz = np.count_nonzero(long_segment_labels)
        print(f'Number of long segments: {nnz}')
        trimmed = []
        fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
        for i in range(len(self.end_to_end_cluster)):
            cc_max = self.end_to_end_cluster[i]
            joined = []
            for i_ in cc_max:
                if i_ % 2 == 1:
                    continue
                # ax.plot(self.segments[i_//2][:,0],self.segments[i_//2][:,1],self.segments[i_//2][:,2],'.',alpha=0.2)
                joined.append(self.segments[i_//2])

            joined = np.vstack(joined)
            joined = Segment.sort_curve(joined)
            
            if (self.length_list[i] < length_threshold):
                trimmed.append(joined)
            else:            
                ax.plot(joined[:,0],joined[:,1],joined[:,2],linewidth=1,alpha=0.5)
            
        return trimmed
    
    
    
    def break_segments(self):
        new_segments = []
        for seg in self.segments:
            edge_len = Segment.edge_lengths(seg)
            grph = nx.Graph()
            grph.add_nodes_from(range(len(seg)))

            for i in range(len(seg)-1):
                if edge_len[i] <= np.sqrt(3):
                    grph.add_edge(i,i+1)
                
            clusters = list(nx.connected_components(grph))
            for i,cluster in enumerate(clusters):
                if len(cluster) == 1:                
                    continue
                rr = np.array(seg,dtype=np.float64)            
                new_segments.append(rr[list(cluster)])
            
        return new_segments

    
    def initial_prune_segments(self):
        # simple sort; "robust way?" this only works for relatively straight one.
        pruned = []
        for i,seg in enumerate(self.segments):
            seg = np.unique(seg,axis=0)
            pruned.append(Segment.sort_curve(seg))
            
        return pruned
    
    def break_curved_segments(self,error_threshold,curvature_threshold):
        _,segments_error_list = self.inspect_segments(visualize=False)
        broken_segments_list = []
        for i in np.where(segments_error_list>error_threshold)[0]:
            rr = self.segments[i]
            broken_pieces = Segment.break_curved_rods(rr,curvature_threshold)    
            for bp in broken_pieces:                
                broken_segments_list.append(bp)
                
        new_segments = [seg for i,seg in enumerate(self.segments) if segments_error_list[i]<=error_threshold]
        new_segments = new_segments + broken_segments_list
                        
        return new_segments
    
    def plot(self,ax=None):
        if ax is None:
            fig,ax=plt.subplots(1,1,subplot_kw={'projection':'3d'})
            for seg in self.segments:
                ax.plot(seg[:,0],seg[:,1],seg[:,2])
        else:
            for seg in self.segments:
                ax.plot(seg[:,0],seg[:,1],seg[:,2])
                

# %%
if __name__ == '__main__':
    segments_file_path = './pruned_segments.pkl'

    with open(segments_file_path, 'rb') as f:
        pruned_segments = pickle.load(f)

    # %%
    # initialization
    segm = Segments(pruned_segments)
    segm.initialize_filament_processing()
    next_round = segm.end_to_end_clustering(number_of_endpoint_averaging=30,dist_threshold=10,align_threshold=0.1)
    
    # %%
    # loop
    save_folder = 'histograms'
    os.makedirs(save_folder,exist_ok=True)
    tracker = 0
    
    dist_threshold = 30
    dist_threshold_inc = 2
    for _i in range(20):
        new_segm = Segments(next_round)
        new_segm.initialize_filament_processing()
        next_round = new_segm.end_to_end_clustering(number_of_endpoint_averaging=50,dist_threshold=30,align_threshold=0.05)
        plt.close('all')
        new_segm.plot_length_histogram()
        
        plt.savefig(f'{save_folder}/length_histogram_{tracker}.png')
        plt.xlabel('Length (nm)')
        plt.ylabel('Probability density')
        tracker += 1
    
    # %%
    new_segm.check_short_segments(200)
    plt.show()

    # %%
    new_segm.check_long_segments(450)
    plt.show()