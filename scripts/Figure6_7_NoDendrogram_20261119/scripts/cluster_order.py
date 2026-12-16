import numpy as np
from scipy.spatial.distance import pdist,squareform
from scipy.cluster.hierarchy import linkage,leaves_list

def cluster_patterns(values):
    values=np.asarray(values,dtype=float)
    if values.ndim!=2 or values.shape[1]!=6 or not np.isfinite(values).all():
        raise ValueError('Clustering requires complete finite six-axis vectors')
    norms=np.linalg.norm(values,axis=1)
    if np.any(norms<=0):
        raise ValueError('A zero-norm change vector has undefined cosine distance')
    distances=pdist(values,metric='cosine')
    if not np.isfinite(distances).all():raise ValueError('Nonfinite cosine distance')
    # Suppress only roundoff outside the mathematical [0,2] interval.
    distances=np.clip(distances,0,2)
    tree=linkage(distances,method='average',optimal_ordering=True)
    return leaves_list(tree).astype(int),tree,squareform(distances)
