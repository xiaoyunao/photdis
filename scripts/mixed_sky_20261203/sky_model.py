import numpy as np
from photdis.baseline_v0 import HistogramQRF
class DirectionForest(HistogramQRF):
    """CM features plus a fixed Galactic unit vector. Support comes from the parent."""
    def feature_matrix(self,mags):
        if mags.shape[1]!=6:raise ValueError('expected grz and Galactic xyz')
        return np.column_stack((super().feature_matrix(mags[:,:3]),mags[:,3:]))
