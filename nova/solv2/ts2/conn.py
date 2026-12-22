"""Bond list from distances (1.3 x covalent radii sum); used to reject geometries that are not the intended species."""
import numpy as np
R = dict(H=.31, C=.76, N=.71, O=.66, F=.57, P=1.07, S=1.05, B=.84)
def bonds(s, X, f=1.25):
    X = np.array(X); return {(i, j) for i in range(len(s)) for j in range(i + 1, len(s)) if np.linalg.norm(X[i] - X[j]) < f * (R[s[i]] + R[s[j]])}
def mol_bonds(m):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()}
