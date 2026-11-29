import numpy as np

eps = 1e-10

'''
We want to normalize each row of A to a unit vector
'''
def normalize(A):
    return A / (np.sqrt(np.sum(A * A, axis=1))[: , None] + eps)


def frobenius(A, B):
    A = normalize(A)
    B = normalize(B)
    return np.sqrt(np.sum(A * B))

def jaccard(A, B):
    pass

def sign_concordance(A, B):
    pass

def overlap_score(A, B):
    pass