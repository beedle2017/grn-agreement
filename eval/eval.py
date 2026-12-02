import numpy as np

eps = 1e-10

def normalize(A):
    # NOTE: normalized the entire matrix A by its Frobenius norm
    """Global Frobenius (L2) normalization of matrix A."""
    return A / (np.linalg.norm(A) + eps)


def frobenius(A, B):
    """Frobenius distance between globally L2-normalized matrices A and B."""
    A = normalize(A)
    B = normalize(B)
    return float(np.linalg.norm(A - B))

def _off_diag_mask(A, exclude_diagonal=True):
    mask = np.ones(A.shape, dtype=bool)
    if exclude_diagonal and A.ndim == 2 and A.shape[0] == A.shape[1]:
        np.fill_diagonal(mask, False)
    return mask


def jaccard(A, B, threshold=0.0, exclude_diagonal=True):
    """Jaccard similarity of active edges (|W| > threshold) between A and B."""
    valid = _off_diag_mask(A, exclude_diagonal=exclude_diagonal)
    bin_a = (np.abs(A) > threshold) & valid
    bin_b = (np.abs(B) > threshold) & valid
    union = np.sum(bin_a | bin_b)
    if union == 0:
        return 0.0
    return float(np.sum(bin_a & bin_b) / union)


def sign_concordance(A, B, threshold=0.0, exclude_diagonal=True):
    """Fraction of shared active edges where A and B agree on regulatory sign."""
    valid = _off_diag_mask(A, exclude_diagonal=exclude_diagonal)
    shared = (np.abs(A) > threshold) & (np.abs(B) > threshold) & valid
    if not np.any(shared):
        return float("nan")
    return float(np.mean(np.sign(A[shared]) == np.sign(B[shared])))


def overlap_score(A, B, k=None, threshold=0.0, exclude_diagonal=True):
    """
    Edge overlap score between A and B.
    - If k is None: Szymkiewicz-Simpson overlap coefficient |E_A ∩ E_B| / min(|E_A|, |E_B|).
    - If k is an int: Top-K overlap |top_k(|A|) ∩ top_k(|B|)| / k.
    """
    valid = _off_diag_mask(A, exclude_diagonal=exclude_diagonal)
    if k is not None:
        a_vals = np.abs(A[valid])
        b_vals = np.abs(B[valid])
        k = min(int(k), a_vals.size)
        if k <= 0:
            return 0.0
        top_a = set(np.argsort(a_vals)[-k:].tolist())
        top_b = set(np.argsort(b_vals)[-k:].tolist())
        return float(len(top_a & top_b) / k)

    bin_a = (np.abs(A) > threshold) & valid
    bin_b = (np.abs(B) > threshold) & valid
    denom = min(int(np.sum(bin_a)), int(np.sum(bin_b)))
    if denom == 0:
        return 0.0
    return float(np.sum(bin_a & bin_b) / denom)