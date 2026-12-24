"""Controlled destruction of aligned pairs and closed-chain modes."""
import numpy as np
from .transport import masses


def disrupt(n, delta, broken, seed):
    """Make exactly 'broken' blocks mixed. Preserve composition and nest masks."""
    if not 0 < delta < 1 or broken % 2 or not 0 <= broken <= n//2:
        raise ValueError("Use positive contrast and an even number of mixed blocks")
    blocks = masses(n, delta, 'dimer', seed).reshape(-1, 2)
    rng = np.random.default_rng([seed, 911])
    light = rng.permutation(np.flatnonzero(blocks[:,0] < 1))
    heavy = rng.permutation(np.flatnonzero(blocks[:,0] > 1))
    # Interleave randomly ranked light and heavy blocks, then flip one site.
    indices = np.column_stack((light, heavy)).ravel()[:broken]
    sites = rng.integers(0, 2, size=n//2)[:broken]
    blocks[indices,sites] = 2-blocks[indices,sites]
    return blocks.ravel()


def modes(m):
    """Fixed endpoints, two external unit springs. Eigenvectors are mass weighted."""
    from scipy.linalg import eigh_tridiagonal
    m = np.asarray(m, dtype=float)
    if m.ndim != 1 or not m.size or not np.all(np.isfinite(m) & (m>0)):
        raise ValueError('Positive finite mass vector required')
    lam, vectors = eigh_tridiagonal(2/m, -1/np.sqrt(m[:-1]*m[1:]))
    participation = 1/(len(m)*np.sum(vectors**4,axis=0))
    return np.sqrt(lam), vectors, participation


def transfer_check(m, w):
    """Independent short-chain reference via a real unimodular transfer product."""
    q = 2*np.arcsin(w/2)
    z = np.exp(1j*q)
    product = np.eye(2)
    for mass in m:
        product = np.array([[2-mass*w*w,-1.],[1.,0.]]) @ product
    basis = np.array([[z,z.conjugate()],[1,1]])
    wave = np.linalg.solve(basis,product @ basis)
    return abs(wave[1,1])**-2
