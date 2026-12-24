"""Coherent phonon transmission between identical monatomic leads."""
import numpy as np


def masses(n, delta, order, seed=0):
    """Exact 50:50 composition. Dimer blocks contain identical neighbors."""
    if not isinstance(n, (int, np.integer)) or n <= 0 or n % 4 or not 0 <= delta < 1:
        raise ValueError('Use a positive multiple of four and 0 <= delta < 1')
    pair = np.array([1-delta, 1+delta])
    rng = np.random.default_rng(seed)
    if order == 'alternating':
        return np.tile(pair, n//2)
    if order == 'random':
        return rng.permutation(np.tile(pair, n//2))
    if order == 'dimer':
        return rng.permutation(np.tile(pair, n//4)).repeat(2)
    if order == 'clean':
        return np.ones(n)
    raise ValueError('Unknown arrangement')


def log_transmission(m, omega):
    """Vectorized log determinant from tridiagonal pivots, unit springs."""
    m = np.asarray(m, dtype=float)
    w = np.asarray(omega, dtype=float)
    if m.ndim != 1 or not m.size or not np.all(np.isfinite(m) & (m > 0)):
        raise ValueError('Expected positive finite site masses')
    if not np.all((w > 0) & (w < 2)):
        raise ValueError('Sample the open propagating band (0,2)')
    w2 = w*w
    sine = w*np.sqrt(1-w2/4)
    lead = 1-w2/2 + 1j*sine
    # Diagonal 2 - m_i*w^2. Subtract one outgoing lead at each end.
    pivot = 2-m[0]*w2-lead
    logdet = np.zeros_like(w)
    for mass in m[1:]:
        logdet += np.log(np.abs(pivot))
        pivot = 2-mass*w2-1/pivot
    logdet += np.log(np.abs(pivot-lead))
    result = 2*(np.log(2*sine)-logdet)
    if not np.all(np.isfinite(result)) or np.any(result > 1e-7):
        raise ArithmeticError('Flux check failed')
    return result


def midpoint(bins):
    if not isinstance(bins, int) or bins < 2:
        raise ValueError('Need two or more frequency bins')
    return (np.arange(bins)+.5)*2/bins


def thermal_weight(w, theta):
    """Dimensionless Bose heat capacity, stable near zero and at high x."""
    if not np.isfinite(theta) or theta <= 0:
        raise ValueError('Temperature must be positive and finite')
    x = np.asarray(w)/theta
    return (x*np.exp(-x/2)/(-np.expm1(-x)))**2


def conductance(tau, theta):
    """G/(k_B omega_0 / 2pi) on a uniform midpoint grid, frequency last."""
    tau = np.asarray(tau)
    w = midpoint(tau.shape[-1])
    return 2*np.mean(tau*thermal_weight(w, theta), axis=-1)
