"""Periodic regular-solution Cahn–Hilliard model. Arrays are indexed [y, x]."""
from dataclasses import dataclass
import numpy as np
from scipy.fft import rfft2, irfft2


@dataclass(frozen=True)
class Material:
    chi: float = 2.6
    mx: float = 1.
    my: float = 1.
    kx: float = 1.
    ky: float = 1.

    def __post_init__(self):
        values = np.array(list(vars(self).values()))
        if not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("Parameters must be finite and positive")

    def curvature(self, c):
        return 1 / (c * (1 - c)) - 2 * self.chi

    def rate(self, qx, qy, c=.5):
        transport = self.mx * qx**2 + self.my * qy**2
        cost = self.kx * qx**2 + self.ky * qy**2
        return -transport * (self.curvature(c) + cost)


def check(c):
    if not (np.min(c) > 0 and np.max(c) < 1):
        raise ValueError("Occupation outside (0,1). Reduce dt or perturbation.")


def potential(c, chi):
    check(c)
    return np.log(c) - np.log1p(-c) + chi * (1 - 2*c)


def initial(n, length, seed, mean=.5, amplitude=.005):
    """Band-limited continuum noise, identical coefficients on nested grids."""
    if n < 32 or length <= 0:
        raise ValueError("Use n >= 32 and positive length")
    rng = np.random.default_rng(seed)
    x = 2*np.pi*np.arange(n)/n
    z = np.zeros((n, n))
    for j in range(12):
        for i in range(-11, 12):
            if (j == 0 and i <= 0) or i*i+j*j > 121:
                continue
            a, b = rng.normal(size=2)
            phase = i*x + j*x[:, None]
            z += a*np.cos(phase) + b*np.sin(phase)
    c = mean + amplitude*(z-z.mean())/z.std()
    check(c)
    return c


class Grid:
    """Real FFT with explicit Hermitian multiplicities for Parseval sums."""
    def __init__(self, n, length, material):
        if n < 4 or length <= 0:
            raise ValueError("Invalid domain")
        self.n, self.length, self.p = n, length, material
        x = 2*np.pi*np.fft.rfftfreq(n, length/n)
        y = 2*np.pi*np.fft.fftfreq(n, length/n)[:, None]
        self.mob = material.mx*x*x + material.my*y*y
        self.cost = material.kx*x*x + material.ky*y*y
        self.q = np.hypot(x, y)
        self.angular = np.divide(x*x-y*y, self.q**2,
                                 out=np.zeros_like(self.q), where=self.q > 0)
        self.weights = np.full(x.size, 2.)
        self.weights[0] = 1
        if n % 2 == 0:
            self.weights[-1] = 1

    def inverse(self, h):
        return irfft2(h, s=(self.n, self.n))

    def step(self, c, h, dt, stabilization=1.):
        """Return updated field and coefficients, keeping mode zero untouched."""
        if not np.isfinite(dt) or dt <= 0 or stabilization < 0:
            raise ValueError("Invalid step parameters")
        den = 1 + dt*self.mob*(self.cost + stabilization)
        force = rfft2(potential(c, self.p.chi)) + self.cost*h
        new = h - dt*self.mob*force/den
        field = self.inverse(new)
        check(field)
        return field, new

    def energy(self, c, h):
        check(c)
        f = c*np.log(c) + (1-c)*np.log1p(-c) + self.p.chi*c*(1-c)
        return f.mean() + .5*np.sum(self.cost*self.weights*abs(h)**2)/self.n**4

    def diagnostics(self, c, h):
        power = self.weights*abs(h)**2/self.n**4
        power[0, 0] = 0
        var = power.sum()
        return dict(energy=self.energy(c, h), mean=c.mean(), low=c.min(),
                    high=c.max(), sd=np.sqrt(var),
                    alignment=np.sum(self.angular*power)/var if var else np.nan,
                    scale=2*np.pi*var/np.sum(self.q*power) if var else np.nan)


def integrate(grid, c, dt, steps, interval=25, save=()):
    """Monitor all steps, record downsampled metrics and requested fields."""
    if c.shape != (grid.n, grid.n) or steps < 1 or interval < 1:
        raise ValueError("Invalid field shape or step counts")
    h = rfft2(c)
    mass, prev = c.mean(), grid.energy(c, h)
    drift = rise = 0.
    frames, rows = {}, []
    for k in range(steps+1):
        if k in save:
            frames[k] = c.copy()
        if k % interval == 0 or k == steps:
            rows.append(dict(time=k*dt, **grid.diagnostics(c, h),
                             max_drift=drift, max_rise=rise))
        if k == steps:
            break
        c, h = grid.step(c, h, dt)
        energy = grid.energy(c, h)
        drift = max(drift, abs(c.mean()-mass))
        rise = max(rise, energy-prev)
        if drift > 1e-12 or rise > 1e-12:
            raise ArithmeticError(f"Step {k+1}: drift={drift}, rise={rise}")
        prev = energy
    return c, rows, frames
