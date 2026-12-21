"""Recovered fixed-mask scan and velocity-plane estimators.

The two archived analyses used different velocity references. The fixed-mask
scan uses the full finite-map mean. A fitted intercept makes plane slopes
invariant to this constant offset.
"""
import numpy as np


def wrap(angle):
    """Undirected axis angle in [-90,90) degrees."""
    return (angle + 90) % 180 - 90


def major_axis(X, Y, weight):
    """The principal direction of the spatial second-moment tensor."""
    weight = np.maximum(weight, 0)
    total = weight.sum()
    xc = (weight * X).sum() / total
    yc = (weight * Y).sum() / total
    dx, dy = X-xc, Y-yc
    cov = np.array([
        [(weight*dx*dx).sum(), (weight*dx*dy).sum()],
        [(weight*dx*dy).sum(), (weight*dy*dy).sum()]
    ]) / total
    eig, vec = np.linalg.eigh(cov)
    theta = wrap(np.degrees(np.arctan2(vec[1, -1], vec[0, -1])))
    return theta, eig[-1]/eig[0]


def plane_angle(X, Y, V, mask, robust=False):
    """Unweighted fit v=v0 + gx*(x-xc)+gy*(y-yc)."""
    x, y, v = X[mask], Y[mask], V[mask]
    A = np.column_stack([np.ones(len(x)), x-x.mean(), y-y.mean()])
    w = np.ones(len(v))
    for _ in range(7 if robust else 1):
        coefficients = np.linalg.lstsq(A * np.sqrt(w[:,None]),
                                        v * np.sqrt(w), rcond=None)[0]
        if not robust:
            break
        residual = v-A@coefficients
        sigma = 1.4826*np.median(np.abs(residual-np.median(residual)))
        if sigma <= 1e-14:
            break
        w = np.minimum(1., 1.345*sigma/(np.abs(residual)+1e-15))
    _, gx, gy = coefficients
    return wrap(np.degrees(np.arctan2(gy, gx)))


def find_axis(los, free, inrot=0.0, step=0.5, threshold=1e-3):
    """Return a signed axial angle, maximum score and full score curves.

    Axes are sampled on one fixed grid in the ORIGINAL frame, [-90, 90).
    For exact ties, choose the maximizing axis closest to the original
    horizontal axis; this is a convention, not a claim of a unique maximum.
    The returned correction is relative to the analytically rotated frame.
    """
    los = np.asarray(los, dtype=float)
    free = np.asarray(free, dtype=float)
    if los.ndim != 2 or free.shape != los.shape:
        raise ValueError('LOS and emission maps must be matching 2D arrays.')
    if not (np.isfinite(inrot) and np.isfinite(step) and 0 < step <= 180):
        raise ValueError('inrot must be finite and step must be in (0, 180].')
    if not (np.isfinite(threshold) and 0 <= threshold < 1):
        raise ValueError('threshold must be in [0, 1).')

    good_los = np.isfinite(los)
    good_free = np.isfinite(free)
    if not good_los.any() or not good_free.any():
        raise ValueError('The maps contain no usable finite data.')
    peak = free[good_free].max()
    if peak <= 0:
        raise ValueError('The emission map has no positive peak.')

    # Calculate this ONCE, on the original maps, before any rotation.
    mask = good_los & good_free & (free > threshold * peak)
    n = int(mask.sum())
    if n == 0:
        raise ValueError('No pixels pass the emission threshold.')
    systemic = los[good_los].mean()
    vm = (los - systemic)[mask]
    if np.all(vm == 0):
        raise ValueError('All selected velocities are zero: no sign axis exists.')

    ny, nx = los.shape
    xx = -4 + (np.arange(nx) + 0.5) * 8 / nx
    yy = -4 + (np.arange(ny) + 0.5) * 8 / ny
    X, Y = np.meshgrid(xx, yy)
    xm, ym = X[mask], Y[mask]

    # Analytically rotate the POINT COORDINATES, retaining every selected pixel.
    b = np.deg2rad(inrot % 360)
    xr = xm * np.cos(b) + ym * np.sin(b)
    yr = -xm * np.sin(b) + ym * np.cos(b)

    axes = np.arange(-90.0, 90.0, step)  # fixed ORIGINAL-frame candidate axes
    relative_angles = axes - inrot
    positive = np.zeros(axes.size, dtype=np.int64)
    negative = np.zeros(axes.size, dtype=np.int64)

    for j, angle in enumerate(relative_angles):
        a = np.deg2rad(angle % 360)
        xprime = xr * np.cos(a) + yr * np.sin(a)
        # Treat points exactly on a dividing line consistently despite roundoff.
        xprime[np.abs(xprime) < 1e-12] = 0.0
        prod = vm * xprime
        positive[j] = np.count_nonzero(prod > 0)
        negative[j] = np.count_nonzero(prod < 0)

    matches = np.maximum(positive, negative)
    tied = np.flatnonzero(matches == matches.max())
    # Resolve ties in the original frame, not by the order of a rotated scan.
    tie_order = np.lexsort((axes[tied], np.abs(axes[tied])))
    best = int(tied[tie_order[0]])

    return {
        'axis': float(axes[best]),
        'correction': float(relative_angles[best]),
        'fmax': float(matches[best] / n),
        'n': n,
        'tied_axes': axes[tied],
        'axes': axes,
        'fpv': positive / n,
        'fpvneg': negative / n,
        'score': matches / n,
        'systemic': float(systemic),
    }
