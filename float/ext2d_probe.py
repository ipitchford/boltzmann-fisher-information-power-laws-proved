"""Float probe (numpy/scipy, NOT part of the certificate): 2D power-law kernel for large n = q - 1.

b(theta) = (1/n) lam^(-1-1/n) (1+lam)^(-3/2+1/n) (1 + lam n/2) / Theta_lam,  theta = Theta(lam) = pi - 2 I(lam),
I = int_0^{pi/2} (1 + lam g)^(-1/2), Theta_lam = int g (1 + lam g)^(-3/2), g = (1 - sin^n phi)/cos^2 phi.
Symmetrised ratio N/D on (0, pi/2], N = b(t) + b(pi - t), D = b0(t) + b0(pi - t), b0 = 2s P_s + kappa, 2s = 1/n.
Usage: python -I ext2d_probe.py n1 n2 ...
"""
import sys
import numpy as np
from scipy.special import zeta

xg, wg = np.polynomial.legendre.leggauss(24)


def nodes(n):
    """composite Gauss-Legendre nodes on [0, pi/2], graded towards pi/2 (boundary layer width 1/sqrt(n))."""
    h = np.pi / 2
    cuts = [0.0]
    w = 1 / np.sqrt(n)
    edge = h - 12 * w
    if edge > 0:
        cuts += list(np.linspace(0, edge, 40)[1:])
    d = min(12 * w, h) if edge > 0 else h
    k = 0
    while d > 1e-7 * w:
        cuts.append(h - d)
        d /= 1.5
        k += 1
    cuts.append(h)
    cuts = np.unique(np.array(cuts))
    a, b = cuts[:-1], cuts[1:]
    X = (a[:, None] + b[:, None]) / 2 + (b - a)[:, None] / 2 * xg[None, :]
    W = (b - a)[:, None] / 2 * wg[None, :]
    return X.ravel(), W.ravel()


def gfun(phi, n):
    c2 = np.cos(phi) ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        g = -np.expm1(0.5 * n * np.log1p(-c2)) / c2
    g = np.where(c2 < 1e-300, n / 2, g)
    return g


def kernel(n, lams):
    X, W = nodes(n)
    g = gfun(X, n)
    th, lb = [], []
    for lam in lams:
        x = lam * g
        one_minus = -np.expm1(-0.5 * np.log1p(x))           # 1 - (1+x)^(-1/2)
        Theta = 2 * np.sum(W * one_minus)
        Tl = np.sum(W * g * (1 + x) ** -1.5)
        logb = (-np.log(n) - (1 + 1 / n) * np.log(lam) + (-1.5 + 1 / n) * np.log1p(lam) + np.log1p(lam * n / 2)
                - np.log(Tl))
        th.append(Theta)
        lb.append(logb)
    th, lb = np.array(th), np.array(lb)
    return th, lb


def Ps(t, s):
    e = 1 + 2 * s
    return t ** -e + (2 * np.pi) ** -e * (zeta(e, 1 + t / (2 * np.pi)) + zeta(e, 1 - t / (2 * np.pi)))


def probe(n, kappas=(0.0, 0.1, 0.3, 1.0), verbose=True):
    s = 1 / (2 * n)
    lams = np.logspace(-16, 12, 2801)
    th, lb = kernel(n, lams)
    if not np.all(np.diff(th) > 0):
        print("  warning: Theta not increasing on grid")
    tt = np.concatenate([np.logspace(-9, np.log10(np.pi / 2), 3000)])
    tt = tt[(tt > th[0]) & (np.pi - tt < th[-1])]
    logb = lambda t: np.interp(t, th, lb)
    N = np.exp(logb(tt)) + np.exp(logb(np.pi - tt))
    gam = (n - 2) / n
    out = []
    for kap in kappas:
        D = 2 * s * (Ps(tt, s) + Ps(np.pi - tt, s)) + 2 * kap
        r = N / D
        c = r.min() / r.max()
        lam0 = 2 ** (1 + s) if kap == 0 else 2.0
        need = gam ** 2 / (4 * lam0)
        out.append((kap, c, need, tt[r.argmin()], tt[r.argmax()]))
        if verbose:
            print(f"  n={n:g} kappa={kap:.2f}: sym c1/C2 = {c:.4f} (need {need:.4f}, margin {c/need:.2f}x); "
                  f"argmin theta {tt[r.argmin()]:.3g}, argmax theta {tt[r.argmax()]:.3g}; range [{r.min():.4f}, {r.max():.4f}]")
    # pointwise b/(2s P_s) for information
    rp = np.exp(logb(tt)) / (2 * s * Ps(tt, s))
    if verbose:
        print(f"  pointwise b/(2s P_s) on (0, pi/2]: [{rp.min():.4f}, {rp.max():.4f}]; b(pi/2)={np.exp(logb(np.pi/2)):.4f}, "
              f"b(pi)~{np.exp(lb[-1]):.4f} at theta {th[-1]:.6f}")
    return out


if __name__ == "__main__":
    for a in sys.argv[1:]:
        probe(float(a))
