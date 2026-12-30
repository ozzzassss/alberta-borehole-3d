"""Stacked strata meshes shared by the build steps. Pure functions, no file access."""
import numpy as np
from collections import Counter


def stack_mesh(xy, gl, top, base, tris):
    """Build non-overlapping units on one shared mesh, clipping from the top unit down.

    top/base: depths, shape (units, holes), youngest first, NaN where a unit is absent.
    Every triangle is split at its edge midpoints. A unit thins to zero at the midpoint
    between a hole with it and a hole without it. All units share the same triangles, so
    if they are ordered at every vertex they are ordered everywhere (linear interpolation).
    Returns plan points, faces, z-top and z-base per unit, and metres clipped per unit and hole."""
    nu, nh = top.shape
    has, zt, zb = ~np.isnan(top), gl - top, gl - base
    pts, T, B, R, mid, F = list(xy), list(zt.T), list(zb.T), list(has.T), {}, []

    def m(i, j):
        k = (min(i, j), max(i, j))
        if k not in mid:
            mid[k] = len(pts); pts.append((xy[i] + xy[j]) / 2)
            both = has[:, i] & has[:, j]
            # Zero-thickness pinch elevation: the present hole's mid-depth below local ground.
            d = np.array([np.nanmean([top[u, i], base[u, i], top[u, j], base[u, j]]) if has[u, i] | has[u, j] else np.nan for u in range(nu)])
            z = (gl[i] + gl[j]) / 2 - d
            T.append(np.where(both, (zt[:, i] + zt[:, j]) / 2, z)); B.append(np.where(both, (zb[:, i] + zb[:, j]) / 2, z)); R.append(both)
        return mid[k]
    for a, b, c in tris:
        p, q, r = xy[[a, b, c]]
        if (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]) < 0:
            b, c = c, b
        ab, bc, ca = m(a, b), m(b, c), m(c, a)
        F += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
    pts, T, B, R = np.array(pts, float), np.array(T).T, np.array(B).T, np.array(R).T
    raw = np.where(R, T - B, 0)
    ceil = np.full(len(pts), np.inf)
    for u in range(nu):                         # clip every real layer by the ones above it
        T[u] = np.where(R[u], np.minimum(T[u], ceil), T[u]); B[u] = np.where(R[u], np.minimum(B[u], T[u]), B[u])
        ceil = np.where(R[u], np.minimum(ceil, B[u]), ceil)
    floor, known = np.full(len(pts), -np.inf), ~np.isnan(T)
    for u in range(nu)[::-1]:                   # pinch points carry no rock, so move them into the gap
        T[u] = np.where(R[u] | ~known[u], T[u], np.maximum(T[u], floor)); B[u] = np.where(R[u], B[u], T[u])
        floor = np.fmax(floor, T[u])
    ceil = np.full(len(pts), np.inf)
    for u in range(nu):
        T[u] = np.where(R[u] | ~known[u], T[u], np.minimum(T[u], ceil)); B[u] = np.where(R[u], B[u], T[u])
        ceil = np.fmin(ceil, B[u])
    return pts, np.array(F), T, B, (raw - np.where(R, T - B, 0))[:, :nh]


def unit_mesh(pts, F, zt, zb):
    """Vertices (x, y, ztop, zbase) and faces of the part of the mesh where a unit exists."""
    f = F[(np.nan_to_num(zt - zb)[F] > 1e-6).any(axis=1)]
    used, inv = np.unique(f, return_inverse=True)
    return np.column_stack([pts[used], zt[used], zb[used]]), inv.reshape(-1, 3)


def boundary_edges(F):
    """Directed edges used by exactly one face."""
    e = [(f[k], f[(k + 1) % 3]) for f in F for k in range(3)]
    c = Counter(tuple(sorted(s)) for s in e)
    return [s for s in e if c[tuple(sorted(s))] == 1]


def loops(edges):
    nxt = {}
    for a, b in edges:
        nxt.setdefault(a, []).append(b)
    out = []
    while nxt:
        a = start = next(iter(nxt)); L = [a]
        while True:
            b = nxt[a].pop()
            if not nxt[a]:
                del nxt[a]
            if b == start:
                break
            L.append(b); a = b
        out.append(L)
    return out


def closed_solid(V, F, scale=1.0):
    """Watertight triangle mesh between top and base. Zero-thickness vertices are shared."""
    P, top, bot = [], {}, {}
    for i, (x, y, t, b) in enumerate(V):
        top[i] = len(P); P.append((x, y, t * scale)); bot[i] = top[i]
        if t - b > 1e-6:
            bot[i] = len(P); P.append((x, y, b * scale))
    T = [(top[a], top[b], top[c]) for a, b, c in F]
    T += [(bot[a], bot[c], bot[b]) for a, b, c in F]
    for a, b in boundary_edges(F):
        T += [(top[b], top[a], bot[a]), (top[b], bot[a], bot[b])]
    T = [t for t in T if len(set(t)) == 3]
    return np.array(P), T


def volume(P, T):
    P = P - P.mean(axis=0)
    return sum(np.dot(P[a], np.cross(P[b], P[c])) for a, b, c in T) / 6


def is_closed(T):
    c = Counter((t[k], t[(k + 1) % 3]) for t in T for k in range(3))
    return all(c[e] == c[e[::-1]] for e in c)


if __name__ == "__main__":
    xy = np.array([[0, 0], [2, 0], [2, 2], [0, 2.]]); g = np.zeros(4); tri = np.array([[0, 1, 2], [0, 2, 3]]); n = np.nan
    top = np.array([[0, 0, n, 0], [1, n, 1, 1], [1, 2, 2, 2]], float)   # unit 3 starts inside unit 2 at hole 0
    base = np.array([[1, 1, n, 1], [2, n, 2, 2], [3, 3, 3, 3]], float)
    pts, F, T, B, cut = stack_mesh(xy, g, top, base, tri)
    order = np.array([v for u in range(3) for v in (T[u], B[u])])
    for f in F:                                       # ordered at every vertex, ignoring absent units
        for v in f:
            z = order[:, v]; z = z[~np.isnan(z)]; assert (np.diff(z) <= 1e-9).all(), z
    assert np.allclose(cut[2], [1, 0, 0, 0]) and np.allclose(cut[:2], 0)
    for u in range(3):
        P, S = closed_solid(*unit_mesh(pts, F, T[u], B[u])); assert is_closed(S) and volume(P, S) > 0
    P, S = closed_solid(*unit_mesh(*stack_mesh(xy, g, np.zeros((1, 4)), np.ones((1, 4)), tri)[:2], np.zeros(9), -np.ones(9)))
    assert abs(volume(P, S) - 4) < 1e-9
    print("geometry ok")
