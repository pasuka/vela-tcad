"""Reference precision and output controls for the TrenchGate nodal field investigation.

Compare arrays after verifying bias, topology, regional vertex order and units
with compare_trenchgate_nmos_fields. Preserve the DP result for review.
"""
import numpy as np


def avalanche_review(vela, dp, ep, higher, rule):
    """Compare G in cm^-3 s^-1. Each ratio uses its own reference scale."""
    fields = [np.asarray(x, dtype=float) for x in (vela, dp, ep, higher)]
    a, d, e, h = fields
    if not all(x.ndim == 1 and x.size and x.shape == a.shape
               and np.isfinite(x).all() and np.all(x >= 0) for x in fields):
        raise ValueError("Expected aligned nonnegative finite regional generation rates")
    absolute, relative = rule["absolute"], rule["relative"]
    if not (np.isfinite([absolute, relative]).all() and absolute > 0 and relative > 0):
        raise ValueError("Invalid avalanche tolerances")

    def ratio(x, ref):
        with np.errstate(over="raise", invalid="raise"):
            return np.abs(x - ref) / (absolute + relative * ref)

    ratios = {
        "vela_dp": ratio(a, d), "vela_ep": ratio(a, e), "vela_higher": ratio(a, h),
        "dp_ep": ratio(d, e), "dp_higher": ratio(d, h), "ep_higher": ratio(e, h),
    }
    dp_failed = ratios["vela_dp"] > 1
    higher_stable = ratios["ep_higher"] <= 1
    matches_higher = (ratios["vela_ep"] <= 1) & (ratios["vela_higher"] <= 1)
    sensitive = dp_failed & (ratios["dp_ep"] > 1) & (ratios["dp_higher"] > 1)
    return {
        **ratios,
        "dp_failed": dp_failed,
        "precision_sensitive": sensitive & higher_stable & matches_higher,
        "review": np.logical_or.reduce([v > 1 for v in ratios.values()]),
    }


def _edges(cells):
    return np.stack([cells, np.roll(cells, -1, axis=1)], axis=-1)


def _geometry(xy, cells):
    """Average the two endpoint estimates of each one-sided dual face."""
    edges = _edges(cells)
    pairs, index, count = np.unique(np.sort(edges.reshape(-1, 2), axis=1),
                                    axis=0, return_inverse=True, return_counts=True)
    if (count > 2).any():
        raise ValueError("Nonmanifold edge")
    index = index.reshape(cells.shape)
    first, second = pairs.T
    delta = xy[second] - xy[first]
    normal = np.column_stack((-delta[:, 1], delta[:, 0]))
    other = np.roll(cells, 1, axis=1)
    side = ((xy[other] - xy[first[index]]) * normal[index]).sum(axis=2)
    if (side == 0).any():
        raise ValueError("Degenerate cell")
    left = side > 0
    count_left = np.bincount(index.ravel(), left.ravel(), minlength=len(count))
    if np.any((count == 2) & (count_left != 1)):
        raise ValueError("Overlapping cells")

    adjacent = [[] for _ in xy]
    for i, j in pairs:
        adjacent[i].append(j)
        adjacent[j].append(i)

    def interval(a, b):
        # Bisector x = midpoint + t * normal. The neighbor half planes
        # impose lower/upper bounds on t in units of the primal length.
        sizes = np.array([len(adjacent[i]) for i in a])
        v = np.repeat(xy[b] - xy[a], sizes, axis=0)
        neighbors = np.array([k for i in a for k in adjacent[i]])
        h = xy[neighbors] - xy[np.repeat(a, sizes)]
        slope = h[:, 1] * v[:, 0] - h[:, 0] * v[:, 1]
        bound = (h * (h - v)).sum(axis=1) * 0.5
        empty = (slope == 0) & (bound < 0)
        t = np.divide(bound, slope, out=np.zeros_like(bound), where=slope != 0)
        start = sizes.cumsum() - sizes
        low = np.maximum.reduceat(np.where(slope < 0, t, -np.inf), start)
        high = np.minimum.reduceat(np.where(slope > 0, t, np.inf), start)
        invalid = np.logical_or.reduceat(empty, start)
        low[invalid], high[invalid] = 1, 0
        return low[index], high[index]

    def face(low, high):
        extent = np.where(left, high - np.maximum(0, low), np.minimum(high, 0) - low)
        return np.maximum(0, extent)

    lo, hi = interval(first, second)
    reverse_lo, reverse_hi = interval(second, first)
    area = (face(lo, hi) + face(-reverse_hi, -reverse_lo)) * (
        delta * delta).sum(axis=1)[index] / 4
    if not np.isfinite(area).all():
        raise ValueError("Unbounded dual face")
    # Equal to twice the sum of both endpoint box volumes in the cell.
    weights = area + area.sum(axis=1, keepdims=True)
    return pairs, index, np.bincount(index.ravel(), weights.ravel())


def electric_field(xy_um, triangles, region_cells, potential_v):
    """Recover V/cm from V on the sorted unique vertices of one region.

    Supply the full geometry, including metal. Only edges of region_cells
    contribute voltage differences. The optional leading axis indexes biases.
    """
    xy = np.asarray(xy_um, dtype=float)
    cells, region = np.asarray(triangles), np.asarray(region_cells)
    if (xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all()
            or cells.ndim != 2 or cells.shape[1] != 3 or not cells.size
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= len(xy)
            or region.ndim != 1 or region.dtype.kind not in "iu" or not region.size
            or region.min() < 0 or region.max() >= len(cells)):
        raise ValueError("Invalid geometry or region")
    ids = np.unique(cells[region])
    v = np.asarray(potential_v, dtype=float)
    if (v.ndim not in (1, 2) or not v.size or v.shape[-1] != len(ids)
            or not np.isfinite(v).all()):
        raise ValueError("Invalid regional potential")
    pairs, index, weights = _geometry(xy, cells)
    selected = np.unique(index[region])
    i, j = np.searchsorted(ids, pairs[selected]).T
    x, y = (xy[ids[j]] - xy[ids[i]]).T
    w = weights[selected] / (x*x + y*y)

    def both(z):
        return (np.bincount(i, w*z, minlength=len(ids))
                + np.bincount(j, w*z, minlength=len(ids)))

    a, b, c = both(x*x), both(x*y), both(y*y)
    det = a*c - b*b
    if np.any(det <= 0) or not np.isfinite(det).all():
        raise ValueError("Singular regional field stencil")

    def solve(p):
        diff = (p[i] - p[j]) * 1.e4
        u, t = both(x*diff), both(y*diff)
        return np.column_stack(((c*u - b*t)/det, (a*t - b*u)/det))

    result = solve(v) if v.ndim == 1 else np.stack([solve(row) for row in v])
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite electric field")
    return result


def grid_stencil(grid, name):
    """Use triangle geometry only, retaining cells absent from the solve."""
    from compare_sentaurus_tdr_tdx import decode_grd_element_nodes

    triangles = []
    region = []
    selected = set(grid["region_elements"][name])
    for k, element in enumerate(grid["elements"]):
        if element[0] in (0, 1):
            continue
        if element[0] != 2:
            raise ValueError("Field reconstruction requires a planar Tri3 mesh")
        if k in selected:
            region.append(len(triangles))
        triangles.append(decode_grd_element_nodes(element, grid["edges"]))
    if len(region) != len(selected):
        raise ValueError("Expected a triangular material region")
    return grid["vertices"], triangles, region
