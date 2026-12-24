"""YIN fundamental frequency estimator.

NumPy port of de Cheveigne's yin.m / yink.m (version 28 July 2003) with the
same default parameters as used by ASSL (hop = 20 samples, thresh = 0.1,
relflag = 1, wsize = sr/minf0, lpf = sr/4). Only the period estimate (f0)
is computed; aperiodicity/power outputs are not needed by ASSL.
"""

import numpy as np


def _rsmooth(x, smooth):
    """Running mean of length ``smooth`` (rsmooth with one pass, no clip)."""
    if smooth <= 1:
        return x.copy()
    c = np.concatenate([[0.0], np.cumsum(np.concatenate([x, np.zeros(smooth - 1)]))])
    return (c[smooth:] - c[:-smooth])[:len(x) + smooth - 1] / smooth


def _minparabolic(dd):
    """Parabolic interpolation near local minima, column-wise (lag x time)."""
    m = dd.shape[0]
    mins = dd.copy()
    ind = np.zeros_like(dd)
    x1 = dd[:-2]
    x2 = dd[1:-1]
    x3 = dd[2:]
    loc = (x2 <= x1) & (x2 <= x3)
    a = (x1 + x3 - 2 * x2) / 2
    b = (x3 - x1) / 2
    ok = loc & (a != 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        ii = np.where(ok, -b / (2 * a), 0.0)
        mm = np.where(ok, x2 - (b * b) / (4 * a), x2)
    ind[1:m - 1] = ii
    mins[1:m - 1] = mm
    return mins, ind


def _cumnorm(dd):
    """Cumulative-mean-normalize along lag axis (axis 0). In place."""
    z = np.maximum(dd[1:], 0)
    s = np.cumsum(z, axis=0)
    j = np.arange(1, dd.shape[0])[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        dd[1:] = np.where(s > 0, z / (s / j), 1.0)
    dd[0] = 1.0
    return dd


def _dftoperiod(d, lo, hi, thresh, relative):
    """Port of dftoperiod(2).c for one column."""
    seg = d[lo:hi]
    if relative:
        thresh = thresh + seg.min()
    p = lo
    mn = d[lo]
    maxj = hi
    j = lo
    while j < maxj:
        z = d[j]
        if z < thresh and z <= mn:
            maxj = min(int(j * 1.5), hi)
        if z < mn:
            mn = z
            p = j
        j += 1
    return p


def yin(x, sr, minf0=30.0, maxf0=None, thresh=0.1, hop=20, wsize=None, lpf=None, relflag=True):
    """Return dict with 'f0' (octaves re 440 Hz, NaN where undefined)."""
    x = np.asarray(x, dtype=float).ravel()
    if maxf0 is None:
        maxf0 = np.floor(sr / 4)
    if wsize is None:
        wsize = int(np.ceil(sr / minf0))
    if lpf is None:
        lpf = sr / 4
    nsamples = len(x)
    totalhops = int(round(nsamples / hop))
    prd_all = np.full(totalhops, np.nan)

    smooth = int(np.ceil(sr / lpf))
    xs = _rsmooth(x, smooth)
    xs = xs[smooth - 1:len(xs) - smooth + 1]
    m = len(xs)
    maxlag = int(np.ceil(sr / minf0))
    minlag = int(np.floor(sr / maxf0))
    mxlg = maxlag + 2
    hops = int(np.floor((m - mxlg - wsize) / hop))
    if hops < 1:
        return {'f0': np.log2(sr / prd_all) - np.log2(440), 'sr': sr, 'hop': hop}

    # Difference function with symmetric lags (shift == 0)
    mround = lambda v: np.floor(np.asarray(v, dtype=float) + 0.5).astype(int)  # MATLAB round
    lags1 = mround(mxlg / 2) + mround(np.arange(mxlg) / 2)
    lags2 = mround(mxlg / 2) - mround(np.arange(1, mxlg + 1) / 2)
    nblocks = int(np.floor((m - mxlg - hop) / hop))
    sumwin = int(round(wsize / hop))
    dd = np.zeros((nblocks, mxlg))
    for j in range(mxlg):
        a = xs[lags1[j]:lags1[j] + nblocks * hop]
        b = xs[lags2[j]:lags2[j] + nblocks * hop]
        L = min(len(a), len(b))
        e = np.zeros(nblocks * hop)
        e[:L] = (a[:L] - b[:L]) ** 2
        dd[:, j] = e.reshape(nblocks, hop).sum(axis=1)
    # running sum over sumwin blocks (rsum_inplace)
    c = np.concatenate([np.zeros((1, mxlg)), np.cumsum(dd, axis=0)])
    rs = np.zeros_like(dd)
    end = np.minimum(np.arange(nblocks) + sumwin, nblocks)
    rs[:] = c[end] - c[np.arange(nblocks)]
    dd = rs.T                                   # lag x time
    dd, ddx = _minparabolic(dd)
    dd = _cumnorm(dd)

    prd = np.zeros(hops, dtype=int)
    ap0 = np.zeros(hops)
    for j in range(hops):
        pd = _dftoperiod(dd[:, j], minlag, maxlag, thresh, relflag)
        ap0[j] = dd[pd, j]          # MATLAB d(pd+1), 1-based
        prd[j] = pd
    # best local estimate (mininrange.c)
    rng = 2 * int(round(maxlag / hop))
    if hops > 1:
        idx = np.empty(hops, dtype=int)
        for k in range(hops):
            left = k - rng // 2
            right = left + rng
            left = max(left, 0)
            right = min(right, hops)
            best, mn = k, ap0[k]
            for h in range(left, right):
                if ap0[h] < mn:
                    mn, best = ap0[h], h
            idx[k] = best
        prd = prd[idx]
    out = np.zeros(hops)
    for j in range(hops):
        pd = prd[j]
        lo = max(minlag, int(np.floor(pd * 0.6)))
        hi = min(maxlag, int(np.ceil(pd * 1.8)))
        pd = _dftoperiod(dd[:, j], lo, hi, 0, False)
        out[j] = pd + ddx[pd, j] + 1   # MATLAB pd + dx(pd+1) + 1
    idx2 = int(round(wsize / 2 / hop))
    n = min(hops, totalhops - idx2)
    prd_all[idx2:idx2 + n] = out[:n]
    with np.errstate(divide='ignore', invalid='ignore'):
        f0 = np.log2(sr / prd_all) - np.log2(440)
    return {'f0': f0, 'sr': sr, 'hop': hop}
