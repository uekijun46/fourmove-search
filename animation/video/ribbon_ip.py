"""The 4-move on a twist region where it lies: the crossings stay where they are, the two strands are cut behind the last crossing, this end
makes two full turns, and the strands are joined again."""
import math, numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree
import ribbon as R
from ribbon import interp
SP = R.SP


def prepare(P, z, B, tw, flip=None):
    """the ribbon of the twist region (P at its natural scale); flip: cut at the other end of the region"""
    g = R.region(P, z, B, tw); ell, li = g['ell'], g['li']; L = ell[-1]; k = g['k']
    gp = np.r_[2 * li[0], np.diff(li), 2 * (L - li[-1])]; g['hw'] = [0.98 * min(gp[i] / 2, gp[i + 1] / 2) if 0 < i < k - 1 else 0.98 * min(gp[i + (i == 0)] / 2, (li[0] if i == 0 else L - li[-1]), 2.4 * SP) for i in range(k)]
    g['a'], g['b'] = li[0] - g['hw'][0], li[-1] + g['hw'][-1]; return g


def make(g, t1, spin, end=1):
    """t1 from 0 to 1: the two strands become the edges of a smooth ribbon (nearly the same picture).  spin from 0 to 1: the two full turns.
    end = 1: cut behind the last crossing, end = 0: before the first one"""
    k, ell = g['k'], g['ell']; L = ell[-1]; li, hw = g['li'], g['hw']; s = np.unique(np.r_[np.linspace(0, L, max(80, int(L / (0.12 * SP)))), g['a'], g['b']]); s = s[np.abs(s[:, None] - li[None]).min(1) > 1e-9]
    pr = sum(np.clip((s - x + w) / (2 * w), 0, 1) for x, w in zip(li, hw)); pr = gaussian_filter1d(pr, 0.35 * SP / (s[1] - s[0]), mode='nearest'); pr = (pr - pr[0]) / (pr[-1] - pr[0]) * k
    c = math.pi * (k - 4 * spin) / k; ph = pr * c if end else k * math.pi - (k - pr) * c           # the angle: 0 at the first end, k pi at the last one; the free end turns
    M, H = interp(s, ell, g['M1']), interp(s, ell, g['H1']); off = np.cos(ph)[:, None] * H; PA, PB = M + off, M - off
    if t1 < 1:
        PA, PB = (1 - t1) * interp(s, ell, g['A']) + t1 * PA, (1 - t1) * interp(s, ell, g['B']) + t1 * PB
    zz = 0.95 * g['eta'] * np.sin(ph); zA, zB = zz.copy(), -zz; sg = np.cos(k * math.pi); cutting = 0 < spin < 1
    ib = int(np.searchsorted(s, g['b'] - 1e-12)) if end else int(np.searchsorted(s, g['a'] - 1e-12)); fin = (sg if end else 1.0) * H[ib]; gap = cutting and np.linalg.norm(off[ib] - fin) > 0.12 * np.linalg.norm(fin)
    if cutting:                                                    # behind the cut nothing turns
        e = np.arange(len(s)) > ib if end else np.arange(len(s)) < ib; f = sg if end else 1.0; PA[e], PB[e] = M[e] + f * H[e], M[e] - f * H[e]; zA[e] = zB[e] = 0.0
    out, zs, hl, cut, second = [], [], [], [], []
    def strand(Q, zq, fwd, s_):
        c2 = np.zeros(len(Q), bool)
        if gap:
            x = (M[ib] + s_ * fin)[None]; j = ib + 1 if end else ib; Q = np.vstack([Q[:j], x, Q[j:]]); zq = np.r_[zq[:j], 0, zq[j:]]; c2 = np.zeros(len(Q), bool); c2[ib] = True
        if not fwd:
            Q, zq, c2 = Q[::-1], zq[::-1], np.r_[c2[:-1][::-1], False]
        out.append(Q[:-1]); zs.append(zq[:-1]); hl.append(np.ones(len(Q) - 1, bool)); cut.append(c2[:-1]); second.append(np.full(len(Q) - 1, s_ < 0))
    def rest(r):
        Q, zq = r; zq = np.r_[0, zq, 0] if len(zq) == len(Q) - 2 else np.zeros(len(Q))
        out.append(Q[:-1]); zs.append(zq[:-1]); hl.append(np.zeros(len(Q) - 1, bool)); cut.append(np.zeros(len(Q) - 1, bool)); second.append(np.zeros(len(Q) - 1, bool))
    strand(PA, zA, g['fa'], 1.0); rest(g['r1'] if g['fa'] else g['r2']); strand(PB, zB, g['fb'], -1.0); rest(g['r2'] if g['fa'] else g['r1']); g['second'] = np.concatenate(second)
    return np.vstack(out), np.concatenate(zs), np.concatenate(hl), np.concatenate(cut)


def outline(g, more=1.0):
    """the disk of the 4-move: a neighborhood of the ribbon between the two ends of the twist region; returns the boundary and how far it stays from other strands"""
    from skimage.measure import find_contours
    s = np.linspace(g['a'], g['b'], 90); M, H = interp(s, g['ell'], g['M1']), interp(s, g['ell'], g['H1']); h = np.linalg.norm(H, axis=1); rest = np.vstack([g['r1'][0], g['r2'][0]])
    far = np.minimum(np.abs(cKDTree(rest).query(M)[0]), 9e9); r = np.minimum(h + more * SP, np.maximum(0.8 * far, h + 0.25 * SP)); r = gaussian_filter1d(r, 5, mode='nearest')
    st = 0.12 * SP; lo, hi = (M - r[:, None]).min(0) - 4 * st, (M + r[:, None]).max(0) + 4 * st; n = np.ceil((hi - lo) / st).astype(int) + 1; G = np.stack(np.meshgrid(np.arange(n[0]), np.arange(n[1]), indexing='ij'), -1) * st + lo
    f = (np.linalg.norm(G[:, :, None] - M[None, None], axis=3) - r).min(2); c = max(find_contours(gaussian_filter1d(gaussian_filter1d(f, 2, axis=0), 2, axis=1), 0.0), key=len) * st + lo
    return c, float((cKDTree(M).query(rest)[0]).min() / SP)
