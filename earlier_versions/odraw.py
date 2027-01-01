"""Orthogonal (grid) drawings of labelled knot diagrams, with highlights.

Uses spherogram's OrthogonalLinkDiagram (the layout behind PLink).  The
drawing is checked against the diagram: every crossing's sign computed from
the picture must equal its sign in the diagram (no accidental mirror image).
"""
import numpy as np
import warnings
warnings.filterwarnings("ignore")
from record import link_from
from spherogram.links.orthogonal import OrthogonalLinkDiagram


def slot_rotation(n, adj, labels, L):
    by = {c.label: c for c in L.crossings}
    cand = {}
    for c in range(n):
        C = by[labels[c]]
        cand[c] = [r for r in (0, 2) if all(C.adjacent[(i + r) % 4][0].label == labels[adj[(c, i)][0]] for i in range(4))]
    changed = True
    while changed:
        changed = False
        for c in range(n):
            C = by[labels[c]]
            keep = []
            for r in cand[c]:
                ok = True
                for i in range(4):
                    d, j = adj[(c, i)]
                    D, jj = C.adjacent[(i + r) % 4]
                    if not any((j + rd) % 4 == jj for rd in cand[d]):
                        ok = False; break
                if ok:
                    keep.append(r)
            if len(keep) < len(cand[c]):
                cand[c] = keep; changed = True
    assert all(len(v) >= 1 for v in cand.values()), 'no consistent slot rotation'
    return {c: cand[c][0] for c in range(n)}, by


class Drawing:
    def __init__(self, n, adj, labels):
        self.n, self.adj, self.labels = n, adj, labels
        L = link_from(n, adj, labels)
        self.L = L
        self.rot, self.by = slot_rotation(n, adj, labels, L)
        O = OrthogonalLinkDiagram(L)
        pos, arrows, crossings = O.plink_data()
        self.pos = [np.array(p, float) for p in pos]
        self.arrows = arrows
        # crossing points and passes
        self.cpt = {}          # label -> point
        on_arrow = {k: [] for k in range(len(arrows))}
        for cr in crossings:
            u, o, _, lab = cr[0], cr[1], cr[2], cr[3]   # spherogram returns (under arrow, over arrow, virtual, label)
            p = self._inter(o, u)
            self.cpt[lab] = p
            on_arrow[o].append((p, lab, 'over'))
            on_arrow[u].append((p, lab, 'under'))
        # follow arrows to get the cyclic polyline and the order of passes
        nxt = {a: b for a, b in arrows}
        start = arrows[0][0]
        amap = {a: k for k, (a, b) in enumerate(arrows)}
        poly = []          # list of points
        passes = []        # (index in poly, label, kind)
        v = start
        while True:
            k = amap[v]
            a, b = arrows[k]
            pa, pb = self.pos[a], self.pos[b]
            poly.append(pa)
            for p, lab, kind in sorted(on_arrow[k], key=lambda t: np.linalg.norm(t[0] - pa)):
                passes.append((len(poly), lab, kind))
                poly.append(p)
            v = b
            if v == start:
                break
        self.poly = poly
        self.passes = passes
        self.pass_index = {(lab, kind): k for k, (_, lab, kind) in enumerate(passes)}
        self.check_signs()

    def _inter(self, a1, a2):
        (x1, y1), (x2, y2) = self.pos[self.arrows[a1][0]], self.pos[self.arrows[a1][1]]
        (x3, y3), (x4, y4) = self.pos[self.arrows[a2][0]], self.pos[self.arrows[a2][1]]
        if x1 == x2:
            return np.array([x1, y3])
        return np.array([x3, y1])

    def _dir_at(self, k):
        """direction of travel at pass k (unit vector, SVG coordinates)."""
        i = self.passes[k][0]
        p = self.poly[i]; q = self.poly[(i + 1) % len(self.poly)]
        j = 1
        while np.linalg.norm(q - p) < 1e-9:
            j += 1; q = self.poly[(i + j) % len(self.poly)]
        return (q - p) / np.linalg.norm(q - p)

    def check_signs(self):
        for C in self.L.crossings:
            o = self._dir_at(self.pass_index[(C.label, 'over')])
            u = self._dir_at(self.pass_index[(C.label, 'under')])
            o = np.array([o[0], -o[1]]); u = np.array([u[0], -u[1]])   # to y-up
            geo = 1 if o[0] * u[1] - o[1] * u[0] > 0 else -1
            assert geo == C.sign, 'drawing does not reproduce crossing signs'

    def piece(self, k):
        """polyline from pass k to pass k+1."""
        i0 = self.passes[k][0]
        i1 = self.passes[(k + 1) % len(self.passes)][0]
        m = len(self.poly)
        pts = [self.poly[i0]]
        i = i0
        while i != i1:
            i = (i + 1) % m
            pts.append(self.poly[i])
        return pts

    def dart_piece(self, d):
        c, i = d
        C = self.by[self.labels[c]]
        s = (i + self.rot[c]) % 4
        kind = 'over' if s % 2 == 1 else 'under'
        k = self.pass_index[(C.label, kind)]
        outgoing = any(b == s for a, b in C.directions)
        return k if outgoing else (k - 1) % len(self.passes)

    def strand_pieces(self, label, kind):
        k = self.pass_index[(label, kind)]
        return [(k - 1) % len(self.passes), k]

    def svg(self, size=360, hl_cross=(), new_cross=(), red_pieces=(), twist=None):
        pts = np.array(self.poly)
        lo, hi = pts.min(0), pts.max(0)
        pad = 18
        sc = (size - 2 * pad) / max(hi - lo)
        W = sc * (hi - lo)[0] + 2 * pad; H = sc * (hi - lo)[1] + 2 * pad
        T = lambda p: pad + sc * (p - lo)
        def pl(ps):
            return ' '.join(f'{T(p)[0]:.1f},{T(p)[1]:.1f}' for p in ps)
        out = [f'<svg viewBox="0 0 {W:.0f} {H:.0f}" xmlns="http://www.w3.org/2000/svg" class="kd">']
        allp = self.poly + [self.poly[0]]
        out.append(f'<polyline points="{pl(allp)}" fill="none" stroke="var(--ink)" stroke-width="2.4" stroke-linejoin="round"/>')
        for k in red_pieces:
            out.append(f'<polyline points="{pl(self.piece(k))}" fill="none" stroke="var(--hl-edge)" stroke-width="4" stroke-linejoin="round" stroke-linecap="round"/>')
        red = set(red_pieces)
        g = 0.55 * sc
        for lab, p in self.cpt.items():
            k = self.pass_index[(lab, 'over')]
            dvec = self._dir_at(k)
            q = T(p)
            a, b = q - dvec * g * 1.2, q + dvec * g * 1.2
            col = 'var(--hl-edge)' if (k in red or (k - 1) % len(self.passes) in red) else 'var(--ink)'
            w = 4 if col != 'var(--ink)' else 2.4
            out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="var(--paper)" stroke-width="{w + 6}"/>')
            out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="{col}" stroke-width="{w}" stroke-linecap="round"/>')
        if twist:
            k1, k2, s = twist
            def mid(ps):
                L = [np.linalg.norm(ps[t + 1] - ps[t]) for t in range(len(ps) - 1)]
                h = sum(L) / 2
                for t, l in enumerate(L):
                    if h <= l:
                        return ps[t] + (ps[t + 1] - ps[t]) * (h / l if l else 0)
                    h -= l
                return ps[-1]
            a, b = T(mid(self.piece(k1))), T(mid(self.piece(k2)))
            out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="var(--hl-edge)" stroke-width="1.8" stroke-dasharray="5 4"/>')
            m = (a + b) / 2
            out.append(f'<text x="{m[0] + 5:.1f}" y="{m[1] - 5:.1f}" class="tw">{"+4" if s > 0 else "−4"}</text>')
        for lab, p in self.cpt.items():
            q = T(p)
            if lab in hl_cross:
                out.append(f'<circle cx="{q[0]:.1f}" cy="{q[1]:.1f}" r="8.5" fill="none" stroke="var(--hl-cross)" stroke-width="2.6"/>')
            if lab in new_cross:
                out.append(f'<circle cx="{q[0]:.1f}" cy="{q[1]:.1f}" r="8.5" fill="none" stroke="var(--new-cross)" stroke-width="2.6" stroke-dasharray="3 2"/>')
            out.append(f'<text x="{q[0] + 5:.1f}" y="{q[1] - 5:.1f}" class="lb">{lab}</text>')
        out.append('</svg>')
        return '\n'.join(out)
