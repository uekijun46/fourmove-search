"""Structure check for the certificates: every chain of certificates ends at the unknot (or at the Hopf link).

usage: python3 check_tables.py [--max C]

1. For c = 3, ..., MAX (default: the largest c with a folder results/<c>/) and every knot K of SnapPy's table
   HTLinkExteriors with c crossings, it checks that results/<c>/<K>.json exists, starts at K, and ends at the unknot
   or at a table knot with fewer than c crossings.  Then, by induction on c, the certificates show that every prime
   knot of at most MAX crossings is 4-move trivial, without the result of Dabkowski-Jablan-Khan-Sahi.  (A knot and
   its mirror image are 4-move trivial together, so the table, which lists one knot of each mirror pair, suffices.)
   The end knot is given by its Hoste-Thistlethwaite name K<c>..., or by a Rolfsen name (4_1, ..., 10_165).  A Rolfsen
   name is connected to the table by Reidemeister moves: the diagram spherogram.Link(name) is changed into the table
   diagram of a Hoste-Thistlethwaite knot or into its mirror image (spherogram's simplification, or Regina's
   rewriting, which does not distinguish mirror images).  The knots found are written to results/tables/rolfsen_ht.json.
2. For every other certificate under results/, it checks that the end is the unknot, the Hopf link, or a knot of
   the table of part 1.
This program checks only this structure; the certificates themselves are checked by check.py.
"""
import glob, json, os, re, sys, warnings
warnings.filterwarnings('ignore')
from collections import Counter
import snappy, spherogram
from fm import link_to_diag
from certlib import reidemeister_match, reidemeister_meet, regina_rewrite, mirror

HERE = os.path.dirname(os.path.abspath(__file__))
HT = re.compile(r'^K(\d+)[an]\d+$')
RO = re.compile(r'^(\d+)_\d+$')
if sys.argv[1:2] == ['--max']:
    mx = int(sys.argv[2])
else:
    mx = max(int(d) for d in os.listdir(os.path.join(HERE, 'results')) if d.isdigit())
table = {c: [M.name() for M in snappy.HTLinkExteriors(knots_vs_links='knots', crossings=c)] for c in range(3, mx + 1)}
names = {nm for c in table for nm in table[c]}
bridge = {}


def strong_same(A, B):
    """Method name if A and B are related by Reidemeister moves (Regina: up to mirror image), else None."""
    if reidemeister_match(A, B, tries=60) or reidemeister_match(B, A, tries=60) or reidemeister_meet(A, B, tries=60):
        return 'Reidemeister'
    if regina_rewrite(A, B) is not None:
        return 'Regina'
    return None


def rolfsen_to_ht(r):
    if r not in bridge:
        bridge[r] = None
        L = spherogram.Link(r)
        A = link_to_diag(L)
        try:
            ids = [x.name() for x in L.exterior().identify()]      # only a suggestion; the decision is below
        except Exception:
            ids = []
        for x in ids:
            if x in names:
                B = link_to_diag(spherogram.Link(x))
                for mir, T in ((False, B), (True, mirror(*B))):
                    how = strong_same(A, T)
                    if how:
                        bridge[r] = dict(ht=x, mirror=mir and how == 'Reidemeister', method=how)
                        break
            if bridge[r]:
                break
    return bridge[r]


def end_crossings(end):
    """Number of crossings of the end knot (0 for the unknot) if it is the unknot or a knot of the table, else None.
    A Rolfsen name counts only if its diagram is connected to the table by Reidemeister moves."""
    if end == 'unknot':
        return 0
    nm = end.get('known', '') if isinstance(end, dict) else ''
    h, r = HT.match(nm), RO.match(nm)
    if h and nm in names:
        return int(h.group(1))
    if r and int(r.group(1)) <= mx and rolfsen_to_ht(nm):
        return int(r.group(1))
    return None


# ---- part 1: the tables
bad = 0
total = 0
for c in range(3, mx + 1):
    ends, moves = Counter(), Counter()
    for nm in table[c]:
        total += 1
        p = os.path.join(HERE, 'results', str(c), nm + '.json')
        if not os.path.exists(p):
            print(f'missing: {p}'); bad += 1; continue
        C = json.load(open(p))
        if C.get('format') != 'fourmove-cert/2' or C['start'] != {'name': nm} or C['components'] != 1:
            print(f'{nm}: wrong format or start'); bad += 1; continue
        e = end_crossings(C['end'])
        if e is None or e >= c:
            print(f"{nm}: end {C['end']} is not a table knot of fewer crossings"); bad += 1; continue
        ends[e] += 1
        moves[len(C['steps'])] += 1
    print(f'{c:2d} crossings: {len(table[c]):5d} knots; number of 4-moves {dict(sorted(moves.items()))}; '
          f'crossings of the end knot {dict(sorted(ends.items()))}')
print(f'{total} knots, {bad} problems')

# ---- part 2: the ends of all other certificates
kinds = Counter()
bad2 = 0
own = {os.path.join(HERE, 'results', str(c)) for c in range(3, mx + 1)}
for p in sorted(glob.glob(os.path.join(HERE, 'results', '**', '*.json'), recursive=True)):
    if os.path.dirname(p) in own:
        continue
    try:
        C = json.load(open(p))
    except Exception:
        continue
    if not isinstance(C, dict) or C.get('format') != 'fourmove-cert/2':
        continue
    end = C['end']
    if end in ('unknot', 'hopf', 'unlink'):
        kinds[end] += 1
        continue
    e = end_crossings(end)
    if e is not None:
        kinds[f'knot with {e} crossings'] += 1
    else:
        print(f'{os.path.relpath(p, HERE)}: end {end} has no certificate'); bad2 += 1
if bridge:
    json.dump(bridge, open(os.path.join(HERE, 'results', 'tables', 'rolfsen_ht.json'), 'w'), indent=0, sort_keys=True)
    m = Counter(v['method'] if v else 'not found' for v in bridge.values())
    print(f'Rolfsen names used as ends: {len(bridge)}; connected to the table by {dict(m)}')
print(f'other certificates: ends {dict(sorted(kinds.items()))}; {bad2} problems')
sys.exit(1 if bad or bad2 else 0)
