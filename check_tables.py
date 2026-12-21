"""Structure check for the certificates: every chain of certificates ends at the unknot (or at the Hopf link).

usage: python3 check_tables.py [--max 12]

1. For c = 3, ..., MAX (default 12) and every knot K of SnapPy's table HTLinkExteriors with c crossings, it checks
   that results/<c>/<K>.json exists, starts at K, and ends at the unknot or at a table knot (Hoste-Thistlethwaite
   name) with fewer than c crossings.  Then, by induction on c, the certificates show that every prime knot of at
   most MAX crossings is 4-move trivial, without the result of Dabkowski-Jablan-Khan-Sahi.  (A knot and its mirror
   image are 4-move trivial together, so the table, which lists one knot of each mirror pair, suffices.)
2. For every other certificate under results/, it checks that the end is the unknot, the Hopf link, or a knot with a
   certificate: a Hoste-Thistlethwaite name K<c>... with a file results/<c>/<name>.json, or a Rolfsen name (4_1, ...,
   10_165).  A Rolfsen name is connected to the table of part 1 by Reidemeister moves: the diagram
   spherogram.Link(name) is changed into the table diagram of a Hoste-Thistlethwaite knot or into its mirror image
   (spherogram's simplification, or Regina's rewriting, which does not distinguish mirror images).  The knots found
   are written to results/rolfsen_ht.json.
This program checks only this structure; the certificates themselves are checked by check.py.
"""
import json, os, re, sys, warnings
warnings.filterwarnings('ignore')
from collections import Counter
import snappy

mx = int(sys.argv[2]) if sys.argv[1:2] == ['--max'] else 12
HERE = os.path.dirname(os.path.abspath(__file__))
HT = re.compile(r'^K(\d+)[an]\d+$')
table = {c: [M.name() for M in snappy.HTLinkExteriors(knots_vs_links='knots', crossings=c)] for c in range(3, mx + 1)}
names = {nm for c in table for nm in table[c]}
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
        end = C['end']
        if C.get('format') != 'fourmove-cert/2' or C['start'] != {'name': nm} or C['components'] != 1:
            print(f'{nm}: wrong format or start'); bad += 1; continue
        if end == 'unknot':
            ends[0] += 1
        else:
            h = HT.match(end.get('known', '')) if isinstance(end, dict) else None
            if not h or int(h.group(1)) >= c or end['known'] not in names:
                print(f'{nm}: end {end} is not a table knot of fewer crossings'); bad += 1; continue
            ends[int(h.group(1))] += 1
        moves[len(C['steps'])] += 1
    print(f'{c:2d} crossings: {len(table[c]):4d} knots; number of 4-moves {dict(sorted(moves.items()))}; '
          f'crossings of the end knot {dict(sorted(ends.items()))}')
print(f'{total} knots, {bad} problems')

# ---- part 2: the ends of all other certificates
import glob
import spherogram
from fm import link_to_diag, diag_to_link
from certlib import reidemeister_match, reidemeister_meet, regina_rewrite, mirror

RO = re.compile(r'^(\d+)_\d+$')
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
    nm = end.get('known', '') if isinstance(end, dict) else ''
    h, r = HT.match(nm), RO.match(nm)
    if h and os.path.exists(os.path.join(HERE, 'results', h.group(1), nm + '.json')):
        kinds[f'knot with {h.group(1)} crossings'] += 1
    elif r and int(r.group(1)) <= mx and rolfsen_to_ht(nm):
        kinds['Rolfsen name'] += 1
    else:
        print(f'{os.path.relpath(p, HERE)}: end {end} has no certificate'); bad2 += 1
if bridge:
    json.dump(bridge, open(os.path.join(HERE, 'results', 'rolfsen_ht.json'), 'w'), indent=0, sort_keys=True)
    m = Counter(v['method'] if v else 'not found' for v in bridge.values())
    print(f'Rolfsen names used as ends: {len(bridge)}; connected to the table by {dict(m)}')
print(f'other certificates: ends {dict(sorted(kinds.items()))}; {bad2} problems')
sys.exit(1 if bad or bad2 else 0)
