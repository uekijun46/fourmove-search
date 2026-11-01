import pickle, json, re
import warnings; warnings.filterwarnings("ignore")
from odraw import Drawing
from fm import diag_to_link
steps = pickle.load(open('chain_frames.pkl', 'rb'))

# verification results per step (from verify_frames runs)
ver = {}
for line in open('verify_frames.log'):
    m = re.match(r'step\s+(\d+): 4-move ok; elementary moves: (\[.*\])', line)
    if m: ver[int(m.group(1))] = eval(m.group(2))
ver[27] = ['HFK', 'HFK', 'HFK', 'both unknot (pi1=Z)', 'unknot']
VJP = {'iso+': '外部空間が向きを保って等長', 'HFK': 'knot Floer homology が一致',
       'both unknot (pi1=Z)': '両側とも π₁ = ℤ（自明な結び目）', 'unknot': '結果の π₁ = ℤ（自明な結び目）'}

def ident(n, adj):
    if n == 0: return '自明な結び目'
    try:
        ids = [str(x) for x in diag_to_link(n, adj).exterior().identify()]
    except Exception:
        ids = []
    names = [x.replace('(0,0)', '') for x in ids if re.match(r'^(K\d+[an]\d+|\d+_\d+)\(0,0\)$', x)]
    pref = [x for x in names if re.match(r'^\d+_\d+$', x)] or names
    return pref[0] if pref else None

def caption(kind, hl):
    L = '，'.join(str(x) for x in hl)
    return {
        'R1': f'R1：交点 {L} のねじれをほどく',
        'R2': f'R2：交点 {L} がつくる二角形を外す',
        'R3': f'R3：交点 {L} の三角形を越えて弧をすべらせる',
        'PU-over': f'上を通る赤い弧（交点 {L}）を持ち上げ，図式全体の上を通る別の道に置き直す',
        'PU-under': f'下を通る赤い弧（交点 {L}）を抜き取り，図式全体の下を通る別の道に置き直す',
        'inv-R2': 'R2 の逆：弧を重ねて二角形をつくる（次のコマの青い交点）',
        'inv-R1': 'R1 の逆：ねじれを一つ加える（次のコマの青い交点）',
    }[kind]

out = []
first_name = None
for si, st in enumerate(steps):
    fr = st['frames']
    cards = []
    prev_labels = None
    vlist = ver[si + 1]
    for j, (sn, kind, hl) in enumerate(fr):
        n, adj, labels = sn
        D = Drawing(n, adj, labels)
        new = set(labels) - set(prev_labels) if prev_labels is not None else set()
        if kind == '4move':
            d1, d2, s = hl
            k1, k2 = D.dart_piece(d1), D.dart_piece(d2)
            svg = D.svg(red_pieces=[k1, k2], twist=(k1, k2, s))
            cap = f'4-move：赤い2本の弧のあいだに，同じ向きの半ひねりを4回（{"+4" if s > 0 else "−4"}）挿入する'
            check = '次のコマは，この図式に半ひねり4回を挿入したもの（交点 ' + '，'.join(str(x) for x in range(n + 1, n + 5)) + ' が新しい交点）'
        else:
            red = []
            if kind.startswith('PU'):
                kd = 'over' if kind == 'PU-over' else 'under'
                for l in hl:
                    red += D.strand_pieces(l, kd)
            svg = D.svg(hl_cross=set(hl) if kind in ('R1', 'R2', 'R3') else set(), new_cross=new, red_pieces=sorted(set(red)))
            cap = caption(kind, hl)
            check = VJP[vlist[j - 1]]
        cards.append(dict(svg=svg, cap=cap, check=check, kind=kind, n=n))
        prev_labels = labels
    en, eadj, elab = st['end']
    if en:
        E = Drawing(en, eadj, elab)
        esvg = E.svg(new_cross=set(elab) - set(prev_labels))
    else:
        esvg = None
    name0 = ident(fr[0][0][0], fr[0][0][1])
    namee = ident(en, eadj)
    out.append(dict(step=si + 1, start_n=fr[0][0][0], mid_n=fr[1][0][0] if len(fr) > 1 else en, end_n=en,
                    start_name=name0, end_name=namee, cards=cards, end_svg=esvg,
                    moves=[f[1] for f in fr[1:]]))
    print(si + 1, name0, '->', namee, len(cards), flush=True)
json.dump(out, open('figs.json', 'w'), ensure_ascii=False)
print('bytes', len(json.dumps(out, ensure_ascii=False)))
