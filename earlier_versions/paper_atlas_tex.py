"""LaTeX code of the atlas figure (5 columns), printed to stdout."""
import json
rows = json.load(open('move_types.json'))
names = {21: 'K13n3484', 22: 'K12n714', 23: 'K11n8', 24: '$10_{136}$', 25: '$9_{44}$', 26: '$8_{20}$', 27: '$T(2,5)$'}
out = []
for r in range(6):
    cells = []
    for c in range(5):
        k = 5 * r + c
        if k >= 27:
            cells.append('\\makebox[0.185\\textwidth]{}'); continue
        i, n, s, typ = rows[k][:4]
        nm = (', ' + names[i]) if i in names else ''
        mv = ('anti' if typ == 'a' else 'par') + ', $' + ('+' if s > 0 else '-') + '$'
        cells.append('\\atlascell{%d}{%d}{%s}{%s}' % (i, n, nm, mv))
    out.append('\\hfill'.join(cells) + '%')
print('\n\\par\\medskip\n'.join(out))
