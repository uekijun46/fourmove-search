"""the last move (R1): the caption says what the picture shows, namely that the arc moves in front of the diagram"""
import pickle, sys
f = f'{sys.argv[1]}/part_17.pkl'; p = pickle.load(open(f, 'rb')); c = 0
NEW = ('The red arc is over at its only crossing. It moves in front of the diagram, and this crossing disappears.', '赤い弧は，ただ 1 つの交点で上を通る．図式の手前を通して動かすと，この交点が消える')
for r in p:
    if r['meta'][1][0].startswith('The red loop has one crossing'):
        m = list(r['meta']); m[1] = NEW; r['meta'] = tuple(m); c += 1
pickle.dump(p, open(f, 'wb')); print('frames changed:', c)
