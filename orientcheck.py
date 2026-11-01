import sys, pickle
from fm import *
def orient_ok(M, N):
    try:
        isos = M.is_isometric_to(N, return_isometries=True)
    except Exception as e:
        return 'error %s' % e
    if not isos:
        return 'NOT isometric'
    dets = set()
    for iso in isos:
        for A in iso.cusp_maps():
            dets.add(int(round(A[0,0]*A[1,1]-A[0,1]*A[1,0])))
    return 'orientation-preserving' if 1 in dets else 'ONLY orientation-reversing'
if __name__ == '__main__':
  tag, start, chain, final, hit = pickle.load(open(sys.argv[1], 'rb'))
  bad = 0
  for i, (D, mv) in enumerate(chain):
      m, a = insert_twist(*D, mv[0], mv[1], mv[2], 4)
      nxt = chain[i + 1][0] if i + 1 < len(chain) else final
      r = orient_ok(diag_to_link(m, a).exterior(), diag_to_link(*nxt).exterior())
      if r != 'orientation-preserving': bad += 1
      print(f'step {i+1}: {r}')
  print('problem steps:', bad)
