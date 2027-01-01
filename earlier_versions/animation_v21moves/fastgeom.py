"""geom.intersections in C (same formulas, same order of the output).  Import this module before anim_build2."""
import os, subprocess, tempfile, ctypes, hashlib
import numpy as np
import geom

SRC = r'''
int inter(const double *P, int N, int cap, int *I, double *T, int *J, double *U){
  int k=0;
  for(int i=0;i<N;i++){
    int i1=(i+1)%N; double ax=P[2*i],ay=P[2*i+1],bx=P[2*i1],by=P[2*i1+1];
    double lx=ax<bx?ax:bx,hx=ax<bx?bx:ax,ly=ay<by?ay:by,hy=ay<by?by:ay,d1x=bx-ax,d1y=by-ay;
    for(int j=i+2;j<N;j++){
      if(i==0&&j==N-1) continue;
      int j1=(j+1)%N; double cx=P[2*j],cy=P[2*j+1],ex=P[2*j1],ey=P[2*j1+1];
      if((cx<ex?cx:ex)>hx||(cx<ex?ex:cx)<lx||(cy<ey?cy:ey)>hy||(cy<ey?ey:cy)<ly) continue;
      double d2x=ex-cx,d2y=ey-cy,rx=cx-ax,ry=cy-ay,den=d1x*d2y-d1y*d2x;
      if(!(den>1e-14||den<-1e-14)) continue;
      double t=(rx*d2y-ry*d2x)/den,u=(rx*d1y-ry*d1x)/den;
      if(t>=0&&t<1&&u>=0&&u<1){ if(k>=cap) return -1; I[k]=i;T[k]=t;J[k]=j;U[k]=u;k++; }
    }
  }
  return k;
}'''
_so = os.path.join(tempfile.gettempdir(), 'fastgeom_%s.so' % hashlib.md5(SRC.encode()).hexdigest()[:10])
if not os.path.exists(_so):
    subprocess.run(['gcc', '-O3', '-march=native', '-ffp-contract=off', '-shared', '-fPIC', '-x', 'c', '-', '-o', _so + '.tmp'],
                   input=SRC.encode(), check=True)
    os.replace(_so + '.tmp', _so)
_f = ctypes.CDLL(_so).inter
slow = geom.intersections


def intersections(P):
    P = np.ascontiguousarray(P, dtype=np.float64); cap = 4096
    while True:
        I = np.empty(cap, np.int32); J = np.empty(cap, np.int32); T = np.empty(cap); U = np.empty(cap)
        k = _f(P.ctypes.data_as(ctypes.c_void_p), len(P), cap, *(a.ctypes.data_as(ctypes.c_void_p) for a in (I, T, J, U)))
        if k >= 0:
            return I[:k].astype(np.int64), T[:k].copy(), J[:k].astype(np.int64), U[:k].copy()
        cap *= 8


geom.intersections = intersections
