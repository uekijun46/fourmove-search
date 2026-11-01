"""render only the 4-move of one step, with a given tip mode. usage: scene.py step mode out.mp4"""
import sys, glob, pickle
import anim_build2 as A
si, mode, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
A.TIP_MODE = mode
if si == 1:
    P, z = A.geom_from(A.steps[0]['frames'][0][0])
    st, (P, z) = A.relax2(P, z, steps=80, sp=A.SP)
else:
    fn = glob.glob(f'v11_seg_*_state{si-1}.pkl')[0]
    P, z = pickle.load(open(fn, 'rb'))
fr = A.steps[si-1]['frames']; B, _, move = fr[0]; Dp = fr[1][0]
A.LOGF = open(out + '.log', 'w')
mv = A.Movie(out)
mv.title = f'第 {si} 手　4-move'; mv.sub = '赤い2本の弧を近づけ，点線の円の中で切って2回転ひねり（半ひねり4回），つなぎ直す'
mv.badge = ('4-move', A.R.RED); mv.right = f'{si} / 27'
A.do_fourmove2(mv, P, z, B, move, Dp, f'{si}.0')
mv.close()
print('frames', mv.count)
