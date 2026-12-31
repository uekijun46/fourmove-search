import sys; sys.path.insert(0,'/tmp/tight'); sys.argv=['x','wv2.6']; import os; os.environ['REP']='2.6'
import anim_tight as T; T.G[0]=float(os.environ['GG']); T.M.main()
