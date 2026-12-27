"""mkx.py NAME ID...: state te_NAME.npz whose open boxes are the given leaves of te_a76 (the checkers could not confirm them); treee.py then splits them. ids from 1e9 (NAME x76), 2e9 ..."""
import sys,glob,numpy as np
from treee import *
nm,base,ids=sys.argv[1],float(sys.argv[2]),set(map(int,sys.argv[3:]));R={}
for f in sorted(glob.glob('te_a76/*.npz')+glob.glob('te_x76/*.npz')):
    z=np.load(f)
    if 'leaf_id' in z.files:
        for i,n in enumerate(z['leaf_id'].tolist()):
            if n in ids: R[n]=[z['leaf_'+k][i] for k in ('l','u','B','ct')]
assert len(R)==len(ids);n=np.array(sorted(R));l,u,B,ct=[np.array([R[i][k] for i in n]) for k in range(4)];S=Full(.38076,8);g=S.ev(l,u,B,ct,False);print('mu-T',g['mu']-.38076)
np.savez(f'te_{nm}.npz',l=l,u=u,B=B,gap=g['gap'],U=g['U'],dep=np.zeros(len(n),int),th=np.full((S.k,2),.01),ids=n,ct=g['ct'],T=.38076,stage=2,rnd=0,cuts=0,leaves=0,splits=1,re=0,used=0.,done=0.,solves=0,s160=0,rej=0,nid=np.int64(base),part=0)
