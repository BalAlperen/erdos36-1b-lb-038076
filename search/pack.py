"""pack.py out.dir in.dir [in.dir ...]: merge runs, keep only the records the tree walk reaches and only the fields the checkers use"""
import numpy as np,sys,glob,os;sys.path.insert(0,"pub")
from ver1t import root
out,ins=sys.argv[1],sys.argv[2:];E={};SRC={}
for d in ins:      # a node that was closed or split by an earlier directory keeps that record (te_d75 before te_c75)
    for f in sorted(glob.glob(d+'/*.npz')):
        z=np.load(f)
        for k,q in (('imp',('id','ct','y','B1')),('leaf',('id','ct','y','val','l','u','B')),('spl',('id','j','cut','a','b'))):
            if k+'_id' in z.files:
                c={x:z[k+'_'+x] for x in q}
                for i,n in enumerate(c['id'].tolist()):
                    if k!='imp' and SRC.setdefault(n,d)!=d: continue
                    E.setdefault(n,{'imp':[],'leaf':[],'spl':[]})[k].append({x:c[x][i] for x in q})
# relax.txt: nodes for which, and for everything below them, the recorded bounds B1 are written larger by the given relative amount (a weaker claim; everything below is checked with it), because
# their exact values are at the limit of what a checker with rounding bounds can certify
RELAX={int(q.split()[0]):float(q.split()[1]) for q in open('relax.txt')} if os.path.exists('relax.txt') else {}
# drop.txt: 'node k' = the k-th improvement of the node (from 0) is left out, because it gains almost nothing and a checker cannot confirm it
DROP={tuple(map(int,q.split())) for q in open('drop.txt')} if os.path.exists('drop.txt') else set()
l0,u0,B0=root();st=[(0,l0,u0,B0,B0,0.)];O=[];op=[];nb=0
while st:      # B: bounds as in the search, Br: bounds as written
    n,l,u,B,Br,rx=st.pop();rx=max(rx,RELAX.get(n,0.));e=E.get(n)
    if e is None or len(e['leaf'])+len(e['spl'])!=1: op.append(n)
    if e is None: continue
    for q,r in enumerate(e['imp']):
        B=np.minimum(B,r['B1'])
        if (n,q) in DROP: continue
        r['B1']=r['B1']*(1+max(rx,1e-12))      # 1e-12: components without improvement must not lie one rounding below the checker's root values
        O.append(('imp',r));Br=np.minimum(Br,r['B1'])
    for r in e['leaf']:
        a,b,c=[r.pop(x) for x in ('l','u','B')];O.append(('leaf',r))
        if max(np.abs(a-l).max(),np.abs(b-u).max(),(c-B).max())>1e-12:      # multipliers were made for a larger box: that box must be checked
            assert (a<=l+1e-12).all() and (b>=u-1e-12).all() and (c>=B-1e-12).all();nb+=1;O.append(('big',dict(id=r['id'],l=np.minimum(a,l),u=np.maximum(b,u),B=np.maximum(c,Br))))
    for r in e['spl']: O.append(('spl',r));j,x=int(r['j']),float(r['cut']);b,a=u.copy(),l.copy();b[j]=x;a[j]=x;st+=[(int(r['b']),a,u,B,Br,rx),(int(r['a']),l,b,B,Br,rx)]
os.makedirs(out);S=1500
for p in range(0,len(O),S):
    a={}
    for k,r in O[p:p+S]:
        for x,v in r.items(): a.setdefault(k+'_'+x,[]).append(v[:447] if x=='y' else v.astype(np.uint8) if x=='ct' else v)
    np.savez_compressed(f'{out}/tree_{p//S:03d}.npz',**{k:np.array(v) for k,v in a.items()})
print('records',len(O),{k:sum(q==k for q,_ in O) for k in ('imp','leaf','spl','big')},'open',len(op),'nodes dropped',len(E)-len({int(r['id']) for _,r in O}),'MB %.1f'%(sum(os.path.getsize(f) for f in glob.glob(out+'/*'))/1e6))
