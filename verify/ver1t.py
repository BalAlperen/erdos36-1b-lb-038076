"""Check a whole te_* directory rigorously: coverage of the root box by the split tree, every leaf, every tightening of the odd-part bounds B. usage: OMP_NUM_THREADS=1 python ver1t.py dir T [processes] [max number of leaf / imp checks]
CACHE=file: checks that passed are appended to the file (SHA-256 of ALL inputs of the check, and the margin) and not repeated in a later run"""
import numpy as np,sys,glob,time,os,hashlib
from multiprocessing import Pool
import ver1 as v
DL=(1e-5,2e-5,5e-5,1e-4,3e-4,1e-3,3e-3,1e-2,1e-5,2e-5,5e-5,1e-4)
def improve(lo,up,B0,ct,y,B1,T):
    """replay of the lemma D_i^2 <= (T sum kappa - V) * D_i Q^-1 D_i with rigorous bounds; True once B <= B1 everywhere"""
    B=B0.copy()
    if (B<=B1).all(): return True
    for dl in DL*4:      # several sweeps: a later dl can profit from the improvement made by an earlier one
        P=v.prep(y,dl);val,_=v.evenval(lo,up,ct,P,T)
        if not np.isfinite(val): continue
        gp=max(0.,-val)
        for _ in range(80):
            G,EG,q,sn,H,EH=v.oddmat(B,P);ok,mn=v.eigcheck(H,EH,sn)
            if not ok: break
            X=q[:,None]*G[:,v.nh:];EX=q[:,None]*EG[:,v.nh:]+4*v.u*np.abs(X);Y=np.linalg.solve(H,X);R=np.abs(X-H@Y)+(EH+v.g_(len(H)+3)*np.abs(H))@np.abs(Y)+EX+2*v.u*np.abs(X);dg=np.diag(G)[v.nh:];s=(X*Y).sum(0);e=v.g_(len(H)+3)*(np.abs(X)*np.abs(Y)).sum(0)+(EX*np.abs(Y)).sum(0)+(R*np.abs(Y)).sum(0)*1.01+(R*R).sum(0)/mn*1.01+np.diag(EG)[v.nh:]+4*v.u*dg
            W=np.maximum(dg-s+e,0);r=np.minimum(B,np.sqrt(gp*W)*(1+8*v.u));N=np.minimum(r,((r[:,None]+v.sqd)*(1+4*v.u)).min(0));d=(B-N).max();B=N
            if (B<=B1).all(): return True
            if d<=1e-7*B.max(): break
    return False
def key(a): return hashlib.sha256(repr((a[0],a[3],[np.asarray(x,float).tolist() for x in a[2]])).encode()).hexdigest()
def job(a):
    k,i,r,T=a
    if k=='leaf': x,ok,_,_=v.leaf(*r,T);return k,i,bool(ok and x>0),x
    return k,i,improve(*r,T),0.
def load(d):
    E={'imp':[],'leaf':[],'spl':[],'big':[]}
    for f in sorted(glob.glob(d+'/*.npz')):
        z=np.load(f)
        for k in E:
            if k+'_id' in z.files: q=[c[len(k)+1:] for c in z.files if c.startswith(k+'_')];c={x:z[k+'_'+x] for x in q};E[k]+=[{x:c[x][i] for x in q} for i in range(len(c['id']))]
    return E
def cover(E,l0,u0,B0):
    """walk the tree from the root with boxes computed from the splits. Returns jobs, open nodes, problems"""
    by={k:{} for k in E}
    for k in E:
        for r in E[k]: by[k].setdefault(int(r['id']),[]).append(r)
    st=[(0,l0,u0,B0)];jobs=[];opn=[];bad=[];seen=set()
    while st:
        i,l,u,B=st.pop()
        if i in seen: bad.append(('node reached twice',i));continue
        seen.add(i)
        for r in by['imp'].get(i,[]):
            if (r['B1']<B).any(): jobs.append(('imp',i,(l,u,B,r['ct'],r['y'],r['B1'])));B=np.minimum(B,r['B1'])
        L=by['leaf'].get(i,[]);S=by['spl'].get(i,[])
        if len(L)==1 and not S:
            r=L[0];g=by['big'].get(i,[])        # a leaf may be excluded together with a larger box
            if g:
                g=g[0]
                if (g['l']<=l).all() and (g['u']>=u).all() and (g['B']>=B).all(): l,u,B=g['l'],g['u'],g['B']
                else: bad.append(('larger box',i))
            jobs.append(('leaf',i,(l,u,B,r['ct'],r['y'])))
        elif len(S)==1 and not L:
            r=S[0];j,c=int(r['j']),float(r['cut']);b,a=u.copy(),l.copy()
            if not l[j]<=c<=u[j]: bad.append(('cut',i))
            b[j]=c;a[j]=c;st+=[(int(r['a']),l,b,B),(int(r['b']),a,u,B)]
        elif not L and not S: opn.append(i)
        else: bad.append(('several',i))
    return jobs,opn,bad
def root():
    """|2 p_l|<=2/pi, 2 p_2>=0 (complementation), |D_i|<=max(i/m,1/(3m)); every double is rounded up"""
    h=np.nextafter(np.nextafter(2/np.pi,1),1);l,u=np.full(48,-h),np.full(48,h);l[0]=0.;return l,u,np.nextafter(np.maximum(np.arange(v.half)/v.m,1/(3*v.m)),1)
if __name__=='__main__':
    d,T=sys.argv[1],float(np.nextafter(float(sys.argv[2]),1));print("T = %.20f"%T);      # the double above, so that T is not below the decimal number
    P=int(sys.argv[3]) if len(sys.argv)>3 else 8;cap=int(sys.argv[4]) if len(sys.argv)>4 else 10**9;t=time.time();E=load(d);l0,u0,B00=root();jobs,opn,bad=cover(E,l0,u0,B00)
    print('records',{k:len(x) for k,x in E.items()},'| checks',len(jobs),'open nodes',len(opn),'problems',len(bad),bad[:5],'%.0fs'%(time.time()-t),flush=True);rng=np.random.default_rng(1);L=[j for j in jobs if j[0]=='leaf'];M=[j for j in jobs if j[0]=='imp'];s=lambda X:[X[i] for i in rng.permutation(len(X))[:cap]];Q=[(*j,T) for j in s(L)+s(M)]
    cf=os.environ.get('CACHE');old={};o=[];h={};R=[]
    if cf and os.path.exists(cf): old={q.split()[0]:float(q.split()[1]) for q in open(cf) if q.endswith('\n')}
    for a in Q:
        c=key(a) if cf else ''
        if c in old: o.append((a[0],a[1],True,old[c]))
        else: h[a[0],a[1]]=h.get((a[0],a[1]),[])+[c];R.append((a[0],(a[1],len(h[a[0],a[1]])-1),*a[2:]))
    if cf: print('passed in an earlier run',len(o),'to do',len(R),flush=True)
    with Pool(P) as p:
        for k,(i,q),ok,x in p.imap_unordered(job,R,4):
            o.append((k,i,ok,x))
            if not ok: print('FAILED',k,i,flush=True)
            elif cf: open(cf,'a').write('%s %r\n'%(h[k,i][q],float(x)))
            if len(o)%1000==0: print(len(o),'of',len(Q),'%.0fs'%(time.time()-t),flush=True)
    for k in ('leaf','imp'): x=[q for q in o if q[0]==k];f=[q[1] for q in x if not q[2]];print(k,'checked',len(x),'failed',len(f),f[:10],'smallest V-T %.2e'%min([q[3] for q in x],default=0))
    print('%.0fs'%(time.time()-t),'ALL PROVEN' if not opn and not bad and all(q[2] for q in o) and cap==10**9 else 'not complete')
