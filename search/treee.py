"""treee.py name T seconds : whole problem, continuum certificate + product constraints. solver on polynomials on the union of the grids 1/48 (kinks of lambda) and 1/40 (interval functionals), 128 dimensions, 224 for boxes near T; every leaf and every improvement of B confirmed by chkr.py over all of L^2 (float).
Data for the verifier in te_name/*.npz: leaf (id,l,u,B,ct,y,val), imp (id,l,u,B0,ct,y,B1), spl (id,j,cut,a,b). env P, BS, KC, KD, RP. Resumes from te_name.npz."""
import os;os.environ.setdefault('F32','1e-2')
from pdq import *
from chkr import ChkR
import chk
import time,sys
KC,KD=int(os.environ.get('KC','60')),int(os.environ.get('KD','3'));PW,CT=[float(q) for q in os.environ.get('RP','0,.8').split(',')]
def swap(a,b):
    for i in range(60):
        try: os.replace(a,b);return
        except PermissionError: time.sleep(.5)
    raise SystemExit('state file locked')
class Full:
    def __init__(s,T0,BS,NH=48): s.L=np.array([2,1]+list(range(3,NH+1)));s.k=NH;s.R=PDL(s.L,m=chk.m,nh=chk.nh,nl=chk.nl,KC=KC,basis=fmesh(eval(os.environ.get('MS1','[(3,1)]'))));s.R2=PDL(s.L,m=chk.m,nh=chk.nh,nl=chk.nl,KC=KC,basis=fmesh(eval(os.environ.get('MS2','[(3,2)]'))));s.C=ChkR(dev,KC);s.H=s.R.H;s.T=T0;s.BS=BS;s.solves=s.s160=s.rej=0
    def cert(s,a,b,Bd,ct,g,mu,cand,DL):
        for dl in DL:
            if len(cand)==0: break
            y=g['y'][cand].clone();y[:,s.R.iL:s.R.iS]+=dl;y[:,s.R.iM:s.R.iM+2]+=dl;v,ok=s.C.leaf(a[cand],b[cand],Bd[cand],ct[cand],y);p=ok&(v>s.T+1e-9);mu[cand[p]]=v[p];g['y'][cand[p]]=y[p];cand=cand[~p]
        return cand
    def ev(s,l,u,B,ct,imp=True):
        out=[]
        for q in range(0,len(l),s.BS):
            a,b,Bd=[tt(x[q:q+s.BS]) for x in (l,u,B)];cq=torch.as_tensor(ct[q:q+s.BS],device=dev);c,om=(a+b)/2,((b-a)/2)**2;g=s.R.solve(c,om,Bd,target=s.T+1e-5,tol=1e-6,ct=cq);s.solves+=len(a);v,cn=s.R.viol(c,om,KC,KD);act=g['y'][:,s.R.iC:s.R.iM];kp=torch.argsort(-act,1)[:,:KC//2];cn=torch.cat([torch.gather(cq,1,kp[:,:,None].expand(-1,-1,2)),cn[:,:KC-KC//2]],1)
            raw=g['mu'];mu=raw.clamp(max=s.T-1e-9);cand=s.cert(a,b,Bd,cq,g,mu,torch.nonzero(raw>s.T+1e-6)[:,0],(1.5e-6,6e-6,3e-5,1e-4));near=torch.nonzero((raw>s.T-5e-7)&(mu<=s.T))[:,0]
            for r in range(0,len(near),24):
                w=near[r:r+24];g2=s.R2.solve(c[w],om[w],Bd[w],target=s.T+4e-6,tol=5e-7,ct=cq[w]);s.s160+=len(w);m2=g2['mu'].clamp(max=s.T-1e-9);left=s.cert(a[w],b[w],Bd[w],cq[w],g2,m2,torch.nonzero(g2['mu']>s.T+8e-7)[:,0],(5e-7,1.5e-6,6e-6,3e-5,1e-4))
                left=left[g2['mu'][left]>s.T+8e-7]
                if len(left):       # far above T but not certified: aim higher, leave room for a larger dl
                    h=w[left];g3=s.R2.solve(c[h],om[h],Bd[h],target=s.T+2.5e-4,tol=1e-6,ct=cq[h]);s.s160+=len(h);m3=g3['mu'].clamp(max=s.T-1e-9);bad=s.cert(a[h],b[h],Bd[h],cq[h],g3,m3,torch.nonzero(g3['mu']>s.T+8e-7)[:,0],(1.5e-6,1.5e-5,1e-4,3e-4,1e-3));k_=m3>s.T;m2[left[k_]]=m3[k_];g2['y'][left[k_]]=g3['y'][k_];s.rej+=len(left)-int(k_.sum())
                s.rej+=0;z=m2>s.T;mu[w[z]]=m2[z];g['y'][w[z]]=g2['y'][z]
            B1=Bd.clone();o=torch.nonzero(mu<=s.T)[:,0]
            if imp and len(o): B1[o]=torch.minimum(Bd[o],s.C.improve(a[o],b[o],Bd[o],cq[o],g['y'][o],s.T)*1.002)      # 0.2 % slack for the checkers with rounding bounds
            out.append(dict(mu=mu,gap=g['gap'],U=g['U'],y=g['y'],B=B1,ct=cn))
        return {z:torch.cat([o[z] for o in out]).cpu().numpy() for z in out[0]}
if __name__=='__main__':
    name,T0,LIM=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]);P=int(os.environ.get('P','32'));t0=tl=time.time();S=Full(T0,int(os.environ.get('BS','32')));k=S.k;fn=f'te_{name}.npz';os.makedirs(f'te_{name}',exist_ok=True)
    st=dict(stage=1,rnd=0,cuts=0,leaves=0,splits=0,re=0,used=0.,done=0.,solves=0,s160=0,rej=0,nid=1,part=0);rec={}
    def log(kind,**a):
        for q,v in a.items(): rec.setdefault(kind+'_'+q,[]).append(np.array(v))
    if os.path.exists(fn): f_=np.load(fn);d={q:f_[q] for q in f_.files};f_.close();l,u,B,gap,U,dep,th,nid,ct=[d[q] for q in ('l','u','B','gap','U','dep','th','ids','ct')];st={q:d[q].item() for q in st};S.solves,S.s160,S.rej=st['solves'],st['s160'],st['rej'];assert d['T']==T0 and ct.shape[1]==KC
    else: l,u=-S.H[None].copy(),S.H[None].copy();l[0,0]=0;B=S.R.B0[None].copy();gap=U=np.zeros((1,k));dep=np.zeros(1,int);th=np.full((k,2),.4);nid=np.zeros(1,int);ct=np.array([[[i%48,48+(i+1+i//48)%48] for i in range(KC)]])
    u0=st['used']
    def save():
        global rec
        st.update(used=u0+time.time()-t0,solves=S.solves,s160=S.s160,rej=S.rej)
        if rec: np.savez(f'te_{name}/{st["part"]:05d}.npz',**{q:np.concatenate(v) for q,v in rec.items()});rec={};st['part']+=1
        np.savez('tmp_'+fn,l=l,u=u,B=B,gap=gap,U=U,dep=dep,th=th,ids=nid,ct=ct,T=T0,**st);swap('tmp_'+fn,fn)
    while st['stage']==1 and time.time()-t0<LIM:
        g=S.ev(l,u,B,ct);log('imp',id=nid,l=l,u=u,B0=B,ct=ct,y=g['y'],B1=g['B']);B=g['B'];gap,U,ct=g['gap'],g['U'],g['ct'];sel=np.argwhere(th>.02);st['rnd']+=1
        if len(sel)==0 or g['mu'][0]>T0: st['stage']=2;break
        j,e=sel.T;h=np.arange(len(j));a,b=np.repeat(l,len(j),0),np.repeat(u,len(j),0);w=(u-l)[0,j]*th[j,e];cut=np.where(e==0,l[0,j]+w,u[0,j]-w);b[h[e==0],j[e==0]]=cut[e==0];a[h[e==1],j[e==1]]=cut[e==1];BB=np.repeat(B,len(j),0);CC=np.repeat(ct,len(j),0);g2=S.ev(a,b,BB,CC,False);ok=g2['mu']>T0
        for q in np.nonzero(ok)[0]:
            if e[q]==0 and cut[q]>=u[0,j[q]] or e[q]==1 and cut[q]<=l[0,j[q]]: ok[q]=False;continue
            i0=st['nid'];st['nid']+=2;log('spl',id=nid,j=[j[q]],cut=[cut[q]],a=[i0],b=[i0+1]);leaf=i0 if e[q]==0 else i0+1;log('leaf',id=[leaf],l=a[q:q+1],u=b[q:q+1],B=BB[q:q+1],ct=CC[q:q+1],y=g2['y'][q:q+1],val=g2['mu'][q:q+1]);nid=np.array([i0+1 if e[q]==0 else i0])
            if e[q]==0: l[0,j[q]]=cut[q]
            else: u[0,j[q]]=cut[q]
        th[j,e]=np.where(ok,np.minimum(th[j,e]*1.5,.7),th[j,e]*.4);st['cuts']+=int(ok.sum())
        if st['rnd']%3==1: print('%.0fs root round %d tried %d cut %d log2 volume %.1f max|D| %.4f'%(time.time()-t0,st['rnd'],len(j),ok.sum(),np.log2((u-l)[0]/(2*S.H)).sum(),B.max()),flush=True)
        save()
    if st['stage']==2 and st['splits']==0: print('root done: cuts',st['cuts'],'solves',S.solves,S.s160,'log2 volume %.1f %.0fs'%(np.log2((u-l)[0]/(2*S.H)).sum(),time.time()-t0),flush=True);save()
    while st['stage']==2 and len(l) and time.time()-t0<LIM:
        p=min(P,len(l));x,y,Bq,G,V,D,I_,Cq=[v[-p:] for v in (l,u,B,gap,U,dep,nid,ct)];l,u,B,gap,U,dep,nid,ct=[v[:-p] for v in (l,u,B,gap,U,dep,nid,ct)];W=(y-x)/2;r=np.arange(p);j=np.where(W>1e-6,G*W**PW,-1).argmax(1);cut=np.clip(V[r,j],x[r,j]+CT*W[r,j],y[r,j]-CT*W[r,j])
        a,b,D_,Bc,Cc=np.repeat(x,2,0),np.repeat(y,2,0),np.repeat(D,2)+1,np.repeat(Bq,2,0),np.repeat(Cq,2,0);b[2*r,j]=cut;a[2*r+1,j]=cut;ids=st['nid']+np.arange(2*p);st['nid']+=2*p;log('spl',id=I_,j=j,cut=cut,a=ids[::2],b=ids[1::2]);st['splits']+=p;g=S.ev(a,b,Bc,Cc);op=g['mu']<=T0;Bu,Cu=Bc.copy(),Cc.copy()
        def imp(q):
            if len(q): log('imp',id=ids[q],l=a[q],u=b[q],B0=Bu[q],ct=Cu[q],y=g['y'][q],B1=g['B'][q])
        imp(np.nonzero(op)[0]);q=np.nonzero(op&(g['B'].sum(1)<.8*Bc.sum(1)))[0]
        if len(q):
            st['re']+=len(q);Bu[q],Cu[q]=g['B'][q],g['ct'][q];g2=S.ev(a[q],b[q],Bu[q],Cu[q])
            for z in g: g[z][q]=g2[z]
            op=g['mu']<=T0;imp(q[op[q]])
        c=~op
        if c.any(): log('leaf',id=ids[c],l=a[c],u=b[c],B=Bu[c],ct=Cu[c],y=g['y'][c],val=g['mu'][c])
        st['leaves']+=int(c.sum());st['done']+=float((.5**D_[c]).sum());l,u,B,gap,U,dep,nid,ct=[np.concatenate(v) for v in ((l,a[op]),(u,b[op]),(B,g['B'][op]),(gap,g['gap'][op]),(U,g['U'][op]),(dep,D_[op]),(nid,ids[op]),(ct,g['ct'][op]))]
        if time.time()-tl>30: tl=time.time();save();print('%.0fs solves %d + %d leaves %d re %d rejected %d open %d max depth %d tree done %.5f'%(u0+tl-t0,S.solves,S.s160,st['leaves'],st['re'],S.rej,len(l),dep.max() if len(l) else 0,st['done']),flush=True)
    save();msg='%s treee %s T %.7f solves %d + %d root cuts %d splits %d leaves %d re %d rejected %d open %d done %.6f %.0fs'%('COMPLETE' if len(l)==0 and st['stage']==2 else 'open',name,T0,S.solves,S.s160,st['cuts'],st['splits'],st['leaves'],st['re'],S.rej,len(l),st['done'],st['used']);print(msg);open('tree.log','a').write(msg+'\n')
