import os
"""pdc.py with all constraint matrices written as sum_r W_ir v_r v_r' on one common list of vectors: Schur matrix = W ((V X V') o (V Z^-1 V')) W'. Continuum certificate (Ercan 2026, Prop. cert), own code, float."""
import numpy as np,torch,os
dev=os.environ.get('DEV','cuda');f64=dict(dtype=torch.float64,device=dev);tt=lambda a:a.to(**f64) if torch.is_tensor(a) else torch.as_tensor(np.asarray(a),**f64);chx=torch.linalg.cholesky_ex;T=lambda A:A.transpose(-1,-2)
if dev=='cuda': torch.cuda.set_per_process_memory_fraction(.28)
def umesh(ps=(None,2,3,3,4,4)):
    """union of the grids 1/48 and 1/40, in units 1/240; ps[w] = nodes on a cell of width w/240"""
    e=sorted(set(range(0,241,5))|set(range(0,241,6)));return e,[ps[b-a] for a,b in zip(e,e[1:])]
def fmesh(ps,nl=97):
    """union of the grids 1/(nl-1) (kinks of lambda) and 1/40 (intervals), in units 1/240; ps = [(width, nodes), ...]: nodes on a cell not wider than width"""
    e=sorted(set(np.round(np.arange(nl)*240/(nl-1),6))|set(range(0,241,6)));return e,[next(p for w,p in ps if y-x<w+.01) for x,y in zip(e,e[1:])]
class PDL:
    def __init__(R,L,m=160,nh=80,N=120,nl=49,M=8.,fl=0.,KC=0,basis=None):      # basis=(cells,p): p Gauss nodes per cell, nodal polynomials of degree p-1; N=cells*p
        mesh=basis is not None and not np.isscalar(basis[0])      # mesh = ([edges in units 1/240], [p per cell]): cells aligned with the kinks of lambda (1/48) and with the 40 intervals
        if mesh: N=sum(basis[1])
        elif basis: N=basis[0]*basis[1]
        R.L=np.asarray(L);K=R.K=len(L);R.m,R.nh,R.N,R.nl,R.M=m,nh,N,nl,M;J=np.arange(m);h=1/N;t=1-(np.arange(N)+.5)*h;l=np.arange(1,m+1);sg=(np.sin(np.pi*l/2/m)/(np.pi*l/2/m))**2;C=R.C=sg[:,None]*np.cos(np.pi*np.outer(l,J)/m)
        w=(m-J)/(2*m);w[0]=(3*m-1)/(6*m);R.w=w;ll=l[:nh];
        if basis is None: basis=(N,1)
        nc,p=(1,1) if mesh else basis;gx,gw=np.polynomial.legendre.leggauss(p);nod=((np.arange(nc)[:,None]+(gx+1)/2)/nc).ravel()[::-1];wn=np.tile(gw/2/nc,nc)[::-1];t=nod;R.wn=wn
        qx,qw=np.polynomial.legendre.leggauss(8);NF=480;tf=((np.arange(NF)[:,None]+(qx+1)/2)/NF).ravel();wf=np.tile(qw/2/NF,NF);cf=np.minimum((tf*nc).astype(int),nc-1);loc=2*(tf*nc-cf)-1;Ps=np.zeros((N,len(tf)))
        for a in range(p): Ps[N-1-(cf*p+a),np.arange(len(tf))]=np.prod([(loc-gx[b_])/(gx[a]-gx[b_]) for b_ in range(p) if b_!=a],0)*np.ones(len(tf))
        if mesh:
            ed=np.array(basis[0])/240.;pc=basis[1];g_=[np.polynomial.legendre.leggauss(q) for q in pc];nod=np.concatenate([ed[i]+(ed[i+1]-ed[i])*(g_[i][0]+1)/2 for i in range(len(pc))]);wn=np.concatenate([(ed[i+1]-ed[i])*g_[i][1]/2 for i in range(len(pc))]);of=np.r_[0,np.cumsum(pc)];cf=np.searchsorted(ed,tf,side='right')-1;Ps=np.zeros((N,len(tf)))
            for i,q in enumerate(pc):
                k_=np.nonzero(cf==i)[0];lo_=2*(tf[k_]-ed[i])/(ed[i+1]-ed[i])-1
                for a in range(q): Ps[of[i]+a,k_]=np.prod([(lo_-g_[i][0][b_])/(g_[i][0][a]-g_[i][0][b_]) for b_ in range(q) if b_!=a],0)*np.ones(len(k_))
            Ps=Ps[::-1].copy();R.wn=wn=wn[::-1].copy();t=nod=nod[::-1].copy()
        Ps/=np.sqrt(wn)[:,None];it=lambda F:(F*wf)@Ps.T;P=it(np.cos(np.pi*np.outer(ll,tf)/2));S=it(np.sin(np.pi*np.outer(ll,tf)/2));R.Iv=it((np.floor(tf*R.JI).astype(int)==np.arange(R.JI-1,-1,-1)[:,None])*1.);cdf=lambda x:np.where(x<0,.5*(1+np.clip(x,-1,0))**2,1-.5*(1-np.clip(x,0,1))**2);sq=1-2*np.arange(m//2+1)/m;Wq=np.array([cdf((tf-x)*m/2)-cdf((-tf-x)*m/2) for x in sq]);Wq[0]=2*cdf((tf-1)*m/2);Dn=it(Wq)
        Q=np.linalg.svd(np.sqrt(wn)[None])[2][1:].T;par=l%2
        R.KC=KC;nx=R.nx=m+nl+K+KC+3;R.iL=iL=m;R.iS=iS=m+nl;R.iC=iC=m+nl+K;R.iM=iM=iC+KC;nd=np.linspace(0,1,nl);Wl=R.Wl=np.array([np.interp(t,nd,np.eye(nl)[i]) for i in range(nl)]).T;b=lambda A:np.c_[np.zeros(len(A)),A];e0=np.eye(1,N)
        R.Ve=tt(np.r_[b(P@Q),b(Q),e0]);R.u=tt(b(2*P[R.L-1]@Q));R.qI=tt(b(2*R.JI*R.Iv@Q));We=np.zeros((nx,nh+N+1+K+2*KC));We[:m,:nh]=-2*C[:nh].T;We[:m,nh+N]=w;We[iL:iS,nh:nh+N]=Wl.T;We[iL:iS,nh+N]=-.25*wn@Wl;We[iS:iC,nh+N+1:nh+N+1+K]=np.eye(K);We[iC:iM,nh+N+1+K:nh+N+1+K+KC]=-np.eye(KC);We[iC:iM,nh+N+1+K+KC:]=np.eye(KC);We[-1,nh+N]=-1
        half=m//2+1;R.D=tt(Dn);R.fold=np.minimum(J,m-J);R.half=half;Wo=np.zeros((nx,nh+N+half));Wo[:m,:nh]=-2*C[:nh].T;Wo[iL:iS,nh:nh+N]=Wl.T;R.Vo=torch.cat([tt(S),torch.eye(N,**f64),R.D]);Fo=np.zeros((nx,half));Fo[J,R.fold]=1;R.Fo=tt(Fo)
        for g in (0,1): We[iM+g,:nh]=Wo[iM+g,:nh]=par[:nh]==g;We[iM+g,nh+N]=-1/8
        R.We,R.Wo=tt(We),tt(Wo);R.s=1-2*np.arange(half)/m;R.B0=np.maximum((1-R.s)/2,1/(3*m));R.ls=tt(np.abs(R.s[:,None]-R.s)/2)      # |D(s)-D(s')| <= |s-s'|/2
        G=[];hh=[]
        for i in range(iM+2): r=np.zeros(nx);r[i]=1;G.append(r);hh.append(-fl if iL<=i<iS else 0.)
        for i in range(K+KC): r=np.zeros(nx);r[iS+i]=-1;G.append(r);hh.append(M)
        for q in range(m): r=np.zeros(nx);r[iM+par[q]]=1;r[:m]=-2*C[q]*((l[q]/(2*m-l[q]))**2 if q<nh else 1);G.append(r);hh.append(0.)
        R.G=tt(np.array(G));R.h=tt(np.array(hh));R.H=np.minimum(2/np.pi,2/np.pi)*np.ones(K)
    JI=40
    def lib(R,c,om):
        """functionals g>=0 on the box, as vectors in (1,f): (1 + s (U_l-c_l)/w_l), s=+-1, then 1 + s 2 avg_I f on JI equal intervals"""
        w=om.sqrt();e=torch.eye(1,R.N,**f64);z=(R.u.expand(len(c),-1,-1)-c[:,:,None]*e)/w[:,:,None];q=R.qI.expand(len(c),-1,-1);return torch.cat([e+z,e-z,e+q,e-q],1)
    def cutvec(R,c,om,ct): g=R.lib(c,om);x=torch.gather(g,1,ct[:,:,:1].expand(-1,-1,R.N));y=torch.gather(g,1,ct[:,:,1:].expand(-1,-1,R.N));return torch.cat([(x+y)/2,(x-y)/2],1)*R.cs
    cs=.03;F32=float(os.environ.get('F32','0'))      # above this gap the Schur matrix is formed in float32
    def data(R,c,om,Bd,ct=None):
        B=len(c);sv=R.u.expand(B,-1,-1).clone();sv[:,:,0]-=c;Ve=torch.cat([R.Ve.expand(B,-1,-1),sv]+([R.cutvec(c,om,ct)] if R.KC else []),1);We=R.We.expand(B,-1,-1).clone();We[:,R.iS:R.iC,R.nh+R.N]=-om;Wo=R.Wo.expand(B,-1,-1).clone();Wo[:,:,R.nh+R.N:]+=R.Fo/Bd[:,None];return Ve,We,Wo
    def forms(R,y,Dt): Ve,We,Wo=Dt;a=(y[:,None]@We)[:,0];b=(y[:,None]@Wo)[:,0];return torch.stack([(T(Ve)*a[:,None])@Ve,(R.Vo.T*b[:,None])@R.Vo],1)
    def val(R,y,Dt):
        Y=R.forms(y,Dt)[:,0];w=torch.linalg.solve_triangular(torch.linalg.cholesky(Y[:,1:,1:]),Y[:,1:,:1],upper=False);return Y[:,0,0]+y[:,-1]-(w*w).sum((1,2))
    def solve(R,c,om,Bd,tol=1e-7,maxit=60,target=None,ct=None):
        c,om,Bd=tt(c),tt(om),tt(Bd);B=B0=len(c);N,nx,m,K=R.N,R.nx,R.m,R.K;iS=R.iS;Dt=Dt0=R.data(c,om,Bd,ct);Vo=R.Vo
        y=torch.zeros(B,nx,**f64);y[:,:m]=1/m;y[:,m:iS]=8.;y[:,iS:R.iM]=1.;y[:,R.iC:R.iM]=1e-2;y[:,R.iM:R.iM+2]=3.;I=torch.eye(N,**f64);inv=lambda L:torch.linalg.solve_triangular(L,I.expand(L.shape),upper=False);ip=lambda A,C:(A*C).sum((1,2,3));e=torch.zeros(nx,**f64);e[:m]=1;cc=torch.zeros(nx,**f64);cc[-1]=-1;G,h=R.G,R.h
        def adj(X,Dt): Ve,We,Wo=Dt;return (We@((Ve@X[:,0])*Ve).sum(2)[:,:,None]+Wo@((Vo@X[:,1])*Vo).sum(2)[:,:,None])[:,:,0]
        y[:,-1]=R.val(y,Dt)-.3;Z=R.forms(y,Dt);Q=T(inv(torch.linalg.cholesky(Z)));Zi=Q@T(Q);mu=1/Zi[:,0,0,0];X=Zi*mu[:,None,None,None];v=y@G.T+h;z=mu[:,None]/v;eta=torch.zeros(B,**f64);NU=2*N+len(h)
        AG=torch.tensor([1.,.95,.9,.8,.7,.55,.4,.25,.12,.05,.015,.004,0.],**f64);act=torch.arange(B,device=dev);OY,OX=y.clone(),X.clone();ok=torch.zeros(B,dtype=torch.bool,device=dev)
        def mx(S,D):      # largest step with S + a D definite, from the extreme eigenvalue
            L,i=chx(S);W=torch.linalg.solve_triangular(L,D,upper=False);W=torch.linalg.solve_triangular(L,T(W),upper=False);W=torch.nan_to_num((W+T(W))/2);return 1/(-torch.linalg.eigvalsh(W)[...,0].amin(1)).clamp(min=1e-30)
        def step(S,D,V,dV):
            a=(1/(-dV/V).amax(1).clamp(min=1e-30)).clamp(max=1.)[:,None]*AG;g=torch.zeros(a.shape,dtype=torch.bool,device=dev)
            for j_ in range(a.shape[1]):      # first step length that keeps S+aD definite; one at a time to save memory
                g[:,j_]=(chx(S+a[:,j_,None,None,None]*D)[1]==0).all(1)
                if bool(g.any(1).all()): break
            g[:,-1]=True;j=g.to(torch.int8).argmax(1);return a.gather(1,j[:,None])[:,0]
        hard=None;gap=mu*NU
        for it in range(maxit):
            Ve,We,Wo=Dt;r=cc-adj(X,Dt)-z@G+eta[:,None]*e;lowp=R.F32>0 and it>0 and float(gap.min())>R.F32 and not (hard is not None and bool(hard.any()))
            f_=(lambda x:x.float()) if lowp else (lambda x:x);sx=torch.diagonal(X,dim1=2,dim2=3).amax(2)[:,:,None,None] if lowp else 1.;sz=torch.diagonal(Zi,dim1=2,dim2=3).amax(2)[:,:,None,None] if lowp else 1.;X_,Zs=f_(X/sx),f_(Zi/sz);V_,W_,Wq,Vq=f_(Ve),f_(We),f_(Wo),f_(Vo);A_=W_@((V_@X_[:,0]@T(V_))*(V_@Zs[:,0]@T(V_)))@T(W_);B_=Wq@((Vq@X_[:,1]@Vq.T)*(Vq@Zs[:,1]@Vq.T))@T(Wq)
            H=A_.double()*(sx*sz)[:,0]+B_.double()*(sx*sz)[:,1] if lowp else A_+B_;H=(H+T(H))/2+(G.T*(z/v)[:,None])@G
            sc=1/torch.sqrt(torch.diagonal(H,dim1=1,dim2=2));Lh=chx(H*sc[:,:,None]*sc[:,None]+(3e-6 if lowp else 1e-13)*torch.eye(nx,**f64))[0];he=torch.cholesky_solve((e*sc)[:,:,None],Lh)[:,:,0]*sc;ehe=(he*e).sum(1);gap=ip(X,Z)+(z*v).sum(1);mu=gap/NU;tr=adj(Zi,Dt)
            def direc(s,co):
                p=s[:,None]/v
                if co: p=p-co[1]/v
                q_=s[:,None]*tr-cc+p@G
                if co: q_=q_-adj(co[0],Dt)
                hs=torch.cholesky_solve((q_*sc)[:,:,None],Lh)[:,:,0]*sc;et=(hs*e).sum(1)/ehe;dy=hs-et[:,None]*he;dS=R.forms(dy,Dt);P=X@dS@Zi;dX=s[:,None,None,None]*Zi-X-(P+T(P))/2;dv=dy@G.T;dz=p-z-z/v*dv
                if co: dX=dX-co[0]
                return dy,dS,dX,dz,dv,et
            al=lambda d:(step(X,d[2],z,d[3]),step(Z,d[1],v,d[4]));d=direc(0*mu,None);ap,ad=al(d);p_,d_=ap[:,None],ad[:,None];ga=ip(X+p_[:,:,None,None]*d[2],Z+d_[:,:,None,None]*d[1])+((z+p_*d[3])*(v+d_*d[4])).sum(1);sg=((ga/gap).clamp(0,1)**2).clamp(min=1e-4)
            co=d[2]@d[1]@Zi;d=direc(sg*mu,((co+T(co))/2,d[3]*d[4]));ap,ad=al(d);ap,ad=torch.where(ap<1,ap*.96,ap),torch.where(ad<1,ad*.96,ad);d=[torch.nan_to_num(x,nan=0.,posinf=0.,neginf=0.) for x in d];p_,d_=ap[:,None],ad[:,None]
            X=X+p_[:,:,None,None]*d[2];z=z+p_*d[3];eta=eta+ap*(d[5]-eta);y=y+d_*d[0];v=y@G.T+h;Z=R.forms(y,Dt);L,inf=chx(Z);inf=inf.sum(1);Q=T(inv(L));Zi=Q@T(Q);gap=ip(X,Z)+(z*v).sum(1);rn=r.abs().amax(1)*(1-ap);hard=(ap<.05)&(ad<.05) if lowp else None;fine=rn<1e-7;V=y[:,-1]
            bad=(inf>0)|(v<=0).any(1)|~torch.isfinite(gap)|((ap<1e-3)&(ad<1e-3)&(not lowp));dn=(fine&(gap<tol))|bad
            if target is not None: dn|=(V>target)|(fine&(V+gap*1.05<target))
            gd=~bad;OY[act[gd]]=y[gd];OX[act[gd]]=X[gd];ok[act]=dn&gd;R.it=it+1
            if dn.all(): break
            if int(dn.sum())*6>=B: q=~dn;act,y,X,z,v,eta,Z,Q,Zi=[x[q] for x in (act,y,X,z,v,eta,Z,Q,Zi)];Dt=tuple(x[q] for x in Dt);B=len(y)
        X=OX[:,0]/OX[:,0,:1,:1];U=X[:,0]@R.u.T;sec=((R.u@X)*R.u).sum(2);R.Dt=Dt0;R.X=X;return dict(y=OY,V=R.val(OY,Dt0),mu=OY[:,-1],ok=ok,U=U,gap=(sec-U*U).clamp(min=0))
    def viol(R,c,om,top,kinds=3):
        """most violated products g_i g_j >= 0 at the relaxed optimum R.X. kinds bit 1: box x box, 2: box x interval, 4: interval x interval"""
        g=R.lib(c,om);M=g@R.X@T(g);K,J=R.K,R.JI;n=2*(K+J);t=torch.arange(n,device=dev)>=2*K;k=t.int()[:,None]+t.int()[None];al=torch.zeros(3,dtype=torch.bool,device=dev)
        for b in range(3): al[b]=bool(kinds>>b&1)
        ok=al[k.long()]&torch.triu(torch.ones(n,n,dtype=torch.bool,device=dev),1);M=torch.where(ok,M,torch.full_like(M,9.));v,i=torch.topk(M.reshape(len(c),-1),top,1,largest=False);return v,torch.stack([i//n,i%n],2)
    def improve(R,g,Bd,TT,rep=4):
        Bd=tt(Bd).clone();Ve,We,Wo=R.Dt
        for dl in (1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,.1,.3):
            y=g['y'].clone();y[:,R.iL:R.iS]+=dl;gp=(TT-R.val(y,(Ve,We,Wo))).clamp(min=0);a=(y[:,None]@R.Wo)[:,0,:R.nh+R.N];kf=y[:,:R.m]@R.Fo[:R.m];V1=R.Vo[:R.nh+R.N];Q0=(V1.T*a[:,None])@V1
            for _ in range(rep):
                L,inf=chx(Q0+(R.D.T*(kf/Bd)[:,None])@R.D);v=torch.linalg.solve_triangular(L,R.D.T.expand(len(y),R.N,R.half),upper=False);q=(gp[:,None]*(v*v).sum(1)).sqrt()*(1+1e-9)+1e-9;q=torch.where((inf==0)[:,None],q,Bd);q=torch.minimum(Bd,q.clamp(min=1e-5));Bd=torch.minimum(q,(q[:,None]+R.ls).amin(2))
        return Bd
if __name__=='__main__':
    import sys,time;from pdc import PDC
    z=np.load('to_o7500.npz');L=[2,1]+list(range(3,49));k=int(sys.argv[1]);l,u,Bg=z['l'][-k:],z['u'][-k:],z['B'][-k:];c=(l+u)/2;om=((u-l)/2)**2;m=160;R=PDL(L);s0=np.arange(49)/48;B=np.array([np.maximum(np.interp(R.s,s0,b[48-np.arange(49)])*1.02,1/(3*m)) for b in Bg])
    for tg in (None,.38074):
        t=time.time();g=R.solve(c,om,B,target=tg);torch.cuda.synchronize() if dev=='cuda' else 0;print('PDL target',tg,'%.3f s/box it %d'%((time.time()-t)/k,R.it),g['V'][:6].cpu().numpy().round(7),'ok',int(g['ok'].sum()),flush=True)
    if len(sys.argv)>2:
        R2=PDC(L,160,80,120,49);B2=B[:,R.fold];t=time.time();g2=R2.solve(c[:2],om[:2],B2[:2]);print('PDC (dense)      %.3f s/box'%((time.time()-t)/2),g2['V'].cpu().numpy().round(7))
