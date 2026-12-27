"""Rigorous leaf check, version 1: numpy float64 with a-priori rounding bounds (every bound below is an upper bound for the true error, u=2^-53).
lambda = piecewise constant on 480 cells (the doubles used here ARE lambda). Tables: correctly rounded sines from mpmath; cos*cos, sin*sin integrals in closed form with math.fsum; tent terms by Gauss-8 (quadrature error < 1e-28 per cell).
Used by ver1t.py."""
import numpy as np,mpmath as mp,glob,sys,os,time
from math import fsum
m,nh,nl,NC,K,JI,CS,FL=240,120,97,480,48,40,.03,1e-7;u=2.**-53;half=m//2+1;Lh=np.array([2,1]+list(range(3,49)));TB='ver1_tab.npz'
def tables():
    if os.path.exists(TB): z=np.load(TB);return {q:z[q] for q in z.files}
    mp.mp.prec=120;s=np.array([float(mp.sin(mp.pi*i/960)) for i in range(1920)]);J=np.zeros((2*nh+1,NC));J[0]=1/NC
    ms=[mp.sin(mp.pi*i/960) for i in range(1920)]
    for k in range(1,2*nh+1): J[k]=[float((ms[k*(c+1)%1920]-ms[k*c%1920])*2/(mp.pi*k)) for c in range(NC)]
    x=[mp.mpf(q) for q in np.polynomial.legendre.leggauss(8)[0]];P=lambda t:mp.legendre(8,t)
    for _ in range(4): x=[t-P(t)/(8*(t*P(t)-mp.legendre(7,t))/(t*t-1)) for t in x]
    w=[2/((1-t*t)*(8*(t*P(t)-mp.legendre(7,t))/(t*t-1))**2) for t in x];tn=[[(c+(t+1)/2)/NC for t in x] for c in range(NC)]
    cdf=lambda z:mp.mpf(0) if z<=-1 else (1+z)**2/2 if z<=0 else 1-(1-z)**2/2 if z<1 else mp.mpf(1)
    S=np.array([[[float(mp.sin(mp.pi*l*t/2)) for t in r] for r in tn] for l in range(1,nh+1)]);W=np.zeros((half,NC,8))
    for q in range(half):
        sq=1-mp.mpf(2*q)/m
        for c in range(NC):
            for i,t in enumerate(tn[c]): W[q,c,i]=float(cdf((t-sq)*m/2)-cdf((-t-sq)*m/2)) if q else float(2*cdf((t-1)*m/2))
    gw=np.array([float(q/2/NC) for q in w]);WS=np.einsum('qci,lci,i->cql',W,S,gw);WW=np.einsum('qci,pci,i->cqp',W,W,gw)      # entry error <= 12u * (absolute sums)
    sg=[(mp.sin(mp.pi*l/2/m)/(mp.pi*l/2/m))**2 for l in range(1,m+1)];C=np.array([[float(sg[l-1]*mp.cos(mp.pi*l*j/m)) for j in range(m)] for l in range(1,m+1)]);z=dict(J=J,WS=WS,WW=WW,AWS=np.einsum('qci,lci,i->cql',np.abs(W),np.abs(S),gw),C=C);np.savez(TB,**z);return z
Z=tables();J,WS,WW,AWS,C=[Z[q] for q in ('J','WS','WW','AWS','C')];wj=(m-np.arange(m))/(2*m);wj[0]=(3*m-1)/(6*m);ll=np.arange(1,m+1);fac=np.where(ll<=nh,2*(ll/(2*m-ll))**2,2.);par=ll%2;fo=np.minimum(np.arange(m),m-np.arange(m));I=np.array([np.interp((np.arange(NC)+.5)/NC,np.linspace(0,1,nl),np.eye(nl)[i]) for i in range(nl)]).T
sqd=np.abs(np.arange(half)[:,None]-np.arange(half))/m;EPS_C=200*u
g_=lambda n:n*u/(1-n*u)
def prep(y,dl=0.):
    y=y[:m+nl+K+62]      # m kappa, nl lambda nodes, 48 s, 60 tau, mu_even, mu_odd
    ka=np.maximum(y[:m],0);lam=np.maximum(I@(y[m:m+nl]+dl),FL);sm=np.maximum(y[m+nl:m+nl+K],0);KC=len(y)-m-nl-K-2;ta=np.maximum(y[m+nl+K:m+nl+K+KC],0);ks=ka.sum()
    c=C@ka;ec=EPS_C*ks;need=(c+ec)*fac*(1+8*u);mu=np.array([max(y[-2+h],need[par==h].max(),0) for h in (0,1)]);d=mu[par[:nh]]-2*c[:nh]-2*ec-4*u*(np.abs(mu).max()+2*np.abs(c[:nh]));g=1/lam
    M=np.array([fsum(g*J[k]) for k in range(2*nh+1)]);S0=M[0];eM=4*u*S0       # |M_k error| <= 4u * int 1/lam
    return ka,lam,sm,ta,ks,mu,d,g,M,eM
a_=np.arange(1,nh+1)
def eigcheck(H,EH,sn):
    """inertia of the true matrix (|H-true|<=EH entrywise) equals that of sn; returns (ok, lower bound of min |eigenvalue|)"""
    n=len(H);th,V=np.linalg.eigh(H);aV=np.abs(V);R=H@V-V*th;er=np.abs(R)+g_(n+3)*(np.abs(H)@aV+aV*np.abs(th))*2+EH@aV;O=np.abs(V.T@V-np.eye(n))+g_(n+3)*(aV.T@aV)*2;eo=np.linalg.norm(O)*(1+1e-9);e=np.linalg.norm(er)*(1+1e-9)/max(1e-300,(1-eo))       # Weyl: all eigenvalues within e+2*eo*max|th| of th (sorted)
    lo=np.abs(th).min()-e-3*eo*np.abs(th).max();return bool(eo<.1 and lo>0 and (th<0).sum()==(sn<0).sum()),lo
def evenval(lo,up,ct,P,T):
    """rigorous lower bound of (min of the certificate form) - T*sum(kappa); -inf if not proven definite"""
    ka,lam,sm,ta,ks,mu,d,g,M,eM=P;KC=len(ta);n=nh+JI
    G=np.zeros((n,n));G[:nh,:nh]=(M[np.abs(a_[:,None]-a_)]+M[a_[:,None]+a_])/2;gj=g[None]*J[1:nh+1];q=gj.reshape(nh,JI,NC//JI).sum(2)[:,::-1];eq=8*NC//JI*u*np.abs(gj).reshape(nh,JI,-1).sum(2)[:,::-1];G[:nh,nh:]=q;G[nh:,:nh]=q.T;s0=(g/NC).reshape(JI,-1).sum(1)[::-1];G[nh:,nh:]=np.diag(s0)
    EG=np.full((n,n),2*eM);EG[:nh,nh:]=eq;EG[nh:,:nh]=eq.T;EG[nh:,nh:]=np.diag(20*u*s0);r0=np.r_[M[1:nh+1],s0];er=np.r_[np.full(nh,eM),20*u*s0];S0=M[0];R=G-np.outer(r0,r0)/S0;ER=EG+(np.outer(np.abs(r0),er)*2+np.outer(er,np.abs(r0))*2)/S0+8*u*(np.abs(G)+np.outer(np.abs(r0),np.abs(r0))/S0)
    A=np.eye(nh,n);i=Lh-1;d2=d.copy();d2[i]+=4*sm;d2[i]-=4*u*(np.abs(d[i])+4*sm);ga=np.zeros(nh);ga[i]=-2*sm*(lo+up);k=[*(ka*wj),*(-lam/NC/4),-mu.sum()/8,*(sm*lo*up),*(-T*ka)]
    if KC:
        cc,w=(lo+up)/2,(up-lo)/2*(1+1e-12)+1e-15;al=1/w;be=-cc*al;E=np.zeros((2*K+2*JI,n));bb=np.zeros(2*K+2*JI);r=np.arange(K);E[r,i]=2*al;E[K+r,i]=-2*al;q=np.arange(JI);E[2*K+q,nh+q]=2*JI;E[2*K+JI+q,nh+q]=-2*JI;bb[:K]=1+be;bb[K:2*K]=1-be;bb[2*K:]=1
        bb[:2*K]+=8*u*(1+np.abs(np.r_[be,be]));x,z=ct.T;cA=np.r_[(E[x]+E[z])/2,(E[x]-E[z])/2];cb=np.r_[(bb[x]+bb[z])/2,(bb[x]-bb[z])/2];dc=np.r_[-ta,ta]*CS**2;A=np.r_[A,cA];d2=np.r_[d2,dc];ga=np.r_[ga,2*dc*cb];k+=[*(dc*cb*cb)]
    d2=np.where(np.abs(d2)<1e-10,-1e-10,d2);sn=np.sign(d2);qq=np.sqrt(np.abs(d2));QA=qq[:,None]*A;aQ=np.abs(QA);X=QA@R@QA.T;H=np.diag(sn)+(X+X.T)/2;EH=aQ@(ER+(2*g_(n+3)+12*u)*np.abs(R))@aQ.T*(1+1e-9)+2*u*np.abs(H);ok,mn=eigcheck(H,EH,sn)
    if not ok: return -np.inf,mn
    xx=ga/qq*sn;z=np.linalg.solve(H,xx);res=np.abs(xx-H@z)+(EH+g_(len(H)+3)*np.abs(H))@np.abs(z)+6*u*np.abs(xx);T1=[*k,*(-.25*xx*xx*sn),*(.25*xx*z)];err=16*u*fsum(np.abs(T1))+.25*(res@np.abs(z)*1.01+res@res/mn*1.01)+.25*6*u*(np.abs(xx)@np.abs(z));return fsum(T1)-err,mn
def oddmat(B,P):
    ka,lam,sm,ta,ks,mu,d,g,M,eM=P;n=nh+half;G=np.zeros((n,n));EG=np.full((n,n),2*eM);G[:nh,:nh]=(M[np.abs(a_[:,None]-a_)]-M[a_[:,None]+a_])/2;q=np.tensordot(g,WS,1);e=(g_(NC+3)+16*u)*np.tensordot(g,AWS,1);G[nh:,:nh]=q;G[:nh,nh:]=q.T;EG[nh:,:nh]=e;EG[:nh,nh:]=e.T;q=np.tensordot(g,WW,1);G[nh:,nh:]=q;EG[nh:,nh:]=(g_(NC+3)+16*u)*q
    D=np.r_[d,np.bincount(fo,ka,half)*(1-200*u)/B*(1-2*u)];D=np.where(np.abs(D)<1e-12,-1e-12,D);sn=np.sign(D);q=np.sqrt(np.abs(D));H=np.diag(sn)+q[:,None]*G*q;EH=q[:,None]*(EG+8*u*np.abs(G))*q+2*u*np.abs(H);return G,EG,q,sn,H,EH
def leaf(lo,up,B,ct,y,T,DL=(0.,5e-7,2e-6,6e-6,1.5e-5,4e-5)):
    b=(-np.inf,False,0.,0.)
    for dl in DL:       # any lambda>0 is a valid multiplier: enlarge it slightly when definiteness is too close to call
        P=prep(y,dl);v,mn=evenval(lo,up,ct,P,T);_,_,_,sn,H,EH=oddmat(B,P);ok,mo=eigcheck(H,EH,sn);r=(v/P[4],ok,mn,mo)
        if ok and v>0: return r
        if v>b[0]: b=r
    return b
