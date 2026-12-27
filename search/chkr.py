"""exact-space (all of L^2) float check incl. product constraints. Quadratic part = sum_r d_r (A_r.b + beta_r)^2 with b = (p_1..p_80, 40 interval integrals of f); inertia test on sgn(d)+|d|^.5 A R A' |d|^.5."""
import chk,numpy as np,torch
from chk import m,nh,nl,NC,Lh,half
K,JI,CS=48,40,.03
def inert(H,sn):
    """exactly as many negative eigenvalues as negative entries of sn: H_pp = I + Gram > 0 always, so test that the Schur complement on the negative indices is negative definite (two Cholesky factorizations instead of eigenvalues)"""
    p=sn>0;n=~p;z=torch.zeros((),dtype=H.dtype,device=H.device);L,i1=torch.linalg.cholesky_ex(torch.where(p[:,:,None]&p[:,None],H,z)+torch.diag_embed(n.to(H.dtype)));Y=torch.linalg.solve_triangular(L,torch.where(p[:,:,None]&n[:,None],H,z),upper=False);S=torch.where(n[:,:,None]&n[:,None],-H,z)+torch.diag_embed(p.to(H.dtype))+Y.transpose(1,2)@Y
    K_,i2=torch.linalg.cholesky_ex(torch.nan_to_num(S,nan=-1.));f=p[:,:,None].to(H.dtype)
    def quad(X):        # diagonal of X'H^{-1}X from the same two factors
        a=torch.linalg.solve_triangular(L,X*f,upper=False);b=torch.linalg.solve_triangular(K_,X*(1-f)-Y.transpose(1,2)@a,upper=False);return (a*a).sum(1)-(b*b).sum(1)
    return (i1==0)&(i2==0),quad
class ChkR:
    def __init__(s,dev,KC):
        s.KC=KC;s.dev=dev;s.d=dict(dtype=torch.float64,device=dev);t=lambda a:a.to(**s.d) if torch.is_tensor(a) else torch.as_tensor(np.asarray(a),**s.d);s.t=t;ind=(np.floor(chk.t*JI).astype(int)[:,None]==np.arange(JI-1,-1,-1))*1.       # solver intervals run from t=1 down to 0
        s.F=t(np.c_[chk.F,ind]);s.V=t(np.c_[chk.S,chk.Wq]);s.w=t(chk.w);s.I=t(np.array([np.interp((chk.cell+.5)/NC,np.linspace(0,1,nl),np.eye(nl)[i]) for i in range(nl)]).T);l=chk.l;s.C=t(chk.sg[:,None]*np.cos(np.pi*np.outer(l,np.arange(m))/m));s.fac=t(np.where(l<=nh,2*(l/(2*m-l))**2,2.));s.par=torch.as_tensor(l%2,device=dev);s.wj=t(chk.wj[:m]);fo=np.zeros((m,half));fo[np.arange(m),np.minimum(np.arange(m),m-np.arange(m))]=1;s.fo=t(fo);s.i=torch.as_tensor(Lh-1,device=dev);s.ls=t(np.abs(chk.sq[:,None]-chk.sq)/2);E=np.zeros((K,nh+JI));E[np.arange(K),Lh-1]=2;s.EU=t(E);q=np.zeros((JI,nh+JI));q[np.arange(JI),nh+np.arange(JI)]=2*JI;s.EI=t(q)
    def parts(s,y):
        ka,la,sm,ta,mu=torch.split(y[:,:m+nl+K+s.KC+2],[m,nl,K,s.KC,2],1);lam=(la@s.I.T).clamp(min=chk.FL);iw=s.w/lam;c=ka@s.C.T;need=c*s.fac;mu=torch.stack([torch.maximum(mu[:,h],need[:,s.par==h].amax(1)) for h in (0,1)],1);return ka,lam,sm,ta,mu,iw,mu[:,s.par[:nh]]-2*c[:,:nh]
    def even(s,lo,up,ct,y):
        """exact minimum of the right side (without Q) / sum kappa; True if the form is definite"""
        lo,up,y=map(s.t,(lo,up,y));B=len(y);ka,lam,sm,ta,mu,iw,d=s.parts(y);k=ka@s.wj-(lam@s.w)/4-mu.sum(1)/8+(sm*lo*up).sum(1);d2=d.clone();d2[:,s.i]+=4*sm;ga=torch.zeros_like(d);ga[:,s.i]=-2*sm*(lo+up);A=torch.eye(nh,nh+JI,**s.d).expand(B,-1,-1)
        if s.KC:
            c,w=(lo+up)/2,(up-lo)/2;zA=s.EU/w[:,:,None];zb=-c/w;one=torch.ones_like(c);oI=torch.ones(B,JI,**s.d);gA=torch.cat([zA,-zA,s.EI.expand(B,-1,-1),-s.EI.expand(B,-1,-1)],1);gb=torch.cat([one+zb,one-zb,oI,oI],1);i,j=ct[:,:,0],ct[:,:,1];ex=lambda i:i[:,:,None].expand(-1,-1,nh+JI)
            xA,yA=torch.gather(gA,1,ex(i)),torch.gather(gA,1,ex(j));xb,yb=torch.gather(gb,1,i),torch.gather(gb,1,j);cA=torch.cat([(xA+yA)/2,(xA-yA)/2],1);be=torch.cat([(xb+yb)/2,(xb-yb)/2],1);dc=torch.cat([-ta,ta],1)*CS**2;k=k+(dc*be*be).sum(1);A=torch.cat([A,cA],1);d2=torch.cat([d2,dc],1);ga=torch.cat([ga,2*dc*be],1)
        r0=iw@s.F;R=(s.F.T*iw[:,None])@s.F-r0[:,:,None]*r0[:,None]/iw.sum(1)[:,None,None];d2=torch.where(d2.abs()<1e-10,-1e-10*torch.ones_like(d2),d2);sn=torch.sign(d2);q=d2.abs().sqrt();H=torch.diag_embed(sn)+q[:,:,None]*(A@R@A.transpose(1,2))*q[:,None];H=(H+H.transpose(1,2))/2;ok,quad=inert(H,sn);x=ga/q*sn;v=k-.25*((x*x*sn).sum(1)-quad(x[:,:,None])[:,0]);return v/ka.sum(1),ok
    def odd(s,B,y,want=False):
        y,B=s.t(y),s.t(B);ka,lam,_,_,_,iw,d=s.parts(y);D=torch.cat([d,(ka@s.fo)/B],1);D=torch.where(D.abs()<1e-12,-1e-12*torch.ones_like(D),D);so=torch.sign(D);q=D.abs().sqrt();G=(s.V.T*iw[:,None])@s.V;H=torch.diag_embed(so)+q[:,:,None]*G*q[:,None];ok,quad=inert(H,so)
        if not want: return ok
        X=q[:,:,None]*G[:,:,nh:];W=torch.diagonal(G,dim1=1,dim2=2)[:,nh:]-quad(X);return ok,W.clamp(min=0)
    def leaf(s,lo,up,B,ct,y): v,ok=s.even(lo,up,ct,y);return v,ok&s.odd(B,y)
    def improve(s,lo,up,B,ct,y,T,DL=(1e-5,2e-5,5e-5,1e-4,3e-4),rep=12):
        B=s.t(B).clone();y=s.t(y)
        for dl in DL:
            yy=y.clone();yy[:,m:m+nl]+=dl;v,ok=s.even(lo,up,ct,yy);yl=y.clone();yl[:,m:m+nl]+=.85*dl;ok=ok&s.even(lo,up,ct,yl)[1];ks=yy[:,:m].sum(1);      # definite with a margin: checkers with rounding bounds must be able to repeat it
            gp=((T-v)*ks).clamp(min=0)
            for _ in range(rep):
                B_=B;o2,W=s.odd(B,yy,True);q=(gp[:,None]*W).sqrt()*(1+1e-7)+1e-7;q=torch.where((ok&o2)[:,None]&torch.isfinite(q),q,B);q=torch.minimum(B,q.clamp(min=1e-5));B=torch.minimum(q,(q[:,None]+s.ls).amin(2))
                if ((B_-B).amax(1)<=1e-3*B_.amax(1)).all(): break
        return B
