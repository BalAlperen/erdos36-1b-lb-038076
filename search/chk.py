"""independent float check of leaves over all of L^2: Gram matrices with weight 1/lambda (Lemma inertia), 8-point Gauss on 480 cells. Uses nothing from the solver."""
import numpy as np,glob,sys
m,nh,nl,NC=240,120,97,480;Lh=np.array([2,1]+list(range(3,49)));gx,gw=np.polynomial.legendre.leggauss(8)
t=((np.arange(NC)[:,None]+(gx+1)/2)/NC).ravel();w=np.tile(gw/2/NC,NC);cell=np.repeat(np.arange(NC),8);l=np.arange(1,m+1);sg=(np.sin(np.pi*l/2/m)/(np.pi*l/2/m))**2
F=np.cos(np.pi*np.outer(t,l[:nh])/2);S=np.sin(np.pi*np.outer(t,l[:nh])/2);cdf=lambda x:np.where(x<0,.5*(1+np.clip(x,-1,0))**2,1-.5*(1-np.clip(x,0,1))**2)      # of the tent on [-1,1]
half=m//2+1;sq=1-2*np.arange(half)/m;Wq=np.array([cdf((t-s)*m/2)-cdf((-t-s)*m/2) for s in sq]).T;Wq[:,0]=2*cdf((t-1)*m/2)                                      # D_q=int u W_q; x=0: half tent
wj=(m-np.arange(m+1))/(2*m);wj[0]=(3*m-1)/(6*m)
FL=1e-7
def check(lo,up,B,y,mode='const'):
    ka,la,s,mu=y[:m],y[m:m+nl],y[m+nl:m+nl+48],y[m+nl+48:m+nl+50];lam=np.interp(t if mode=='lin' else (cell+.5)/NC,np.linspace(0,1,nl),la);lam=np.maximum(lam,FL);iw=w/lam
    c=sg*(np.cos(np.pi*np.outer(l,np.arange(m))/m)@ka);need=np.where(l<=nh,2*c*(l/(2*m-l))**2,2*c);mu=np.array([max(mu[h],need[l%2==h].max()) for h in (0,1)])
    d=mu[l[:nh]%2]-2*c[:nh];g=np.zeros(nh);k=ka@wj[:m]-(w@lam)/4-mu.sum()/8;d2=d.copy();i=Lh-1;d2[i]+=4*s;g[i]=-2*s*(lo+up);k+=(s*lo*up).sum()
    r0=F.T@iw;R=(F.T*iw)@F-np.outer(r0,r0)/iw.sum();d2=np.where(np.abs(d2)<1e-9,-1e-9,d2);sn=np.sign(d2);q=np.sqrt(np.abs(d2));H=np.diag(sn)+q[:,None]*R*q;ev=np.linalg.eigvalsh(H);ee=1. if (ev<0).sum()==(sn<0).sum() else -1.;x=g/q;v=k-.25*((x*sn)@x-(x*sn)@np.linalg.solve(H,x*sn))
    V=np.c_[S,Wq];Dd=np.r_[d,np.bincount(np.minimum(np.arange(m),m-np.arange(m)),ka,half)/B];G=(V.T*iw)@V;ne=(Dd<0);# signature test: I + sqrt|D| G sqrt|D| with signs
    q=np.sqrt(np.abs(Dd));H=np.diag(np.sign(Dd))+q[:,None]*G*q;ev=np.linalg.eigvalsh(H);return v/ka.sum(),ee,int((ev<0).sum())-int(ne.sum()),np.abs(ev).min(),lam.min()
if __name__=='__main__':
    T=float(sys.argv[2]);k=int(sys.argv[3]);fs=sorted(glob.glob(sys.argv[1]+'/*.npz'));n=0;out=[];rng=np.random.default_rng(0)
    L=[(f,i) for f in fs if 'leaf_id' in np.load(f).files for i in range(len(np.load(f)['leaf_id']))] if len(fs)<60 else []
    L=[L[i] for i in rng.choice(len(L),min(k,len(L)),replace=False)]
    for mode in ('const','lin'):
        o=[]
        for f,i in L: z=np.load(f);o.append((*check(z['leaf_l'][i],z['leaf_u'][i],z['leaf_B'][i],z['leaf_y'][i],mode),z['leaf_mu'][i]))
        o=np.array(o);d=o[:,5]-o[:,0];print(mode,'leaves',len(o),'| solver-L2 value: median %.1e max %.1e'%(np.median(d),d.max()),'| above T: %d'%(o[:,0]>T).sum(),'| even form definite %d'%(o[:,1]>0).sum(),'| odd form definite %d'%(o[:,2]==0).sum(),'| min |eig| %.1e min lambda %.1e'%(o[:,3].min(),o[:,4].min()))
