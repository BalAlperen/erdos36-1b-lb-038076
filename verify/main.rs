// Second checker of the lower-bound tree: Rust standard library only, interval arithmetic with outward rounding on every operation.
// usage: main tree.bin T threads [max checks]
use std::sync::{atomic::{AtomicUsize,Ordering},Arc,Mutex};
#[derive(Clone,Copy,Debug)] struct I{a:f64,b:f64}
// |x|*2^-52 lies between 1 and 2 units in the last place, so the subtraction (addition) ends strictly beyond the neighbour of x
#[inline(always)] fn dn(x:f64)->f64{x-(x.abs()*f64::EPSILON+f64::MIN_POSITIVE)} #[inline(always)] fn up(x:f64)->f64{x+(x.abs()*f64::EPSILON+f64::MIN_POSITIVE)}
#[inline(always)] fn p(x:f64)->I{I{a:x,b:x}}
impl std::ops::Add for I{type Output=I;#[inline(always)]fn add(self,o:I)->I{let s=self;I{a:dn(s.a+o.a),b:up(s.b+o.b)}}}
impl std::ops::Sub for I{type Output=I;#[inline(always)]fn sub(self,o:I)->I{let s=self;I{a:dn(s.a-o.b),b:up(s.b-o.a)}}}
impl std::ops::Neg for I{type Output=I;fn neg(self)->I{let s=self;I{a:-s.b,b:-s.a}}}
impl std::ops::Mul for I{type Output=I;#[inline(always)]fn mul(self,o:I)->I{let s=self;let (w,x,y,z)=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b);I{a:dn(w.min(x).min(y.min(z))),b:up(w.max(x).max(y.max(z)))}}}
impl std::ops::Div for I{type Output=I;fn div(self,o:I)->I{let s=self;assert!(o.a>0.||o.b<0.);let (w,x,y,z)=(s.a/o.a,s.a/o.b,s.b/o.a,s.b/o.b);I{a:dn(w.min(x).min(y.min(z))),b:up(w.max(x).max(y.max(z)))}}}
#[inline(always)] fn sc(w:f64,o:I)->I{let (x,y)=(w*o.a,w*o.b);if w>=0.{I{a:dn(x),b:up(y)}}else{I{a:dn(y),b:up(x)}}}
fn q(n:i64,d:i64)->I{p(n as f64)/p(d as f64)} fn mag(x:I)->f64{x.a.abs().max(x.b.abs())}
const M:usize=240;const NH:usize=120;const NL:usize=97;const NY:usize=M+NL+K+KC+2;const NC:usize=480;const K:usize=48;const KC:usize=60;const JI:usize=40;const HF:usize=121;
const LH:fn(usize)->usize=|i| if i==0{2}else if i==1{1}else{i+1};
struct Tab{sn:Vec<I>,j:Vec<I>,ts:Vec<I>,tw:Vec<I>,cl:Vec<I>}      // sn[i]=sin(pi i/1920); j[k][c]; ts[c][q][l]; tw[c][q][r]; cl[l-1][j]=sigma_l cos(pi l j/240)
fn pi()->I{I{a:3.141592653589793,b:3.1415926535897936}}
fn taylor(x:I,cosine:bool)->I{let x2=x*x;let mut t=if cosine{p(1.)}else{x};let mut s=t;let mut n=if cosine{0}else{1};for _ in 0..14{t=-(t*x2)/p(((n+1)*(n+2)) as f64);n+=2;s=s+t;}let e=up(mag(t));I{a:dn(s.a-e),b:up(s.b+e)}}
impl Tab{
 fn sin(&self,i:i64)->I{self.sn[i.rem_euclid(3840) as usize]} fn cos(&self,i:i64)->I{self.sin(i+960)}
 fn new()->Tab{
  let f=|i:i64|->I{if i<=480{taylor(pi()*q(i,1920),false)}else{taylor(pi()*q(960-i,1920),true)}};let mut sn=vec![p(0.);3840];
  for i in 0..=960i64{let v=if i==0{p(0.)}else if i==960{p(1.)}else{f(i)};sn[i as usize]=v;sn[(1920-i) as usize]=v;if i>0{sn[(3840-i) as usize]=-v;}sn[(1920+i) as usize]=-v;}
  sn[1920]=p(0.);let mut t=Tab{sn,j:vec![],ts:vec![],tw:vec![],cl:vec![]};
  for k in 0..=2*NH as i64{for c in 0..NC as i64{t.j.push(if k==0{q(1,480)}else{p(4.)/(pi()*p(k as f64))*t.sin(k)*t.cos(k*(2*c+1))});}}
  for l in 1..=M as i64{let x=pi()*q(l,2*M as i64);let s=t.sin(4*l)/x;for j in 0..M as i64{t.cl.push(s*s*t.cos(8*l*j));}}
  let h=q(1,480);let ser=|th:I,k0:i64,odd:bool|->I{let th2=th*th;let mut u=if odd{th}else{p(1.)};let mut s=u/p(k0 as f64);let mut n=if odd{1}else{0};let mut k0=k0;for _ in 0..9{u=-(u*th2)/p(((n+1)*(n+2)) as f64);n+=2;k0+=2;s=s+u/p(k0 as f64);}let e=up(mag(u));I{a:dn(s.a-e),b:up(s.b+e)}};
  let mm:Vec<[I;3]>=(1..=NH as i64).map(|l|{let th=pi()*q(l,1920);[h*ser(th,1,false),h*h*p(0.5)*ser(th,3,true),h*h*h*p(0.25)*ser(th,3,false)]}).collect();
  // cdf of the tent at (n+x/2... ) as a polynomial in tau on the cell with centre zc=n8/8 (z=zc+120 tau)
  let cdf=|n8:i64|->[I;3]{if n8<= -8{[p(0.);3]}else if n8>=8{[p(1.),p(0.),p(0.)]}else if n8<0{let e=q(8+n8,8);[e*e*p(0.5),e*p(120.),p(7200.)]}else{let e=q(8-n8,8);[p(1.)-e*e*p(0.5),e*p(120.),p(-7200.)]}};
  for c in 0..NC as i64{let mut w=vec![];for qq in 0..HF as i64{let z1=2*c+1-8*(120-qq);let z2= -(2*c+1)-8*(120-qq);let (x,y)=(cdf(z1),cdf(z2));
     // z2 runs backwards in tau: replace tau by -tau in the second polynomial
     let v=if qq==0{[x[0]*p(2.),x[1]*p(2.),x[2]*p(2.)]}else{[x[0]-y[0],x[1]+y[1],x[2]-y[2]]};w.push(v);}
   for v in &w{for l in 1..=NH as i64{let (s,co)=(t.sin(2*l*(2*c+1)/2),t.cos(l*(2*c+1)));let m=&mm[l as usize-1];t.ts.push(s*(v[0]*m[0]+v[2]*m[2])+co*(v[1]*m[1]));}}
   let (h3,h5)=(h*h*h/p(12.),h*h*h*h*h/p(80.));for x in &w{for y in &w{t.tw.push(h*x[0]*y[0]+h3*(x[0]*y[2]+x[1]*y[1]+x[2]*y[0])+h5*x[2]*y[2]);}}}
  t}
}
struct Pre{ka:Vec<f64>,g:Vec<I>,sm:Vec<f64>,ta:Vec<f64>,ks:I,mu:[f64;2],d:Vec<f64>,m:Vec<I>,li:I}
fn prep(t:&Tab,y:&[f64],dl:f64)->Pre{
 let ka:Vec<f64>=y[..M].iter().map(|v|v.max(0.)).collect();let la=&y[M..M+NL];let lam:Vec<f64>=(0..NC).map(|c|{let i=c/5;let w=(c%5) as f64/5.+0.1;((la[i]+dl)*(1.-w)+(la[i+1]+dl)*w).max(1e-7)}).collect();   // these doubles are lambda
 let g:Vec<I>=lam.iter().map(|v|p(1.)/p(*v)).collect();let sm=y[M+NL..M+NL+K].iter().map(|v|v.max(0.)).collect();let ta=y[M+NL+K..M+NL+K+KC].iter().map(|v|v.max(0.)).collect();
 let ks=ka.iter().fold(p(0.),|s,v|s+p(*v));let li=lam.iter().fold(p(0.),|s,v|s+p(*v))/p(NC as f64);
 let c:Vec<I>=(0..M).map(|l|(0..M).fold(p(0.),|s,j|s+sc(ka[j],t.cl[l*M+j]))).collect();let mut mu=[y[NY-2].max(0.),y[NY-1].max(0.)];
 for l in 1..=M{let r=q(l as i64,(2*M-l) as i64);let n=if l<=NH{p(2.)*c[l-1]*r*r}else{p(2.)*c[l-1]};mu[l%2]=mu[l%2].max(n.b);}
 let d=(1..=NH).map(|l|(p(mu[l%2])-p(2.)*c[l-1]).a).collect();let m=(0..=M).map(|k|(0..NC).fold(p(0.),|s,i|s+g[i]*t.j[k*NC+i])).collect();Pre{ka,g,sm,ta,ks,mu,d,m,li}}
// signature-preserving preconditioner: W with W*Hmid*W' ~ diag(+-1) from an LDL' factorisation with diagonal pivoting
fn precond(n:usize,h:&[I])->(Vec<f64>,Vec<f64>){
 let mut a:Vec<f64>=h.iter().map(|v|0.5*(v.a+v.b)).collect();let mut w=vec![0.;n*n];for i in 0..n{w[i*n+i]=1.;}let mut pv:Vec<usize>=(0..n).collect();let mut sg=vec![0.;n];
 for k in 0..n{let mut b=k;for i in k..n{if a[pv[i]*n+pv[i]].abs()>a[pv[b]*n+pv[b]].abs(){b=i;}}pv.swap(k,b);let r=pv[k];let d=a[r*n+r];if d==0.{return (w,sg);}
  let ar:Vec<f64>=a[r*n..r*n+n].to_vec();let wr:Vec<f64>=w[r*n..r*n+n].to_vec();
  for &i in &pv[k+1..]{let f=a[i*n+r]/d;if f!=0.{for j in 0..n{a[i*n+j]-=f*ar[j];w[i*n+j]-=f*wr[j];}}}
  let s=d.abs().sqrt();for j in 0..n{w[r*n+j]/=s;}sg[r]=d.signum();}
 (w,sg)}
fn verify(n:usize,h:&[I],w:&[f64],sg:&[f64])->f64{ // upper bound of the row-sum norm of W H W' - J0
 let ha:Vec<f64>=h.iter().map(|v|v.a).collect();let hb:Vec<f64>=h.iter().map(|v|v.b).collect();let mut t=vec![p(0.);n*n];let mut lo=vec![0f64;n];let mut hi=vec![0f64;n];
 for i in 0..n{lo.fill(0.);hi.fill(0.);for k in 0..n{let x=w[i*n+k];if x!=0.{let (qa,qb)=if x>0.{(&ha[k*n..k*n+n],&hb[k*n..k*n+n])}else{(&hb[k*n..k*n+n],&ha[k*n..k*n+n])};for (l,a) in lo.iter_mut().zip(qa){*l=dn(*l+dn(x*a));}for (h,b) in hi.iter_mut().zip(qb){*h=up(*h+up(x*b));}}}for j in 0..n{t[i*n+j]=I{a:lo[j],b:hi[j]};}}
 let mut e=0f64;let mut rows=vec![0f64;n];let mut wt=vec![0f64;n*n];for i in 0..n{for k in 0..n{wt[k*n+i]=w[i*n+k];}}let mut lo=vec![0f64;n];let mut hi=vec![0f64;n];
 for i in 0..n{for j in 0..=i{let z=if i==j{-sg[i]}else{0.};lo[j]=z;hi[j]=z;}for k in 0..n{let (ta,tb)=(t[i*n+k].a,t[i*n+k].b);for ((l,h),x) in lo[..=i].iter_mut().zip(hi[..=i].iter_mut()).zip(&wt[k*n..k*n+i+1]){let (u,v)=(x*ta,x*tb);*l=dn(*l+dn(if u<v{u}else{v}));*h=up(*h+up(if u>v{u}else{v}));}}
  for j in 0..=i{let v=mag(I{a:lo[j],b:hi[j]});rows[i]=up(rows[i]+v);if i!=j{rows[j]=up(rows[j]+v);}}}for v in rows{if !(v<=e){e=v;}}e}
struct Fac{n:usize,h:Vec<I>,w:Vec<f64>,wt:Vec<f64>,sg:Vec<f64>,eps:f64}
fn factor(n:usize,h:Vec<I>,neg:usize)->Option<Fac>{let (w,sg)=precond(n,&h);if sg.iter().any(|v|*v==0.||!v.is_finite()){return None;}let eps=verify(n,&h,&w,&sg);if eps<0.5&&sg.iter().filter(|v|**v<0.).count()==neg{{let mut wt=vec![0f64;n*n];for i in 0..n{for k in 0..n{wt[k*n+i]=w[i*n+k];}}Some(Fac{n,h,w,wt,sg,eps})}}else{None}}
impl Fac{fn quad_lo(&self,x:&[I])->f64{ // lower bound of x' H^{-1} x = z'x + z'e + e'H^{-1}e, e = x - H z
 let n=self.n;let mut s1=vec![0f64;n];for k in 0..n{let xk=0.5*(x[k].a+x[k].b);for (s,w) in s1.iter_mut().zip(&self.wt[k*n..k*n+n]){*s+=w*xk;}}
 let mut z=vec![0f64;n];for i in 0..n{let s=s1[i]*self.sg[i];for (q,w) in z.iter_mut().zip(&self.w[i*n..i*n+n]){*q+=w*s;}}   // z is only an approximation of H^{-1}x
 // e = x - H z (H is symmetric: sum of rows)
 let mut lo:Vec<f64>=x.iter().map(|v|v.a).collect();let mut hi:Vec<f64>=x.iter().map(|v|v.b).collect();
 for k in 0..n{let c= -z[k];for ((l,h),g) in lo.iter_mut().zip(hi.iter_mut()).zip(&self.h[k*n..k*n+n]){let (u,v)=(c*g.a,c*g.b);*l=dn(*l+dn(if u<v{u}else{v}));*h=up(*h+up(if u>v{u}else{v}));}}
 let mut v=p(0.);for i in 0..n{v=v+sc(z[i],x[i])+sc(z[i],I{a:lo[i],b:hi[i]});}
 // r >= |W e|^2
 let mut sa=vec![0f64;n];let mut sb=vec![0f64;n];for k in 0..n{let (ea,eb)=(lo[k],hi[k]);for ((l,h),w) in sa.iter_mut().zip(sb.iter_mut()).zip(&self.wt[k*n..k*n+n]){let (u,v)=(w*ea,w*eb);*l=dn(*l+dn(if u<v{u}else{v}));*h=up(*h+up(if u>v{u}else{v}));}}
 let mut r=0f64;for i in 0..n{let s=mag(I{a:sa[i],b:sb[i]});r=up(r+up(s*s));}dn(v.a-up(r/dn(1.-self.eps)))}}
// lower bound of min_f (certificate without Q) - T sum kappa
fn even(t:&Tab,lo:&[f64],hi:&[f64],ct:&[u64],r:&Pre,tt:f64)->Option<f64>{
 let nb=NH+JI;let mut g0=vec![p(0.);nb*nb];for a in 1..=NH{for b in 1..=NH{g0[(a-1)*nb+b-1]=(r.m[a.abs_diff(b)]+r.m[a+b])*p(0.5);}}
 let mut v0=vec![p(0.);nb];for a in 1..=NH{v0[a-1]=r.m[a];}
 for i in 0..JI{let c0=(JI-1-i)*12;let mut s=p(0.);for c in c0..c0+12{s=s+r.g[c]*t.j[c];}v0[NH+i]=s;g0[(NH+i)*nb+NH+i]=s;for a in 1..=NH{let mut s=p(0.);for c in c0..c0+12{s=s+r.g[c]*t.j[a*NC+c];}g0[(a-1)*nb+NH+i]=s;g0[(NH+i)*nb+a-1]=s;}}
 for a in 0..nb{for b in 0..nb{g0[a*nb+b]=g0[a*nb+b]-v0[a]*v0[b]/r.m[0];}}
 // functionals: rows as sparse lists (index, coefficient); D coefficient (lower bound); linear coefficient
 let mut fu:Vec<Vec<(usize,I)>>=vec![];let mut dd:Vec<f64>=vec![];let mut li:Vec<I>=vec![];for l in 0..NH{fu.push(vec![(l,p(1.))]);dd.push(r.d[l]);li.push(p(0.));}
 let mut k=p(0.);for j in 0..M{let w=if j==0{q(3*M as i64-1,6*M as i64)}else{q((M-j) as i64,2*M as i64)};k=k+sc(r.ka[j],w)-sc(r.ka[j],p(tt));}k=k-r.li*p(0.25)-(p(r.mu[0])+p(r.mu[1]))*p(0.125);
 for i in 0..K{let l=LH(i)-1;let s=p(r.sm[i]);dd[l]=(p(dd[l])+s*p(4.)).a;li[l]=-(s*p(2.)*(p(lo[i])+p(hi[i])));k=k+s*p(lo[i])*p(hi[i]);}
 let side=|i:usize|->(usize,I,I){if i<2*K{let e=i%K;let c=0.5*(lo[e]+hi[e]);let w=up((p(hi[e])-p(c)).b.max((p(c)-p(lo[e])).b));let s=if i<K{1.}else{-1.};(LH(e)-1,p(2.*s)/p(w),p(1.)-p(s)*p(c)/p(w))}else{let e=i-2*K;(NH+e%JI,p(if e<JI{2.*JI as f64}else{-2.*JI as f64}),p(1.))}};
 let cs=q(3,100);for i in 0..KC{if r.ta[i]==0.{continue;}let ((a,x,bx),(b,y,by))=(side(ct[2*i] as usize),side(ct[2*i+1] as usize));let tau=(p(r.ta[i])*cs*cs).a;   // any tau>=0 is allowed; use this double
  for sg in [1.,-1.]{let be=(bx+p(sg)*by)*p(0.5);let f=if a==b{vec![(a,(x+p(sg)*y)*p(0.5))]}else{vec![(a,x*p(0.5)),(b,p(sg)*y*p(0.5))]};let d= -sg*tau;fu.push(f);dd.push(d);li.push(p(2.*d)*be);k=k+p(d)*be*be;}}
 let n=dd.len();for v in dd.iter_mut(){if v.abs()<1e-10{*v= -1e-10;}}      // lowering a coefficient keeps a lower bound (|v|<1e-10 -> -1e-10)
 // products with |d|<1e-10 and d<0 are lowered too; d>0 products lowered: also fine
 let qs:Vec<f64>=dd.iter().map(|v|v.abs().sqrt()).collect();let mut h=vec![p(0.);n*n];
 for i in 0..n{for j in 0..=i{let mut s=p(0.);for &(a,x) in &fu[i]{for &(b,y) in &fu[j]{s=s+x*y*g0[a*nb+b];}}s=s*p(qs[i])*p(qs[j]);if i==j{s=s+p(qs[i])*p(qs[i])/p(dd[i]);}h[i*n+j]=s;h[j*n+i]=s;}}
 let f=factor(n,h,dd.iter().filter(|v|**v<0.).count())?;let x:Vec<I>=(0..n).map(|i|li[i]*p(qs[i])/p(dd[i])).collect();for i in 0..n{k=k-li[i]*li[i]/p(dd[i])*p(0.25);}Some(dn(k.a+dn(0.25*f.quad_lo(&x))))}
fn gram(t:&Tab,r:&Pre)->Vec<I>{
 let n=NH+HF;let mut g=vec![p(0.);n*n];for x in 1..=NH{for y in 1..=NH{g[(x-1)*n+y-1]=(r.m[x.abs_diff(y)]-r.m[x+y])*p(0.5);}}
 for a in 0..HF{let mut s=vec![p(0.);NH];let mut w=vec![p(0.);HF];for c in 0..NC{let gc=r.g[c];let u=&t.ts[(c*HF+a)*NH..(c*HF+a+1)*NH];for l in 0..NH{s[l]=s[l]+gc*u[l];}let u=&t.tw[(c*HF+a)*HF..(c*HF+a+1)*HF];if u[a].b>0.{for l in 0..=a{w[l]=w[l]+gc*u[l];}}}
  for l in 0..NH{g[(NH+a)*n+l]=s[l];g[l*n+NH+a]=s[l];}for l in 0..=a{g[(NH+a)*n+NH+l]=w[l];g[(NH+l)*n+NH+a]=w[l];}}
 g}
fn odd(g:&[I],b:&[f64],r:&Pre)->(Vec<f64>,Option<Fac>){
 let n=NH+HF;let mut d=r.d.clone();for i in 0..HF{let s=if i==0||i==M/2{p(r.ka[i])}else{p(r.ka[i])+p(r.ka[M-i])};d.push((s/p(b[i])).a);}for v in d.iter_mut(){if v.abs()<1e-12{*v= -1e-12;}}
 let qs:Vec<f64>=d.iter().map(|v|v.abs().sqrt()).collect();let mut h=vec![p(0.);n*n];for i in 0..n{for j in 0..=i{let mut s=g[i*n+j]*p(qs[i])*p(qs[j]);if i==j{s=s+p(qs[i])*p(qs[i])/p(d[i]);}h[i*n+j]=s;h[j*n+i]=s;}}let f=factor(n,h,d.iter().filter(|v|**v<0.).count());(qs,f)}
fn leaf(t:&Tab,lo:&[f64],hi:&[f64],b:&[f64],ct:&[u64],y:&[f64],tt:f64)->Option<f64>{for dl in [0.,5e-7,2e-6,6e-6,1.5e-5,4e-5]{let r=prep(t,y,dl);if let Some(v)=even(t,lo,hi,ct,&r,tt){if v>0.&&odd(&gram(t,&r),b,&r).1.is_some(){return Some(v/r.ks.b);}}}None}
fn improve(t:&Tab,lo:&[f64],hi:&[f64],b0:&[f64],ct:&[u64],y:&[f64],b1:&[f64],tt:f64)->bool{
 let mut b=b0.to_vec();let done=|b:&[f64]|b.iter().zip(b1).all(|(x,y)|x<=y);if done(&b){return true;}
 for (dl,stop) in [(1e-4,1e-2),(2e-5,1e-2),(1e-5,1e-3),(5e-5,1e-3),(1e-4,1e-4),(3e-4,1e-4),(1e-3,1e-4),(1e-5,1e-7),(2e-5,1e-7),(5e-5,1e-7),(1e-4,1e-7),(3e-4,1e-7),(1e-3,1e-7),(3e-3,1e-7),(1e-2,1e-7),(1e-5,1e-7),(2e-5,1e-7),(5e-5,1e-7),(1e-4,1e-7)]{let r=prep(t,y,dl);let v=match even(t,lo,hi,ct,&r,tt){Some(v)=>v,None=>continue};let gp=(-v).max(0.);let g=gram(t,&r);
  for _ in 0..80{let (qs,f)=odd(&g,&b,&r);let f=match f{Some(f)=>f,None=>break};let n=f.n;let mut nb=b.clone();
   for i in 0..HF{let x:Vec<I>=(0..n).map(|k|g[k*n+NH+i]*p(qs[k])).collect();let w=up(g[(NH+i)*n+NH+i].b-f.quad_lo(&x)).max(0.);nb[i]=nb[i].min(up(up(gp*w).sqrt()));}
   let c=nb.clone();for i in 0..HF{for j in 0..HF{nb[i]=nb[i].min(up(c[j]+q(i.abs_diff(j) as i64,M as i64).b));}}let ch=(0..HF).map(|i|b[i]-nb[i]).fold(0.,f64::max);b=nb;if done(&b){return true;}if ch<=stop*b.iter().cloned().fold(0.,f64::max){break;}}}
 false}
enum Rec{Imp{y:Vec<f64>,ct:Vec<u64>,b1:Vec<f64>},Leaf{y:Vec<f64>,ct:Vec<u64>},Big{l:Vec<f64>,u:Vec<f64>,b:Vec<f64>},Spl{j:usize,a:u64,b:u64,cut:f64}}
// CACHE=file (environment): checks that passed are appended to the file (128-bit FNV-1a hash of ALL inputs of the check, and the margin) and not repeated in a later run
fn fnv(p:&[&[f64]],c:&[u64],k:u64)->u128{let mut h=0x6c62272e07bb014262b821756295c58du128;let mut f=|v:u64|for b in v.to_le_bytes(){h=(h^b as u128).wrapping_mul(0x0000000001000000000000000000013Bu128);};f(k);for a in p{f(a.len() as u64);for x in a.iter(){f(x.to_bits());}}for x in c{f(*x);}h}
struct Ca{old:std::collections::HashMap<u128,f64>,f:Option<Mutex<std::fs::File>>}
impl Ca{fn new()->Ca{let mut old=std::collections::HashMap::new();let f=std::env::var("CACHE").ok().map(|p|{if let Ok(s)=std::fs::read_to_string(&p){for l in s.split_inclusive('\n').filter(|l|l.ends_with('\n')){let mut w=l.split_whitespace();if let (Some(a),Some(b))=(w.next(),w.next()){if let (Ok(a),Ok(b))=(u128::from_str_radix(a,16),b.parse()){old.insert(a,b);}}}}Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(p).unwrap())});if f.is_some(){println!("cache: {} checks passed in earlier runs",old.len());}Ca{old,f}}
 fn put(&self,h:u128,v:f64){if let Some(f)=&self.f{use std::io::Write;f.lock().unwrap().write_all(format!("{:032x} {:e}\n",h,v).as_bytes()).unwrap();}}}
fn main(){
 let a:Vec<String>=std::env::args().collect();let tt:f64=a[2].parse::<f64>().unwrap().next_up();println!("T = {:.20}",tt);// the double above, so that T is not below the decimal number
 let th:usize=a[3].parse().unwrap();let cap:usize=a.get(4).map_or(usize::MAX,|v|v.parse().unwrap());let t0=std::time::Instant::now();
 let by=std::fs::read(&a[1]).unwrap();let mut o=0;let mut u=||{let v=u64::from_le_bytes(by[o..o+8].try_into().unwrap());o+=8;v};let n=u() as usize;assert_eq!(u() as usize,KC);
 let mut m:std::collections::HashMap<u64,Vec<Rec>>=Default::default();for _ in 0..n{let id=u();let k=u();let r=if k==2{let j=u() as usize;let (a,b)=(u(),u());Rec::Spl{j,a,b,cut:f64::from_bits(u())}}else if k==3{let mut f=|n:usize|->Vec<f64>{(0..n).map(|_|f64::from_bits(u())).collect()};Rec::Big{l:f(K),u:f(K),b:f(HF)}}else{let y:Vec<f64>=(0..NY).map(|_|f64::from_bits(u())).collect();assert!(y.iter().all(|v|v.is_finite()));let ct:Vec<u64>=(0..2*KC).map(|_|u()).collect();assert!(ct.iter().all(|v|*v<176));let mut f=|n:usize|->Vec<f64>{(0..n).map(|_|f64::from_bits(u())).collect()};if k==0{Rec::Imp{y,ct,b1:f(HF)}}else{Rec::Leaf{y,ct}}};m.entry(id).or_default().push(r);}
 // walk from the root box |U_l|<=2/pi, U_2>=0, |D_i|<=max(i/240,1/720)
 let h=(p(2.)/pi()).b;let mut l0=vec![-h;K];l0[0]=0.;let b0:Vec<f64>=(0..HF).map(|i|q(i as i64,M as i64).b.max(q(1,3*M as i64).b)).collect();let mut st=vec![(0u64,l0,vec![h;K],b0)];
 struct Job{l:Vec<f64>,u:Vec<f64>,b:Vec<f64>,w:(u64,usize)}let mut jobs=vec![];let (mut open,mut bad,mut leaves,mut seen)=(0,0,0,0usize);
 while let Some((id,l,u_,mut b))=st.pop(){let rs=match m.get(&id){Some(r)=>r,None=>{open+=1;continue}};seen+=rs.len();let mut fin=0;
  for (i,r) in rs.iter().enumerate(){match r{
   Rec::Imp{b1,..}=>{if fin>0{bad+=1;continue;}if b1.iter().zip(&b).any(|(x,y)|x<y){jobs.push(Job{l:l.clone(),u:u_.clone(),b:b.clone(),w:(id,i)});for k in 0..HF{b[k]=b[k].min(b1[k]);}}}
   Rec::Leaf{..}=>{fin+=1;leaves+=1;jobs.push(Job{l:l.clone(),u:u_.clone(),b:b.clone(),w:(id,i)});}
   Rec::Big{l:x,u:y,b:c}=>{let inside=x.iter().zip(&l).all(|(p,q)|p<=q)&&y.iter().zip(&u_).all(|(p,q)|p>=q)&&c.iter().zip(&b).all(|(p,q)|p>=q);   // the leaf just before is excluded together with this larger box
     match jobs.last_mut(){Some(j) if inside&&fin==1&&i>0&&j.w==(id,i-1)=>{j.l=x.clone();j.u=y.clone();j.b=c.clone();}_=>bad+=1}}
   Rec::Spl{j,a,b:bb,cut}=>{fin+=1;if !(l[*j]<=*cut&&*cut<=u_[*j]){bad+=1;}let (mut x,mut y)=(u_.clone(),l.clone());x[*j]=*cut;y[*j]=*cut;st.push((*a,l.clone(),x,b.clone()));st.push((*bb,y,u_.clone(),b.clone()));}}}
  if fin==0{open+=1;}if fin>1{bad+=1;}}
 println!("records {} visited {} leaves {} open {} problems {} checks {}",n,seen,leaves,open,bad,jobs.len());
 if cap<jobs.len(){let mut s=12345u64;for i in (1..jobs.len()).rev(){s=s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);jobs.swap(i,(s>>33) as usize%(i+1));}jobs.truncate(cap);}
 let tab=Arc::new(Tab::new());println!("tables {:.1}s",t0.elapsed().as_secs_f64());let ca=Ca::new();let nx=AtomicUsize::new(0);let out=Mutex::new((0usize,0usize,vec![],f64::MAX));
 std::thread::scope(|s|{for _ in 0..th{s.spawn(||{loop{let i=nx.fetch_add(1,Ordering::Relaxed);if i>=jobs.len(){break;}let j=&jobs[i];
  match &m[&j.w.0][j.w.1]{Rec::Leaf{y,ct,..}=>{let h=fnv(&[&j.l,&j.u,&j.b,y,&[tt]],ct,1);let v=ca.old.get(&h).copied().or_else(||{let v=leaf(&tab,&j.l,&j.u,&j.b,ct,y,tt);if let Some(x)=v{ca.put(h,x);}v});let mut o=out.lock().unwrap();o.0+=1;match v{Some(v)=>{o.3=o.3.min(v);if cap<30{println!("leaf {} V-T >= {:.6e}",j.w.0,v);}},None=>o.2.push(("leaf",j.w.0))}},
   Rec::Imp{y,ct,b1,..}=>{let h=fnv(&[&j.l,&j.u,&j.b,y,b1,&[tt]],ct,0);let v=ca.old.contains_key(&h)||{let v=improve(&tab,&j.l,&j.u,&j.b,ct,y,b1,tt);if v{ca.put(h,0.);}v};if !v{println!("FAILED imp {}",j.w.0);}let mut o=out.lock().unwrap();o.1+=1;if !v{o.2.push(("imp",j.w.0));}},_=>unreachable!()}}});}});
 let o=out.into_inner().unwrap();println!("leaves checked {} improvements checked {} failed {} {:?} smallest V-T {:.3e} time {:.0}s",o.0,o.1,o.2.len(),&o.2[..o.2.len().min(12)],o.3,t0.elapsed().as_secs_f64());
 println!("{}",if open==0&&bad==0&&o.2.is_empty()&&cap==usize::MAX&&seen==n{"ALL PROVEN"}else{"not complete"});}
