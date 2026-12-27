// Port of ver3.py to double-double arithmetic (about 32 digits; rounding errors are not bounded formally). Formulas as in ver3.py, not as in main.rs:
// integrals of tent*sine by parts from the left end of the cell, plain Gaussian elimination without pivoting, signs of the pivots, value from the last Schur complement.
// usage: dd tree.bin T threads [max checks]
use std::ops::*;use std::sync::{atomic::{AtomicUsize,Ordering},Mutex};
#[derive(Clone,Copy,Debug)] struct D{h:f64,l:f64}
#[inline(always)] fn qs(a:f64,b:f64)->D{let h=a+b;D{h,l:b-(h-a)}} #[inline(always)] fn ts(a:f64,b:f64)->D{let h=a+b;let v=h-a;D{h,l:(a-(h-v))+(b-v)}} #[inline(always)] fn tp(a:f64,b:f64)->D{let h=a*b;D{h,l:a.mul_add(b,-h)}}
impl Add for D{type Output=D;#[inline(always)]fn add(self,o:D)->D{let s=ts(self.h,o.h);let t=ts(self.l,o.l);let a=qs(s.h,s.l+t.h);qs(a.h,a.l+t.l)}}
impl Neg for D{type Output=D;#[inline(always)]fn neg(self)->D{D{h:-self.h,l:-self.l}}}
impl Sub for D{type Output=D;#[inline(always)]fn sub(self,o:D)->D{self+(-o)}}
impl Mul for D{type Output=D;#[inline(always)]fn mul(self,o:D)->D{let q=tp(self.h,o.h);qs(q.h,q.l+(self.h*o.l+self.l*o.h))}}
impl Div for D{type Output=D;fn div(self,o:D)->D{let a=self.h/o.h;let r=self-o*d(a);let b=r.h/o.h;let r=r-o*d(b);let c=r.h/o.h;let s=qs(a,b);s+d(c)}}
#[inline(always)] fn d(x:f64)->D{D{h:x,l:0.}} fn q(a:i64,b:i64)->D{d(a as f64)/d(b as f64)} fn mx(a:D,b:D)->D{if (a-b).h>=0.{a}else{b}} fn mn(a:D,b:D)->D{if (a-b).h<=0.{a}else{b}}
fn sqrt(x:D)->D{if x.h<=0.{return d(0.);}let a=x.h.sqrt();let r=x-tp(a,a);qs(a,r.h/(2.*a))}
const PI:D=D{h:3.141592653589793,l:1.2246467991473532e-16};const Z:D=D{h:0.,l:0.};
const M:usize=240;const N:usize=120;const NL:usize=97;const NY:usize=M+NL+K+KC+2;const NC:usize=480;const K:usize=48;const KC:usize=60;const JI:usize=40;const HF:usize=121;
struct T{cosi:Vec<D>,sini:Vec<D>,cl:Vec<D>,wp:Vec<[D;3]>,ts:Vec<D>,tw:Vec<D>}
fn taylor(x:D,k0:i64)->D{let mut t=if k0==0{d(1.)}else{x};let mut s=t;let mut k=k0;while k<44{t=-(t*x*x)/d(((k+1)*(k+2)) as f64);k+=2;s=s+t;}s}
fn cdf(n:i64)->[D;3]{if n< -8{[Z;3]}else if n>=8{[d(1.),Z,Z]}else if n<0{let a=q(8+n,8);[a*a*d(0.5),a,d(0.5)]}else{let a=q(8-n,8);[d(1.)-a*a*d(0.5),a,d(-0.5)]}}
fn wpoly(qq:i64,c:i64)->[D;3]{let p=cdf(2*c-8*(120-qq));let a=[p[0],p[1]*d(120.),p[2]*d(14400.)];if qq==0{return [a[0]*d(2.),a[1]*d(2.),a[2]*d(2.)];}
 let r=cdf(-2*c-2-8*(120-qq));let e=q(1,4);let b=[r[0]+r[1]*e+r[2]*e*e,-(d(120.)*(r[1]+d(2.)*r[2]*e)),r[2]*d(14400.)];[a[0]-b[0],a[1]-b[1],a[2]-b[2]]}
fn tables()->T{
 let mut sn=vec![Z;3840];for i in 0..=960usize{let v=if i==960{d(1.)}else if i<=480{taylor(PI*q(i as i64,1920),1)}else{taylor(PI*q(960-i as i64,1920),0)};sn[i]=v;sn[1920-i]=v;sn[1920+i]=-v;if i>0{sn[3840-i]=-v;}}sn[1920]=Z;
 let s=|i:i64|sn[i.rem_euclid(3840) as usize];let c=|i:i64|sn[(i+960).rem_euclid(3840) as usize];let h=q(1,480);let mut t=T{cosi:vec![],sini:vec![],cl:vec![],wp:vec![],ts:vec![],tw:vec![]};
 for k in 0..=2*N as i64{for e in 0..480i64{t.cosi.push(if k==0{h}else{d(2.)*(s(2*k*(e+1))-s(2*k*e))/(PI*d(k as f64))});}}
 for l in 1..=N as i64{for e in 0..480i64{t.sini.push(d(2.)*(c(2*l*e)-c(2*l*(e+1)))/(PI*d(l as f64)));}}
 for l in 1..=M as i64{let x=PI*q(l,2*M as i64);let v=s(4*l)/x;for j in 0..M as i64{t.cl.push(v*v*c(8*l*j));}}
 for e in 0..480i64{for qq in 0..HF as i64{t.wp.push(wpoly(qq,e));}}
 for e in 0..480usize{for qq in 0..HF{let p=t.wp[e*HF+qq];for l in 1..=N as i64{let w=PI*d(l as f64)*d(0.5);let e=e as i64;let (s1,s0,c1,c0)=(s(2*l*(e+1)),s(2*l*e),c(2*l*(e+1)),c(2*l*e));let f1=p[0]+p[1]*h+p[2]*h*h;let d1=p[1]+d(2.)*p[2]*h;t.ts.push((p[0]*c0-f1*c1)/w+(d1*s1-p[1]*s0)/(w*w)+d(2.)*p[2]*(c1-c0)/(w*w*w));}}
  for a in 0..HF{for b in 0..HF{let (x,y)=(t.wp[e*HF+a],t.wp[e*HF+b]);let mut v=Z;let mut hp=[h;6];for i in 1..6{hp[i]=hp[i-1]*h;}for i in 0..3{for j in 0..3{v=v+x[i]*y[j]*hp[i+j]/d((i+j+1) as f64);}}t.tw.push(v);}}}
 t}
struct P{ka:Vec<D>,g:Vec<D>,li:D,sm:Vec<D>,ta:Vec<D>,mu:[D;2],d:Vec<D>,m:Vec<D>,ks:D}
fn prep(t:&T,y:&[f64],dl:D)->P{
 let nn=|x:f64|d(x.max(0.));let ka:Vec<D>=y[..M].iter().map(|v|nn(*v)).collect();let la=&y[M..M+NL];let mut li=Z;let mut g=vec![];for c in 0..NC{let i=c/5;let w=q(2*(c%5) as i64+1,10);let v=mx((d(la[i])+dl)*(d(1.)-w)+(d(la[i+1])+dl)*w,q(1,10000000));li=li+v;g.push(d(1.)/v);}
 let sm=y[M+NL..M+NL+K].iter().map(|v|nn(*v)).collect();let ta=y[M+NL+K..M+NL+K+KC].iter().map(|v|nn(*v)).collect();let c:Vec<D>=(0..M).map(|l|(0..M).fold(Z,|s,j|s+ka[j]*t.cl[l*M+j])).collect();let mut mu=[nn(y[NY-2]),nn(y[NY-1])];let tiny=d(1e-28);
 for l in 1..=M{let r=if l<=N{q(l as i64,(2*M-l) as i64)}else{d(1.)};mu[l%2]=mx(mu[l%2],d(2.)*c[l-1]*r*r+tiny);}
 let dd=(1..=N).map(|l|mu[l%2]-d(2.)*c[l-1]).collect();let m=(0..=M).map(|k|(0..NC).fold(Z,|s,e|s+g[e]*t.cosi[k*NC+e])).collect();let ks=ka.iter().fold(Z,|s,v|s+*v);P{ka,g,li:li/d(480.),sm,ta,mu,d:dd,m,ks}}
fn elim(a:&mut Vec<Vec<D>>,n:usize)->Option<usize>{let m=a.len();let mut neg=0;for k in 0..n{let p=a[k][k];if !(p.h.abs()>=1e-18){return None;}if p.h<0.{neg+=1;}let col:Vec<D>=(0..m).map(|i|if i>k{a[i][k]}else{Z}).collect();for i in k+1..m{if col[i].h==0.{continue;}let f=col[i]/p;let r=&mut a[i];for j in k+1..=i{r[j]=r[j]-f*col[j];}}}Some(neg)}
fn even(t:&T,lo:&[f64],up:&[f64],ct:&[usize],p:&P,tt:D)->Option<D>{
 let nb=N+JI;let mut g=vec![vec![Z;nb];nb];let mut v0=vec![Z;nb];for a in 0..N{v0[a]=p.m[a+1];for b in 0..N{g[a][b]=(p.m[a.abs_diff(b)]+p.m[a+b+2])*d(0.5);}}
 for i in 0..JI{let r=(JI-1-i)*12..(JI-i)*12;let s=r.clone().fold(Z,|s,e|s+p.g[e]*t.cosi[e]);v0[N+i]=s;g[N+i][N+i]=s;for a in 0..N{let s=r.clone().fold(Z,|s,e|s+p.g[e]*t.cosi[(a+1)*NC+e]);g[a][N+i]=s;g[N+i][a]=s;}}
 for a in 0..nb{for b in 0..nb{g[a][b]=g[a][b]-v0[a]*v0[b]/p.m[0];}}
 let lx=|i:usize|if i==0{1}else if i==1{0}else{i};let mut k=-(p.li*d(0.25))-(p.mu[0]+p.mu[1])*d(0.125);for j in 0..M{k=k+p.ka[j]*(if j==0{q(3*M as i64-1,6*M as i64)}else{q((M-j) as i64,2*M as i64)}-tt);}
 let mut f:Vec<Vec<(usize,D)>>=(0..N).map(|l|vec![(l,d(1.))]).collect();let mut dd=p.d.clone();let mut li=vec![Z;N];for i in 0..K{let l=lx(i);dd[l]=dd[l]+d(4.)*p.sm[i];li[l]=-(d(2.)*p.sm[i]*ts(lo[i],up[i]));k=k+p.sm[i]*tp(lo[i],up[i]);}
 let side=|i:usize|->(usize,D,D){if i<2*K{let e=i%K;let s=d(if i<K{1.}else{-1.});let c=ts(lo[e],up[e])*d(0.5);let w=ts(up[e],-lo[e])*d(0.5);(lx(e),d(2.)*s/w,d(1.)-s*c/w)}else{let e=i-2*K;(N+e%JI,d(if e<JI{80.}else{-80.}),d(1.))}};
 for r in 0..KC{let ta=p.ta[r]*q(9,10000);if ta.h<1e-24{continue;}let ((a,x,pp),(b,z,qq))=(side(ct[2*r]),side(ct[2*r+1]));for s in [1.,-1.]{let be=(pp+d(s)*qq)*d(0.5);f.push(if a==b{vec![(a,x*d(0.5)+d(s*0.5)*z)]}else{vec![(a,x*d(0.5)),(b,d(s*0.5)*z)]});let e=d(-s)*ta;dd.push(e);li.push(d(2.)*e*be);k=k+e*be*be;}}
 let n=dd.len();for v in dd.iter_mut(){if v.h.abs()<1e-10{*v=d(-1e-10);}}let mut a:Vec<Vec<D>>=(0..n).map(|i|(0..=i).map(|j|{let mut s=Z;for &(u,x) in &f[i]{for &(v,z) in &f[j]{s=s+x*z*g[u][v];}}s}).collect()).collect();
 for i in 0..n{a[i][i]=a[i][i]+d(1.)/dd[i];k=k-li[i]*li[i]/dd[i]*d(0.25);}let mut last:Vec<D>=(0..n).map(|i|li[i]/dd[i]).collect();last.push(Z);a.push(last);if elim(&mut a,n)?!=dd.iter().filter(|v|v.h<0.).count(){return None;}Some(k-a[n][n]*d(0.25))}
fn gram(t:&T,p:&P)->Vec<Vec<D>>{
 let mut a:Vec<Vec<D>>=(0..N).map(|x|(0..=x).map(|y|(p.m[x-y]-p.m[x+y+2])*d(0.5)).collect()).collect();for _ in 0..HF{a.push(vec![Z;N]);}for i in 0..HF{a[N+i].resize(N+i+1,Z);}
 for e in 0..NC{let g=p.g[e];for i in 0..HF{let w=t.wp[e*HF+i];if w[0].h==0.&&w[1].h==0.&&w[2].h==0.{continue;}let flat=w[1].h==0.&&w[2].h==0.;let r=&mut a[N+i];if flat{for l in 0..N{r[l]=r[l]+g*w[0]*t.sini[l*NC+e];}}else{for l in 0..N{r[l]=r[l]+g*t.ts[(e*HF+i)*N+l];}}for j in 0..=i{r[N+j]=r[N+j]+g*t.tw[(e*HF+i)*HF+j];}}}a}
fn odd(b:&[D],p:&P,g:&Vec<Vec<D>>,border:bool)->Option<Vec<D>>{
 let n=N+HF;let mut dd=p.d.clone();for i in 0..HF{dd.push(if i==0||i==M/2{p.ka[i]}else{p.ka[i]+p.ka[M-i]}/b[i]);}for v in dd.iter_mut(){if v.h.abs()<1e-12{*v=d(-1e-12);}}let mut a=g.clone();
 for i in 0..n{a[i][i]=a[i][i]+d(1.)/dd[i];}if border{for i in 0..HF{let mut r:Vec<D>=(0..n).map(|k|if k<=N+i{g[N+i][k]}else{g[k][N+i]}).collect();r.resize(n+1+i,Z);r[n+i]=g[N+i][N+i];a.push(r);}
  // only the diagonal of the border block is needed; eliminate border rows separately
 }
 let m=a.len();let mut neg=0;for k in 0..n{let pv=a[k][k];if !(pv.h.abs()>=1e-18){return None;}if pv.h<0.{neg+=1;}let col:Vec<D>=(0..n).map(|i|if i>k{a[i][k]}else{Z}).collect();for i in k+1..m{let x=a[i][k];let f=x/pv;let r=&mut a[i];if i<n{for j in k+1..=i{r[j]=r[j]-f*col[j];}}else{for j in k+1..n{r[j]=r[j]-f*col[j];}r[i]=r[i]-f*x;}}}
 if neg!=dd.iter().filter(|v|v.h<0.).count(){return None;}Some((n..m).map(|i|a[i][i]).collect())}
fn leaf(t:&T,j:&Job,ct:&[usize],y:&[f64],tt:D)->Option<f64>{for dl in [Z,q(1,2000000),q(1,500000),q(1,150000),q(1,60000),q(1,25000)]{let p=prep(t,y,dl);if let Some(v)=even(t,&j.l,&j.u,ct,&p,tt){if v.h>1e-20{let b:Vec<D>=j.b.iter().map(|v|d(*v)).collect();if odd(&b,&p,&gram(t,&p),false).is_some(){return Some((v/p.ks).h);}}}}None}
fn improve(t:&T,jb:&Job,ct:&[usize],y:&[f64],b1:&[f64],tt:D)->bool{
 let mut b:Vec<D>=jb.b.iter().map(|v|d(*v)).collect();let done=|b:&[D]|b.iter().zip(b1).all(|(x,z)|(*x-d(*z)).h<=0.);if done(&b){return true;}
 let l=[(1,10000),(1,50000),(1,100000),(1,20000),(3,10000),(1,1000),(3,1000),(1,100)];
 for turn in 0..4{for e in &l[..if turn==0{4}else{8}]{let p=prep(t,y,q(e.0,e.1));let v=match even(t,&jb.l,&jb.u,ct,&p,tt){Some(v)=>v,None=>continue};let gp=mx(Z,-v)+d(1e-28);let g=gram(t,&p);
  for _ in 0..80{let w=match odd(&b,&p,&g,true){Some(w)=>w,None=>break};let r:Vec<D>=(0..HF).map(|i|mn(b[i],sqrt(gp*(mx(w[i],Z)+d(1e-28)))*(d(1.)+d(1e-28)))).collect();let mut ch=0f64;let mut big=0f64;let mut nb=b.clone();for i in 0..HF{for j in 0..HF{nb[i]=mn(nb[i],r[j]+q(i.abs_diff(j) as i64,M as i64)+d(1e-30));}ch=ch.max((b[i]-nb[i]).h);big=big.max(nb[i].h);}b=nb;if done(&b){return true;}if ch<=big*[1e-3,1e-5,1e-7,1e-8][turn]{break;}}}}
 false}
// CACHE=file (environment): checks that passed are appended to the file (128-bit FNV-1a hash of ALL inputs of the check, and the margin) and not repeated in a later run
fn fnv(p:&[&[f64]],c:&[usize],k:u64)->u128{let mut h=0x6c62272e07bb014262b821756295c58du128;let mut f=|v:u64|for b in v.to_le_bytes(){h=(h^b as u128).wrapping_mul(0x0000000001000000000000000000013Bu128);};f(k);for a in p{f(a.len() as u64);for x in a.iter(){f(x.to_bits());}}for x in c{f(*x as u64);}h}
struct Ca{old:std::collections::HashMap<u128,f64>,f:Option<Mutex<std::fs::File>>}
impl Ca{fn new()->Ca{let mut old=std::collections::HashMap::new();let f=std::env::var("CACHE").ok().map(|p|{if let Ok(s)=std::fs::read_to_string(&p){for l in s.split_inclusive('\n').filter(|l|l.ends_with('\n')){let mut w=l.split_whitespace();if let (Some(a),Some(b))=(w.next(),w.next()){if let (Ok(a),Ok(b))=(u128::from_str_radix(a,16),b.parse()){old.insert(a,b);}}}}Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(p).unwrap())});if f.is_some(){println!("cache: {} checks passed in earlier runs",old.len());}Ca{old,f}}
 fn put(&self,h:u128,v:f64){if let Some(f)=&self.f{use std::io::Write;f.lock().unwrap().write_all(format!("{:032x} {:e}\n",h,v).as_bytes()).unwrap();}}}
struct Job{l:Vec<f64>,u:Vec<f64>,b:Vec<f64>,r:usize}
enum R{Imp(Vec<f64>,Vec<usize>,Vec<f64>),Leaf(Vec<f64>,Vec<usize>),Spl(usize,u64,u64,f64),Big(Vec<f64>,Vec<f64>,Vec<f64>)}
fn main(){
 let a:Vec<String>=std::env::args().collect();let tt={let (w,s)=a[2].split_once('.').expect("T must look like 0.38075");assert!((w==""||w=="0")&&s.len()<16&&s.bytes().all(|c|c.is_ascii_digit()));d(s.parse::<u64>().unwrap() as f64)/d(10f64.powi(s.len() as i32))};println!("T = {:.17}",tt.h);assert!(tt.h>0.3&&tt.h<0.5);let th:usize=a[3].parse().unwrap();let cap:usize=a.get(4).map_or(usize::MAX,|v|v.parse().unwrap());let t0=std::time::Instant::now();
 let by=std::fs::read(&a[1]).unwrap();let mut o=0;let mut w=||{let v=u64::from_le_bytes(by[o..o+8].try_into().unwrap());o+=8;v};let n=w() as usize;assert!(w()==KC as u64);let mut rec=vec![];let mut at:std::collections::HashMap<u64,Vec<usize>>=Default::default();
 for i in 0..n{let id=w();let k=w();at.entry(id).or_default().push(i);let mut f=|n:usize|->Vec<f64>{(0..n).map(|_|{let v=f64::from_bits(w());assert!(v.is_finite());v}).collect()};
  rec.push(match k{0|1=>{let y=f(NY);let ct:Vec<usize>=(0..2*KC).map(|_|w() as usize).collect();assert!(ct.iter().all(|v|*v<176));if k==0{let b:Vec<f64>=(0..HF).map(|_|f64::from_bits(w())).collect();assert!(b.iter().all(|v|*v>0.));R::Imp(y,ct,b)}else{R::Leaf(y,ct)}}2=>{let j=w() as usize;let (a,b)=(w(),w());R::Spl(j,a,b,f64::from_bits(w()))}3=>{let l=f(K);let u=f(K);R::Big(l,u,f(HF))}_=>panic!()});}
 let h=(2./std::f64::consts::PI).next_up().next_up();let mut l0=vec![-h;K];l0[0]=0.;let mut st=vec![(0u64,l0,vec![h;K],(0..HF).map(|i|(i as f64/M as f64).max(1./(3*M) as f64).next_up()).collect::<Vec<f64>>())];let mut jobs:Vec<Job>=vec![];let (mut open,mut bad,mut seen,mut leaves)=(0,0,0,0);
 while let Some((id,l,u,mut b))=st.pop(){let v=match at.remove(&id){Some(v)=>v,None=>{open+=1;continue}};seen+=v.len();let mut end=0;let mut lf=usize::MAX;
  for &i in &v{match &rec[i]{R::Imp(_,_,b1)=>{if end>0{bad+=1;}if b.iter().zip(b1).any(|(x,z)|z<x){jobs.push(Job{l:l.clone(),u:u.clone(),b:b.clone(),r:i});for (x,z) in b.iter_mut().zip(b1){*x=x.min(*z);}}}
   R::Leaf(..)=>{end+=1;leaves+=1;lf=jobs.len();jobs.push(Job{l:l.clone(),u:u.clone(),b:b.clone(),r:i});}
   R::Spl(j,p,q,c)=>{end+=1;if !(l[*j]<=*c&&*c<=u[*j]){bad+=1;}let (mut x,mut y)=(u.clone(),l.clone());x[*j]=*c;y[*j]=*c;st.push((*p,l.clone(),x,b.clone()));st.push((*q,y,u.clone(),b.clone()));}
   R::Big(x,y,c)=>{if lf<jobs.len()&&(0..K).all(|k|x[k]<=l[k]&&y[k]>=u[k])&&(0..HF).all(|k|c[k]>=b[k]){jobs[lf]=Job{l:x.clone(),u:y.clone(),b:c.clone(),r:jobs[lf].r};}else{bad+=1;}}}}
  if end==0{open+=1;}if end>1{bad+=1;}}
 println!("records {} visited {} leaves {} open {} problems {} checks {}",n,seen,leaves,open,bad,jobs.len());
 if cap<jobs.len(){let mut s=777u64;for i in (1..jobs.len()).rev(){s=s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);jobs.swap(i,(s>>33) as usize%(i+1));}jobs.truncate(cap);}
 let tb=tables();println!("tables {:.1}s",t0.elapsed().as_secs_f64());let ca=Ca::new();let nx=AtomicUsize::new(0);let out=Mutex::new((0,0,vec![],f64::MAX));
 std::thread::scope(|s|{for _ in 0..th{s.spawn(||loop{let i=nx.fetch_add(1,Ordering::Relaxed);if i>=jobs.len(){break;}let j=&jobs[i];match &rec[j.r]{
  R::Leaf(y,ct)=>{let h=fnv(&[&j.l,&j.u,&j.b,y,&[tt.h,tt.l]],ct,1);let v=ca.old.get(&h).copied().or_else(||{let v=leaf(&tb,j,ct,y,tt);if let Some(x)=v{ca.put(h,x);}v});let mut o=out.lock().unwrap();o.0+=1;match v{Some(v)=>{o.3=o.3.min(v);if cap<30{println!("leaf {} V-T {:.10e}",j.r,v);}},None=>o.2.push(("leaf",j.r))}}
  R::Imp(y,ct,b1)=>{let h=fnv(&[&j.l,&j.u,&j.b,y,b1,&[tt.h,tt.l]],ct,0);let v=ca.old.contains_key(&h)||{let v=improve(&tb,j,ct,y,b1,tt);if v{ca.put(h,0.);}v};if !v{println!("FAILED imp {}",j.r);}let mut o=out.lock().unwrap();o.1+=1;if !v{o.2.push(("imp",j.r));}}_=>unreachable!()}});}});
 let o=out.into_inner().unwrap();println!("leaves checked {} improvements checked {} failed {} {:?} smallest V-T {:.4e} time {:.0}s",o.0,o.1,o.2.len(),&o.2[..o.2.len().min(12)],o.3,t0.elapsed().as_secs_f64());println!("{}",if open==0&&bad==0&&seen==n&&o.2.is_empty()&&cap==usize::MAX{"ALL PROVEN"}else{"not complete"});}
