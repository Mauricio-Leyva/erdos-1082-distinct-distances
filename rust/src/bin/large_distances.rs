// Usage: large_distances <seconds> <seed>. See NEIGHBOURS_1082.md, section 3.
// Search for sets with no three collinear points in which the j largest distances occur more than j*n times
// (or where every point has more than 2j of them). Palettes: lattices, diagonal intersections and rings of polygons.
use std::f64::consts::PI;
struct R(u64);
impl R{fn n(&mut self)->u64{self.0^=self.0<<13;self.0^=self.0>>7;self.0^=self.0<<17;self.0} fn b(&mut self,m:usize)->usize{(self.n()%m as u64) as usize} fn f(&mut self)->f64{(self.n()>>11) as f64/(1u64<<53) as f64}}
struct Pal{name:String,p:Vec<(f64,f64)>,d:Vec<Vec<u16>>,l:Vec<Vec<u32>>,nd:usize}
fn build(name:&str,mut p:Vec<(f64,f64)>,cap:usize)->Pal{
  p.sort_by(|a,b|(a.0*a.0+a.1*a.1).partial_cmp(&(b.0*b.0+b.1*b.1)).unwrap());
  let mut q:Vec<(f64,f64)>=vec![]; for x in p{ if !q.iter().any(|y|(x.0-y.0).abs()+(x.1-y.1).abs()<1e-7){q.push(x);} if q.len()>=cap{break;} }
  let m=q.len(); let mut v=vec![]; for i in 0..m{for j in 0..i{v.push(((q[i].0-q[j].0).powi(2)+(q[i].1-q[j].1).powi(2),i,j));}}
  v.sort_by(|a,b|b.0.partial_cmp(&a.0).unwrap()); // id 0 = largest distance
  let mut d=vec![vec![0u16;m];m]; let mut id=0usize; for t in 0..v.len(){ if t>0 && v[t-1].0-v[t].0>1e-8{id+=1;} d[v[t].1][v[t].2]=id as u16; d[v[t].2][v[t].1]=id as u16; }
  let mut l=vec![vec![0u32;m];m]; let mut c=1u32; for i in 0..m{for j in 0..i{ if l[i][j]==0{ let on:Vec<usize>=(0..m).filter(|&k|k==i||k==j||((q[i].0-q[j].0)*(q[k].1-q[j].1)-(q[i].1-q[j].1)*(q[k].0-q[j].0)).abs()<1e-8).collect(); for &a in &on{for &b in &on{if a!=b{l[a][b]=c;}}} c+=1; }}}
  Pal{name:name.into(),p:q,d,l,nd:id+1}
}
fn main(){
  let secs:f64=std::env::args().nth(1).unwrap().parse().unwrap(); let seed:u64=std::env::args().nth(2).unwrap().parse().unwrap();
  let mut r=R(seed*0x9E3779B97F4A7C15+1); for _ in 0..10{r.n();}
  let mut pals=vec![]; let h=3f64.sqrt()/2.0;
  let g=|a:f64,b:f64,ox:f64,oy:f64|{let mut v=vec![];for i in -9i32..10{for j in -9i32..10{v.push((i as f64+a*j as f64-ox,b*j as f64-oy));}}v};
  pals.push(build("tri",g(0.5,h,0.0,0.0),150)); pals.push(build("tri-c",g(0.5,h,0.5,h/3.0),150)); pals.push(build("sq",g(0.0,1.0,0.0,0.0),150)); pals.push(build("sq-c",g(0.0,1.0,0.5,0.5),150));
  for &m in &[5usize,7,8,9,10,11,12,13,14,15,16,18,20,21,24]{
    let v:Vec<(f64,f64)>=(0..m).map(|i|{let t=2.0*PI*i as f64/m as f64;(t.cos(),t.sin())}).collect();
    let mut w=v.clone(); w.push((0.0,0.0));
    let sm:Vec<(usize,usize)>=(0..m).flat_map(|i|(0..i).map(move|j|(i,j))).collect();
    for &(a,b) in &sm{ if b!=0 {continue;} for &(c,d) in &sm{ let (p,q,s,t)=(v[a],v[b],v[c],v[d]); let e=(q.0-p.0)*(t.1-s.1)-(q.1-p.1)*(t.0-s.0); if e.abs()<1e-9{continue;} let u=((s.0-p.0)*(t.1-s.1)-(s.1-p.1)*(t.0-s.0))/e; let x=(p.0+u*(q.0-p.0),p.1+u*(q.1-p.1)); if x.0*x.0+x.1*x.1<4.0{ for k in 0..m{let z=v[k]; w.push((x.0*z.0-x.1*z.1,x.0*z.1+x.1*z.0));} } }}
    // keep the unit circle first
    let mut z:Vec<(f64,f64)>=v.clone(); z.extend(w.iter().cloned().filter(|x|x.0*x.0+x.1*x.1<1.0+1e-9)); pals.push(build(&format!("diag{}",m),z,260));
    let mut s:Vec<(f64,f64)>=vec![(0.0,0.0)]; for a in 0..m{for b in 0..=a{s.push((v[a].0+v[b].0,v[a].1+v[b].1)); s.push(v[a]); for c in 0..=b{ if m<=12{s.push((v[a].0+v[b].0+v[c].0,v[a].1+v[b].1+v[c].1));}}}} pals.push(build(&format!("sum{}",m),s,200));
  }
  let t0=std::time::Instant::now(); let mut best=std::collections::BTreeMap::<(usize,usize),(i32,String)>::new(); let mut bdeg=std::collections::BTreeMap::<usize,(i32,String)>::new(); let mut runs=0u64;
  while t0.elapsed().as_secs_f64()<secs{
    let pl=&pals[r.b(pals.len())]; let m=pl.p.len(); let n=5+r.b(20); let j=1+r.b((n/2).max(2)-1).min(11); let mode=r.b(2);
    // random start
    let mut s:Vec<usize>=vec![]; let mut st=vec![0u32;2000000.min(1+pl.l.iter().flatten().max().copied().unwrap() as usize)]; let mut clk=0u32;
    let mut okf=|s:&Vec<usize>,x:usize,skip:usize,clk:&mut u32|{*clk+=1; for (i,&y) in s.iter().enumerate(){ if i==skip{continue;} if y==x{return false;} let q=pl.l[x][y] as usize; if st[q]==*clk{return false;} st[q]=*clk;} true};
    for _ in 0..4000{ if s.len()==n{break;} let x=r.b(m); if okf(&s,x,usize::MAX,&mut clk){s.push(x);} }
    if s.len()<n{continue;} runs+=1;
    let mut cnt=vec![0i32;pl.nd];
    let mut score=|s:&Vec<usize>|->(i32,i32){ for c in cnt.iter_mut(){*c=0;} for a in 0..n{for b in 0..a{cnt[pl.d[s[a]][s[b]] as usize]+=1;}} let mut k=0;let mut tot=0;let mut last=0; for (i,&c) in cnt.iter().enumerate(){if c>0{k+=1;tot+=c;last=i;if k==j{break;}}} if k<j{ return (tot-(k*n) as i32,-99);} let mut md=i32::MAX; for a in 0..n{let mut e=0;for b in 0..n{if a!=b&&(pl.d[s[a]][s[b]] as usize)<=last{e+=1;}} md=md.min(e);} (tot-(j*n) as i32,md-2*j as i32)};
    let (mut a,mut b)=score(&s); let it=6000; let mut bs=(a,s.clone()); let mut bd=(b,s.clone());
    for t in 0..it{ let temp=2.5*(1.0-t as f64/it as f64)+0.05; let i=r.b(n); let x=r.b(m); if !okf(&s,x,i,&mut clk){continue;} let o=s[i]; s[i]=x; let (c,e)=score(&s); let (f,g)=if mode==0{(c as f64,a as f64)}else{(e as f64*2.0+c as f64/n as f64,b as f64*2.0+a as f64/n as f64)}; if f>=g||r.f()<((f-g)/temp).exp(){a=c;b=e; if a>bs.0{bs=(a,s.clone());} if b>bd.0{bd=(b,s.clone());}}else{s[i]=o;} }
    let sh=|s:&Vec<usize>|format!("{} {:?}",pl.name,s.iter().map(|&i|((pl.p[i].0*1e4).round()/1e4,(pl.p[i].1*1e4).round()/1e4)).collect::<Vec<_>>());
    let e=best.entry((j,n)).or_insert((-9999,String::new())); if bs.0>e.0{*e=(bs.0,sh(&bs.1));}
    let e=bdeg.entry(j).or_insert((-9999,String::new())); if bd.0>e.0{*e=(bd.0,format!("n={} {}",n,sh(&bd.1)));}
  }
  println!("runs {}",runs); for j in 1..=11{ let v:Vec<String>=best.iter().filter(|(k,_)|k.0==j).map(|(k,v)|format!("{}:{}",k.1,v.0)).collect(); println!("j={} excess over j*n by n: {}",j,v.join(" ")); }
  for (j,v) in &bdeg{println!("mindeg-2j j={} {}",j,v.0);}
  for (k,v) in &best{ if v.0>0{println!("EXCESS j={} n={} +{} {}",k.0,k.1,v.0,v.1);} } for (j,v) in &bdeg{ if v.0>0{println!("DEG j={} +{} {}",j,v.0,v.1);} }
}
