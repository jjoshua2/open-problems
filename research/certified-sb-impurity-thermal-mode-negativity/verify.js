// Standard exact BigInt interval arithmetic, no floating numerics except array indices.
const S=10n**48n, OUT=10n**12n, assert=(q,m)=>{if(!q)throw Error(m)};
const floor=(a,b)=>{assert(b>0n,'den');return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b);
const ml=(a,b)=>floor(a*b,S),mu=(a,b)=>ceil(a*b,S),dl=(a,b)=>floor(a*S,b),du=(a,b)=>ceil(a*S,b);
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b, abs=a=>a<0n?-a:a;
function fx(x,u=false){x=String(x);let a,b;if(x.includes('/'))[a,b]=x.split('/').map(BigInt);else{let neg=x.startsWith('-');if(neg)x=x.slice(1);let [w,f=""]=x.split('.');a=BigInt((w||"0")+f)*(neg?-1n:1n);b=10n**BigInt(f.length)}return u?du(a,b):dl(a,b)}
function sqrtL(a){assert(a>=0n,'sqrt');let n=a*S;if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function expPos(x,up){assert(x>=0n,'exp+');let n=0;while(x>S){x=up?ceil(x,2n):floor(x,2n);n++}let a=S,s=S;
for(let j=1n;j<=80n;j++){a=up?ceil(a*x,S*j):floor(a*x,S*j);s+=a}
if(up)s+=2n*ceil(a*x,S*81n);while(n--)s=up?mu(s,s):ml(s,s);return s}
function expL(x){return x>=0n?expPos(x,false):dl(S,expPos(-x,true))}
function expU(x){if(x>=0n)return expPos(x,true);return du(S,expPos(-x,false))}
function lnUnit(a,b,up){assert(a>=b&&a<=2n*b,'ln unit');let x=up?du(a-b,a+b):dl(a-b,a+b), x2=up?mu(x,x):ml(x,x),p=x,s=0n;for(let j=1n;j<=111n;j+=2n){s+=2n*(up?ceil(p,j):floor(p,j));p=up?mu(p,x2):ml(p,x2)}if(up)s+=2n*du(p,113n*(S-x2));return s}
const L2=lnUnit(2n,1n,false),U2=lnUnit(2n,1n,true);
function ln(x,up){assert(x>0n,'ln');let a=x,b=S,k=0n;while(a>2n*b){b*=2n;k++}while(a<b){a*=2n;k--}return k*(up?(k>=0n?U2:L2):(k>=0n?L2:U2))+lnUnit(a,b,up)}
function soft(x,up){let a=abs(x),e=up?expU(-a):expL(-a);return max(x,0n)+ln(S+e,up)}

const Q=1n<<64n, Q2=Q*Q;
function val(x){ // exact source binary64 dyadic integer on Q grid
 let z=new DataView(new ArrayBuffer(8));z.setFloat64(0,x,false);let b=z.getBigUint64(0,false),e=Number((b>>52n)&2047n),m=b&((1n<<52n)-1n);assert(e!==2047,'finite');
 if(e)m+=1n<<52n;else e=1;let p=e-1023-52+64;if(!m)return 0n;let a;if(p>=0)a=m<<BigInt(p);else{assert(m% (1n<<BigInt(-p))===0n,'exact Q');a=m>>BigInt(-p)}return (b>>63n)?-a:a
}
function sqrtU(a){let x=sqrtL(a);return x*x===a*S?x:x+1n}
function fromQ(x,up){return up?ceil(x*S,Q):floor(x*S,Q)}
function logadd(a,b,up){if(a===null)return b;if(b===null)return a;let m=max(a,b),z=up?expU(-abs(a-b)):expL(-abs(a-b));return m+ln(S+z,up)}
function dplog(ener,T,up,omit=-1){
 let ret=Array(ener.length+1).fill(null);ret[0]=0n;for(let j=0;j<ener.length;j++)if(j!==omit){
  let E=ener[j][up?0:1], arg=up?ceil(-E*S*S,Q*T):floor(-E*S*S,Q*T);
  for(let k=ener.length;k>=1;k--)if(ret[k-1]!==null)ret[k]=logadd(ret[k],ret[k-1]+arg,up)
 }return ret
}
function roots(e,v,d){let n=e.length, B=e.reduce((a,b)=>max(a,abs(b)),abs(d))+v.reduce((a,b)=>a+abs(b),0n)+Q;
 let edges=[-B,...e,B], res=[];assert(e.every((x,i)=>i===0||x>e[i-1]),'unique bath modes');
 function sign(l){let num=l-d,den=1n;for(let j=0;j<n;j++){let a=l-e[j];assert(a,'no pole');num=num*a-v[j]*v[j]*den;den*=a}return num===0n?0:num*den>0n?1:-1}
 assert(sign(-B)<0&&sign(B)>0,'outer Gershgorin');
 for(let i=0;i<=n;i++){let l=edges[i],r=edges[i+1];while(r-l>1n){let m=(l+r)>>1n,s=sign(m);if(s<0)l=m;else if(s>0)r=m;else{l=r=m;break}}
  let a=S,b=S;for(let j=0;j<n;j++){let u=abs(l-e[j]),w=abs(r-e[j]),lo=min(u,w),hi=max(u,w);assert(lo>0n,'root not pole');a+=floor(v[j]*v[j]*S,hi*hi);b+=ceil(v[j]*v[j]*S,lo*lo)}
  res.push({lo:l,hi:r,wL:dl(S,b),wU:du(S,a)})
 }return res
}
function starT(R,T,r){let en=R.map(x=>[x.lo,x.hi]),l=dplog(en,T,false)[r],u=dplog(en,T,true)[r],pL=0n,pU=0n;
 for(let j=0;j<R.length;j++){
  let x=R[j],l0=dplog(en,T,false,j)[r-1],u0=dplog(en,T,true,j)[r-1];
  if(l0!==null)pL+=ml(x.wL,expL(l0+floor(-x.hi*S*S,Q*T)-u));
  if(u0!==null)pU+=mu(x.wU,expU(u0+ceil(-x.lo*S*S,Q*T)-l))
 }
 return {l,u,pL:max(0n,pL),pU:min(S,pU),fL:-mu(T,u),fU:-ml(T,l)}
}
const TEMP=[".01",".025",".05",".1",".2",".3",".5",".75","1","1.5","2","3","4","6","8","12","16","32","64"];
const RANK=[[5,5],[5,5],[4,4],[6,5]];
const grid=[0,1,2,3,4,6,8,10,12,13,14,15,16]; // delta=(grid/16)U
const floorOut=x=>String(floor(x*OUT,S)),ceilOut=x=>String(ceil(x*OUT,S));
function solve(data,old){
 let rows=[], rootRows=[];
 for(let [i,M] of data.entries()){
 let U=BigInt(M.U)*S, sp=["up","dn"].map(s=>{let a=M.spins[s],z=a[1].map(r=>[val(r[0]),val(r[1]),val(r[2])]);assert(z.every(x=>x[2]===0n&&x[1]!==0n),'real nonzero');z.sort((a,b)=>a[0]<b[0]?-1:1);let e=z.map(x=>x[0]),v=z.map(x=>x[1]),d=val(a[0]),H2=ceil(v.reduce((a,b)=>a+b*b,0n)*S,Q2),hU=sqrtU(H2);
 let rr=grid.map(k=>roots(e,v,d+BigInt(k*M.U)*Q/16n));return {d,e,v,hU,rr}
 });
 rootRows.push({name:M.name,sp:sp.map(s=>({d:String(s.d),e:s.e.map(String),v:s.v.map(String),hU:String(s.hU),rr:s.rr.map(r=>r.map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,String(v)]))))}))});
 let prior=old.filter(x=>x.name===M.name),G=fx(prior.find(x=>x.T==="1/100").upper,true);
 for(let ts of TEMP){let T=fx(ts),N=RANK[i],bath=sp.map(s=>{let e=s.e.map(x=>[x,x]);return {l:dplog(e,T,false),u:dplog(e,T,true)}}),Zl=null,Zu=null;
  for(let a=0;a<=1;a++)for(let b=0;b<=1;b++){
   let E=BigInt(a)*sp[0].d+BigInt(b)*sp[1].d+BigInt(a*b*M.U)*Q,argL=floor(-E*S*S,Q*T),argU=ceil(-E*S*S,Q*T);
   Zl=logadd(Zl,bath[0].l[N[0]-a]+bath[1].l[N[1]-b]+argL,false);
   Zu=logadd(Zu,bath[0].u[N[0]-a]+bath[1].u[N[1]-b]+argU,true)
  }
  let diagL=-mu(T,Zu),diagU=-ml(T,Zl),star=sp.map((s,k)=>s.rr.map(R=>starT(R,T,N[k])));
  let partial=sp.map((s,k)=>{let l=null,u=null,o=1-k;for(let b=0;b<=1;b++){let R=star[k][b?grid.length-1:0],E=sp[o].d*BigInt(b),argL=floor(-E*S*S,Q*T),argU=ceil(-E*S*S,Q*T);l=logadd(l,R.l+bath[o].l[N[o]-b]+argL,false);u=logadd(u,R.u+bath[o].u[N[o]-b]+argU,true)}
   return {l,u,fL:-mu(T,u),fU:-ml(T,l)}
  });
  let oldU=min(diagU,G);for(let x of prior)if(fx(x.T)===T)oldU=min(oldU,fx(x.upper,true));
  let P=partial.reduce((x,y)=>min(x,y.fU),oldU),H=P,method=P<oldU?"one-spin-star":"prior";
  for(let [a,A] of star[0].entries())for(let [b,B] of star[1].entries()){
   let da=BigInt(grid[a])*U/16n,db=BigInt(grid[b])*U/16n;
   let e=A.fU+B.fU+mu(U,mu(A.pU,B.pU))-ml(da,A.pL)-ml(db,B.pL);
   if(e<H){H=e;method="Hartree:"+grid[a]+"/16,"+grid[b]+"/16"}
  }
  let hmax=max(sp[0].hU,sp[1].hU),gap=max(0n,diagL-H),base=max(0n,diagL-oldU),sing=max(0n,diagL-P);
  let g1=max(0n,partial[1].fL-H),g2=max(0n,partial[0].fL-H);
  let low0=dl(gap,2n*hmax),lowParts=dl(g1,2n*sp[0].hU)+dl(g2,2n*sp[1].hU),lo=max(low0,lowParts),oldL=dl(base,2n*hmax),oneL=dl(sing,2n*hmax);
  let x=sp.map(s=>du(s.hU,T)),ch=x.map(q=>ceil(expU(q)+expU(-q),2n)),sh=x.map(q=>ceil(expU(q)-expL(-q),2n));
  let ratio=min(S,expU(Zu+du(H,T))); // exp(logZdiag_U + F_upper/T), note du signed
  let Nboth=ceil(mu(ratio,mu(sh[0],sh[1])),2n);
  let word=ceil(mu(ratio,mu(ch[0],sh[1])+mu(sh[0],ch[1])+mu(sh[0],sh[1])),2n);
  let pin=3n*sqrtU(ceil(ln(ch[0],true)+ln(ch[1],true),2n)),hi=min(3n*S/2n,min(pin,word));
  rows.push({name:M.name,T:ts,method,diagL:floorOut(diagL),diagU:ceilOut(diagU),priorU:ceilOut(oldU),partialU:ceilOut(P),fullU:ceilOut(H),hUp:ceilOut(sp[0].hU),hDn:ceilOut(sp[1].hU),gUp:floorOut(g1),gDn:floorOut(g2),Nlower:floorOut(lo),Ntotal:floorOut(low0),NspinSum:floorOut(lowParts),Nprior:floorOut(oldL),Npartial:floorOut(oneL),Nupper:ceilOut(hi),Nword:ceilOut(word),Npin:ceilOut(min(3n*S/2n,pin)),NbothCap:ceilOut(min(S/2n,Nboth)),newLower:floorOut(lo)!==floorOut(oldL)})
 }
 }
 let pairs=[];for(let m of data){let r=rows.filter(x=>x.name===m.name);for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){let gap=BigInt(r[i].Nlower)-BigInt(r[j].Nupper),oldgap=BigInt(r[i].Nprior)-BigInt(r[j].Npin);pairs.push({name:m.name,low:r[i].T,high:r[j].T,gap:gap.toString(),oldgap:oldgap.toString(),strict:gap>0n,oldStrict:oldgap>0n})}}
 return {rows,pairs,rootRows}
}

console.log(JSON.stringify(solve([{"name":"SB-IMP_9","U":2,"source":"eb7fc74c2f2517ebec02574e3d6b1d5ad278a437","spins":{"dn":[-1,[[0,0.36817684758965635,0],[-1.7066666666666674,0.26226161600560705,0],[-1.2800000000000007,0.322147960115311,0],[-0.8533333333333339,0.3499714745891532,0],[-0.426666666666667,0.3638803474354091,0],[0.42666666666666636,0.36388034743540887,0],[0.8533333333333324,0.3499714745891529,0],[1.2799999999999987,0.32214796011531094,0],[1.706666666666665,0.2622616160056077,0]]],"up":[-1,[[0,0.36817684758965635,0],[-1.7066666666666674,0.26226161600560705,0],[-1.2800000000000007,0.322147960115311,0],[-0.8533333333333339,0.3499714745891532,0],[-0.426666666666667,0.3638803474354091,0],[0.42666666666666636,0.36388034743540887,0],[0.8533333333333324,0.3499714745891529,0],[1.2799999999999987,0.32214796011531094,0],[1.706666666666665,0.2622616160056077,0]]]}},{"name":"SB-DMFT-MT-HF_9","U":4,"source":"c7e2de212ea6c45cf56ed47350037bd411453982","spins":{"dn":[-2,[[0,0.5004155168261739,0],[-4.135111111111112,0.1814151191629185,0],[-3.101333333333334,0.35331501137309473,0],[-2.0675555555555563,0.37607627120633635,0],[-1.0337777777777784,0.26456561736487005,0],[1.033777777777778,0.26456561736487016,0],[2.067555555555556,0.37607627120633624,0],[3.1013333333333337,0.3533150113730949,0],[4.135111111111112,0.18141511916291864,0]]],"up":[-2,[[0,0.5004155168261739,0],[-4.135111111111112,0.1814151191629185,0],[-3.101333333333334,0.35331501137309473,0],[-2.0675555555555563,0.37607627120633635,0],[-1.0337777777777784,0.26456561736487005,0],[1.033777777777778,0.26456561736487016,0],[2.067555555555556,0.37607627120633624,0],[3.1013333333333337,0.3533150113730949,0],[4.135111111111112,0.18141511916291864,0]]]}},{"name":"SB-DMFT-MT-AHF_9","U":4,"source":"5872399b3d63cd8bcf329699cf305317edde346b","spins":{"dn":[-0.8163280668802149,[[0,0.5379468184038297,0],[-3.0551851851851843,0.17161026873616173,0],[-2.0455555555555547,0.3321831900876031,0],[-1.0359259259259257,0.35044081055059606,0],[1.078,0.4100647830600035,0],[2.171777777777778,0.17739297162815634,0],[3.265555555555556,0.3000800710641833,0],[4.359333333333334,0.34276087804294236,0],[5.453111111111111,0.17199062032549148,0]]],"up":[-0.8163280668802149,[[0,0.5379468184038297,0],[-3.0551851851851843,0.17161026873616173,0],[-2.0455555555555547,0.3321831900876031,0],[-1.0359259259259257,0.35044081055059606,0],[1.078,0.4100647830600035,0],[2.171777777777778,0.17739297162815634,0],[3.265555555555556,0.3000800710641833,0],[4.359333333333334,0.34276087804294236,0],[5.453111111111111,0.17199062032549148,0]]]}},{"name":"SB-DMFT-MI_9","U":8,"source":"faf312225c778ba1fa077f9274d56aaa9f3dd2b2","spins":{"dn":[-4,[[-5.481050000003613,0.33811109822098767,0],[-4.263150000004288,0.4326249644180726,0],[-3.0452500000049625,0.39470056998354025,0],[-1.8273500000056373,0.18949069337701005,0],[-0.6094500000063121,0.04273778730070556,0],[0.6084499999930131,0.04273778730070556,0],[1.8263499999923383,0.1894906933770099,0],[3.0442499999916635,0.3947005699835403,0],[4.262149999990989,0.43262496441807236,0],[5.480049999990314,0.3381110982209877,0]]],"up":[-4,[[-5.481050000003613,0.33811109822098767,0],[-4.263150000004288,0.4326249644180726,0],[-3.0452500000049625,0.39470056998354025,0],[-1.8273500000056373,0.18949069337701005,0],[-0.6094500000063121,0.04273778730070556,0],[0.6084499999930131,0.04273778730070556,0],[1.8263499999923383,0.1894906933770099,0],[3.0442499999916635,0.3947005699835403,0],[4.262149999990989,0.43262496441807236,0],[5.480049999990314,0.3381110982209877,0]]]}}],[{"name":"SB-IMP_9","T":"1/100","upper":"-1309811607/125000000"},{"name":"SB-IMP_9","T":"1/40","upper":"-1309811607/125000000"},{"name":"SB-IMP_9","T":"1/20","upper":"-1309811607/125000000"},{"name":"SB-IMP_9","T":"1/10","upper":"-1309811607/125000000"},{"name":"SB-IMP_9","T":"1/5","upper":"-1309811607/125000000"},{"name":"SB-IMP_9","T":"1/2","upper":"-5401290307931/500000000000"},{"name":"SB-IMP_9","T":"1","upper":"-3610539967247/250000000000"},{"name":"SB-IMP_9","T":"2","upper":"-24158207253779/1000000000000"},{"name":"SB-IMP_9","T":"4","upper":"-45520146835003/1000000000000"},{"name":"SB-IMP_9","T":"8","upper":"-89365112134889/1000000000000"},{"name":"SB-IMP_9","T":"16","upper":"-177639093057963/1000000000000"},{"name":"SB-DMFT-MT-HF_9","T":"1/100","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1/40","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1/20","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1/10","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1/5","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1/2","upper":"-36342427/1562500"},{"name":"SB-DMFT-MT-HF_9","T":"1","upper":"-6190827959611/250000000000"},{"name":"SB-DMFT-MT-HF_9","T":"2","upper":"-15587145709237/500000000000"},{"name":"SB-DMFT-MT-HF_9","T":"4","upper":"-4965007023187/100000000000"},{"name":"SB-DMFT-MT-HF_9","T":"8","upper":"-45869174981479/500000000000"},{"name":"SB-DMFT-MT-HF_9","T":"16","upper":"-179083487246331/1000000000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/100","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/40","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/20","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/10","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/5","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1/2","upper":"-1383079879/100000000"},{"name":"SB-DMFT-MT-AHF_9","T":"1","upper":"-15206353969953/1000000000000"},{"name":"SB-DMFT-MT-AHF_9","T":"2","upper":"-21368349725037/1000000000000"},{"name":"SB-DMFT-MT-AHF_9","T":"4","upper":"-19560380218601/500000000000"},{"name":"SB-DMFT-MT-AHF_9","T":"8","upper":"-15944974008827/200000000000"},{"name":"SB-DMFT-MT-AHF_9","T":"16","upper":"-41033240062307/250000000000"},{"name":"SB-DMFT-MI_9","T":"1/100","upper":"-4322559819/125000000"},{"name":"SB-DMFT-MI_9","T":"1/40","upper":"-4322559819/125000000"},{"name":"SB-DMFT-MI_9","T":"1/20","upper":"-4322559819/125000000"},{"name":"SB-DMFT-MI_9","T":"1/10","upper":"-4322559819/125000000"},{"name":"SB-DMFT-MI_9","T":"1/5","upper":"-4322559819/125000000"},{"name":"SB-DMFT-MI_9","T":"1/2","upper":"-2767565329/80000000"},{"name":"SB-DMFT-MI_9","T":"1","upper":"-8920350113143/250000000000"},{"name":"SB-DMFT-MI_9","T":"2","upper":"-41119958189001/1000000000000"},{"name":"SB-DMFT-MI_9","T":"4","upper":"-59445887031953/1000000000000"},{"name":"SB-DMFT-MI_9","T":"8","upper":"-52272346377117/500000000000"},{"name":"SB-DMFT-MI_9","T":"16","upper":"-200562015962069/1000000000000"}])));
