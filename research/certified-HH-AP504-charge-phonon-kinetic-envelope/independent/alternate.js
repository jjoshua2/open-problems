function audit(wins,anchors,final){
const S=10n**12n,q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let t=x%y;x=y;y=t}return[a/x,b/x]},z=q(0),o=q(1),add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>{let c=a[0]*b[1]-b[0]*a[1];return c<0n?-1:c>0n?1:0},min=(a,b)=>cmp(a,b)<=0?a:b,max=(a,b)=>cmp(a,b)>=0?a:b,fl=a=>{let n=a[0]*S;return n/a[1]-(n<0n&&n%a[1]?1n:0n)},ce=a=>-fl(neg(a)),tick=a=>q(a,S),str=a=>a.map(String),pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
let winrows=[],lambda=new Map([[0,tick(anchors.freeTicks[0])]]);
// Literal 12-mode CAR, no adjacency presumption.
function hop(mask,i,j){if(!(mask&(1<<j))||mask&(1<<i))return null;let sign=pc(mask&((1<<j)-1))%2?-1:1;mask^=1<<j;sign*=pc(mask&((1<<i)-1))%2?-1:1;return[mask|(1<<i),sign]}
for(let W of wins){let V=BigInt(W.V),cases=[],count=0,seen=new Set,lo=null,car=0;for(let c of W.cases){if(c.u<c.d||seen.has(c.u+','+c.d))throw Error('sector');seen.add(c.u+','+c.d);
let basis=[];for(let a=0;a<64;a++)if(pc(a)===c.u)for(let b=0;b<64;b++)if(pc(b)===c.d)basis.push(a|(b<<6));let idx=new Map(basis.map((x,i)=>[x,i])),v=c.q.map(BigInt);if(v.some(x=>x<=0n)||basis.length!==v.length||c.N!==v.length)throw Error('q');
let cut=null;for(let i=0;i<basis.length;i++){let x=basis[i],D=pc((x&63)&(x>>6)),y=5n*V*BigInt(2*D-c.u-c.d+3)*v[i];for(let s=0;s<=6;s+=6)for(let j=0;j<5;j++)for(let e of [0,1]){let h=hop(x,s+j+e,s+j+1-e);if(h){if(h[1]!==1)throw Error('CAR sign');y-=12n*BigInt(h[1])*v[idx.get(h[0])];car++}}let r=fl(q(y,10n*v[i]));if(cut===null||r<cut)cut=r}
if(cut!==BigInt(c.lower))throw Error('local mismatch');lo=lo===null||cut<lo?cut:lo;count+=basis.length*(c.u===c.d?1:2);cases.push([c.u,c.d,basis.length,String(cut)])}
if(seen.size!==28||count!==4096||lo!==BigInt(W.min))throw Error('coverage');let l=84n*lo+126n*V*S;if(l!==BigInt(W.lambda))throw Error('lambda');lambda.set(Number(V),tick(l));lambda.set(-Number(V),tick(l-252n*V*S));winrows.push({V:Number(V),count,car,min:String(lo),lambda:String(l),cases})}
// AP translated windows site/bond incidence, seam-local gauge on every path.
let site=new Array(504).fill(0),bond=new Array(504).fill(0),gauged=0;for(let i=0;i<504;i++){let g=1;for(let k=0;k<6;k++){let v=(i+k)%504;site[v]++;if(k<5){let a=v===503?-1:1;let ng=g*a;if(g*a*ng!==1)throw Error('gauge');if(a===-1)gauged++;g=ng;bond[v]++}}}
if(site.some(x=>x!==6)||bond.some(x=>x!==5)||gauged!==5)throw Error('windows');
for(let i=0;i<504;i++){let j=(i+1)%504;if(((-1)**i)*((-1)**j)!==-1)throw Error('PH bipartite')}
let rows=[];
for(let A of anchors.physical){let g=tick(A.g),g2=sq(g),C=mul(q(1008),g2),Ccap=tick(ce(C)),U=tick(A.U),L=tick(A.Lglobal),u=q(1,40),w=q(1,2),P=q(252),ue=sub(u,mul(q(4),g2));if(ce(C)!==BigInt(A.constUpper))throw Error('C');
let Dlo=z,Dhi=P,charge=[];for(let [V,l] of lambda){let c=sub(ue,q(V)),t=div(sub(add(U,Ccap),l),c);if(cmp(c,z)>0){let k=ce(t);Dhi=min(Dhi,tick(k));charge.push({V,upper:String(k)})}else{let k=fl(t);Dlo=max(Dlo,tick(k));charge.push({V,lower:String(k)})}}
if(ce(Dhi)!==BigInt(A.Dupper))throw Error('D');
function compute(cap,mode,dropEventU=false){
let lines=[...lambda].filter(([v])=>v===0||mode==='all'||(mode==='neg'&&v<0)).map(([V,l])=>({V,I:sub(l,Ccap),c:sub(u,q(V))}));
if(cmp(sub(lambda.get(0),Ccap),L)<=0)throw Error('projector monotone');
// Alternate direct dominance halfspaces, no sorted breakpoints.
function segments(limit){let out=[];for(let x of lines){let lo=z,hi=limit;for(let y of lines){if(x===y)continue;let a=sub(x.c,y.c),b=sub(y.I,x.I);if(cmp(a,z)>0)lo=max(lo,div(b,a));else if(cmp(a,z)<0)hi=min(hi,div(b,a));else if(cmp(b,z)>0){hi=q(-1);break}}
if(cmp(lo,hi)<=0)out.push({...x,lo,hi})}return out}
// Alternate quadratic positivity test. F=(I+cd)^2-rad*d; check linear sign and minimum F at vertex or endpoint.
function radical(I,c,rad,lo,hi){if(cmp(lo,hi)>0)return true;let lin=x=>add(I,mul(c,x));if(cmp(lin(lo),z)<=0||cmp(lin(hi),z)<=0)return false;let f=x=>sub(sq(lin(x)),mul(rad,x));let pts=[lo,hi];if(cmp(c,z)!==0){let v=div(sub(rad,mul(q(2),mul(I,c))),mul(q(2),sq(c)));if(cmp(v,lo)>0&&cmp(v,hi)<0)pts.push(v)}return pts.every(x=>cmp(f(x),z)>0)}
function mean(T){let r=tick(T),d0=div(mul(sq(w),r),mul(q(2),g2)),rad=mul(q(8),mul(g2,r));return segments(cap).every(x=>{let h=min(x.hi,d0),k=sub(x.c,mul(q(4),g2));if(cmp(x.lo,h)<=0){let f=d=>sub(add(x.I,mul(k,d)),U);if(cmp(f(x.lo),z)<=0||cmp(f(h),z)<=0)return false}return radical(sub(add(x.I,mul(w,r)),U),x.c,rad,max(x.lo,d0),x.hi)})}
function event(T){let p=tick(T),v=sub(o,p),rad=mul(q(8),mul(g2,mul(p,v)));return segments(min(P,div(cap,v))).every(x=>radical(sub(add(mul(v,x.I),mul(p,L)),U),mul(v,dropEventU?sub(x.c,u):x.c),rad,x.lo,x.hi))}
function search(f,hi){let lo=0n;if(!f(lo)||f(hi))throw Error('bracket');while(hi-lo>1n){let m=(lo+hi)/2n;if(f(m))lo=m;else hi=m}return String(lo)}
return{mean:search(mean,100n*S),event:search(event,S/2n)}}
let result={g:A.g,lower:String(fl(Dlo)),upper:String(ce(Dhi)),charge,base:compute(P,'base'),neg:compute(Dhi,'neg'),all:compute(Dhi,'all'),pauli:compute(P,'all'),capOnly:compute(Dhi,'base'),legacy:compute(P,'base',true),legacyCap:compute(Dhi,'base',true)};let f=final.find(x=>x.g===A.g);for(let k of ['base','neg','all','pauli'])for(let t of ['mean','event'])if(result[k][t]!==f[k][t].floor)throw Error('envelope mismatch '+k+' '+t+' '+result[k][t]+' '+f[k][t].floor);rows.push(result)}
return{winrows,siteCount:6,bondCount:5,seams:gauged,rows};}
if(typeof module!=='undefined')module.exports=audit;
