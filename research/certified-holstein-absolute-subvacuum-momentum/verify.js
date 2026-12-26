function verify(source,anchors){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]}
function p(s){s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let neg=s[0]==='-';s=s.replace('-','');let[a,b]=s.split('.');return Q((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length))}return Q(s)}
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,Q(-b[0],b[1])),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,fmt=x=>x[1]===1n?String(x[0]):x.join('/');
const D=10n**36n,E=10n**12n,Z=Q(0),O=Q(1);function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=D)=>Q(-fl(Q(-a[0],a[1]),d)[0],fl(Q(-a[0],a[1]),d)[1]);
function isqrt(n){if(n<0n)throw Error("sqrt");if(!n)return 0n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
const sqrtup=x=>Q(isqrt(x[0]*D*D/x[1])+1n,D);
function assert(x,m){if(!x)throw Error(m)}
function atan(a,n){let s=Z;for(let j=0;j<n;j++)s=add(s,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(a)**BigInt(2*j+1)));return s}
let pil=sub(mul(Q(16),atan(5,30)),mul(Q(4),atan(239,13))),pih=sub(mul(Q(16),atan(5,31)),mul(Q(4),atan(239,12)));
const PIlo=p("3.141592653589793238462"),PIhi=p("3.141592653589793238463");assert(cmp(PIlo,pil)<0n&&cmp(pih,PIhi)<0n,"pi");
let ln4=p("1.386295");let ex=O,z=O;for(let j=1;j<=20;j++){z=div(mul(z,ln4),Q(j));ex=add(ex,z)}assert(cmp(ex,Q(4))>0n,"log4 upper");
function expminus(x){let n=0;while(cmp(x,O)>0n){x=div(x,Q(2));n++}let s=O,t=O,l,h;for(let j=1;j<=42;j++){t=mul(t,div(x,Q(j)));s=j%2?sub(s,t):add(s,t);if(j===41)l=fl(s);if(j===42)h=ce(s)}for(let j=0;j<n;j++){l=fl(mul(l,l));h=ce(mul(h,h))}return[l,h]}
function mm(A,B){return A.map(a=>B[0].map((_,j)=>a.reduce((s,x,k)=>s+x*B[k][j],0)))}
const msub=(A,B)=>A.map((r,i)=>r.map((x,j)=>x-B[i][j])),comm=(A,B)=>msub(mm(A,B),mm(B,A)),outer=(a,b)=>a.map(x=>b.map(y=>x*y));
let controls=[];
for(let d of [1,2]){let L=6,V=L**d,coord=i=>d===1?[i]:[Math.floor(i/L),i%L],h=Array.from({length:V},(_,i)=>Array.from({length:V},(_,j)=>coord(i).reduce((s,x,a)=>s+Math.min(Math.abs(x-coord(j)[a]),L-Math.abs(x-coord(j)[a])),0)===1?-1:0)),e=Array.from({length:V},(_,i)=>+(i===0)),u=h.map(r=>r[0]),v=h.map(r=>r.reduce((s,x,k)=>s+x*u[k],0)),P=outer(e,e),A=comm(h,P),K=comm(A,comm(h,A)).map(r=>r.map(x=>-x)),z=2*d,w=e.map((x,i)=>3*z*x+v[i]),want=u.map((x,i)=>u.map((y,j)=>-x*w[j]-w[i]*y));assert(JSON.stringify(K)===JSON.stringify(want),"local kinetic commutator");
let w4=v.reduce((s,x)=>s+x*x,0);assert(w4===(d===1?6:36)&&w.reduce((s,x)=>s+x*x,0)===15*z*z+w4,"return norm");
let Dn=mm(A,A).map(r=>r.map(x=>-x)),mcount=0;for(let l=0;l<V;l++){let eL=e.map((_,i)=>+(i===l)),E=outer(eL,eL),X=comm(A,comm(E,A)).map(r=>r.map(x=>-x)),a=A.map(r=>r[l]),b=Dn.map(r=>r[l]),B=a.map((x,i)=>a.map((y,j)=>2*x*y-b[i]*eL[j]-eL[i]*b[j]));assert(JSON.stringify(X)===JSON.stringify(B),"potential commutator");if(X.some(r=>r.some(x=>x)))mcount++}assert(mcount===z+1,"local support");
let configs=0;for(let mask=0;mask<(1<<(z+1));mask++){let c=(mask&1)?1:0,delta=Array.from({length:z},(_,i)=>c-((mask>>(i+1))&1)),norm2=delta.reduce((s,x)=>s+x*x,0);assert(norm2<=z,"other spin star");configs++}controls.push({d,L,z,w4,kinetic_rank2_norm2:z*(15*z*z+w4),potential_sites:mcount,other_spin_masks:configs})}
let out=[];
for(let m of anchors){let ss=source.filter(x=>x.id===m.id);assert(ss.length===2&&ss.every(x=>x.sha===m.sha&&x.boundary==="TDL"&&cmp(p(x.params.n),p(m.n))===0n&&cmp(p(x.params.w),p(m.w))===0n&&cmp(p(x.params.g),p(m.g))===0n&&cmp(p(x.params.U||0),p(m.U))===0n&&x.lattice===(m.z===4?"square":"chain")),"official source");
let g=p(m.g),w=p(m.w),n=p(m.n),U=p(m.U),up=p(m.upper),z=m.z,gs=pow(g,2),ws=pow(w,2),b=div(gs,w),at=add(mul(Q(-1),mul(b,n)),mul(div(n,Q(2)),min(Z,sub(U,mul(Q(2),b))))) ,vU=mul(n,sub(Q(2),n)),w4=z===4?36:6;
let modes=z===4?["local-old","local-M3","stripe","checkerboard"]:["local-old","local-M3"],track=Object.fromEntries(modes.map(x=>[x,{passUntil:Z,firstFail:null,boundAtLast:null,chain:true}]));
let rows=[];
function cell(lo,hi){let T1=mul(w,lo),T2=mul(w,hi),q=expminus(div(w,T2))[1],eps=div(mul(Q(2),q),sub(O,q));
let k=fl(sub(sub(at,mul(T2,add(ln4,div(q,sub(O,q))))),up));assert(cmp(k,Z)>0n,"positive k in tested band");let X2=ce(add(add(O,eps),div(mul(Q(4),mul(gs,vU)),ws))),X=sqrtup(X2);
let M=ce(add(add(mul(Q(2),sqrtup(Q(z*(15*z*z+w4)))),mul(mul(g,add(Q(6*z),mul(Q(2*z),sqrtup(Q(z))))),X)),mul(Q(8*z),U))),F=mul(Q(2),k);
let Mmode={};for(let r of [2,4]){let W4=r===2?6:36;Mmode[r]=ce(add(mul(Q(16),sqrtup(Q(r*W4))),mul(mul(Q(8),mul(g,add(Q(r),sqrtup(Q(W4))))),X)))}
function G(v,kind){let old=div(F,pow(add(div(Q(4*z),k),v),2));if(kind==="local-old")return old;if(kind==="local-M3")return max(old,div(pow(F,2),add(M,mul(F,pow(v,2)))));let r=kind==="stripe"?2:4,f=mul(Q(r),k);return div(pow(f,2),add(Mmode[r],mul(f,pow(v,2))))}
let som=Object.fromEntries(modes.map(x=>[x,Z]));
if(cmp(T1,Z)===0n){let count=sub(div(mul(Q(3),w),mul(Q(4),PIhi)),T2),bnd=div(Q(4),mul(Q(25),ws));assert(cmp(count,Z)>0n,"band count positive");for(let kind of modes)som[kind]=fl(mul(mul(mul(Q(8),gs),count),mul(bnd,G(mul(Q(2),w),kind))))}
else{for(let j=1;j<=48;j++){let a=mul(mul(Q(2*j),PIlo),T1),b=mul(mul(Q(2*j),PIhi),T2);let kernel=x=>div(pow(x,2),pow(add(ws,pow(x,2)),2)),f=mul(mul(Q(8),mul(gs,T1)),min(kernel(a),kernel(b)));for(let kind of modes)som[kind]=add(som[kind],fl(mul(f,G(b,kind))))}}
let results={};for(let kind of modes){let delta=fl(som[kind],E),thermal=ce(eps,E),gap=fl(sub(delta,thermal),E),bound=ce(sub(O,gap),E);let pass=cmp(gap,Z)>0n, t=track[kind];if(pass&&t.chain){t.passUntil=hi;t.boundAtLast=bound}else if(!pass&&t.chain){t.chain=false;t.firstFail={lo:fmt(lo),hi:fmt(hi),gap:fmt(gap)}}results[kind]={delta:fmt(delta),thermal:fmt(thermal),gap:fmt(gap),Y2upper:fmt(bound),pass}}
rows.push({lo:fmt(lo),hi:fmt(hi),Tlo:fmt(T1),Thi:fmt(T2),kL:fmt(fl(k,E)),M3U:fmt(ce(M,E)),results})}
cell(Z,Q(4,100));for(let i=40;i<250;i+=1)cell(Q(i,1000),Q(i+1,1000));
let summary={};for(let kind of modes){let t=track[kind];summary[kind]={T_over_w:fmt(t.passUntil),T_over_t:fmt(mul(w,t.passUntil)),upper_at_last_cell:t.boundAtLast?fmt(t.boundAtLast):null,firstFail:t.firstFail,allCellsAtOrBelow:true}}
out.push({id:m.id,atomic_min:fmt(at),upper:m.upper,summary,rows})
}
return {controls,models:out}
}
if(typeof require!=="undefined"&&require.main===module){const fs=require("fs");console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")))),null,2))}
