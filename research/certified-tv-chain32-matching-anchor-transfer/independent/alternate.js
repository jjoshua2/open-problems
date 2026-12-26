function audit(P,A){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero');if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]},read=x=>Q(...String(x).split('/')),add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-x[1]*y[0],eq=(x,y)=>cmp(x,y)===0n,max=(x,y)=>cmp(x,y)>0n?x:y,min=(x,y)=>cmp(x,y)<0n?x:y,fmt=x=>x[1]===1n?String(x[0]):x.join('/'),assert=(v,msg)=>{if(!v)throw Error(msg)},floor=x=>x[0]>=0n?x[0]/x[1]:-((-x[0]+x[1]-1n)/x[1]),ceil=x=>-floor(neg(x));
const Z=Q(0),O=Q(1),B=Q(2),G=10n**13n;
function logCore(x){assert(cmp(x,O)>=0n&&cmp(x,B)<=0n,'log range');let r=div(sub(x,O),add(x,O)),r2=mul(r,r),term=r,l=Z;for(let k=0;k<28;k++){l=add(l,div(mul(B,term),Q(2*k+1)));term=mul(term,r2)}return[l,add(l,div(mul(B,term),mul(Q(57),sub(O,r2))))]}
const l2=logCore(B);function log(x){if(cmp(x,O)<0n){let [l,h]=log(div(O,x));return[neg(h),neg(l)]}let k=0;while(cmp(x,B)>0n){x=div(x,B);k++}let [l,h]=logCore(x);return[Q(floor(mul(add(l,mul(Q(k),l2[0])),Q(G))),G),Q(ceil(mul(add(h,mul(Q(k),l2[1])),Q(G))),G)]}
let anchors=A.anchors.map(row=>{const [r,w]=row[3].split(',').map(read);const tr=add(r,div(O,r));let p=Array(17).fill(Z);p[0]=O;for(let j=0;j<16;j++){let np=Array(17).fill(Z);for(let n=0;n<=16;n++)for(let a=0;a<3;a++)if(n+a<=16)np[n+a]=add(np[n+a],mul(p[n],[O,tr,w][a]));p=np}
let independently=[log(r)[0],log(w)[0],div(log(p[16])[1],Q(32))];assert(independently.every((v,i)=>eq(v,read(row[i]))),'log/DP anchor '+row[3]);return independently});
assert(anchors.length===156&&new Set(A.anchors.map(r=>r[3])).size===156,'anchor count');
let U=Object.fromEntries(P.trials.map(x=>[x.V,read(x.selected_upper)])),sd=read(P.dimupper),L0=read(P.free_lower);
const old=[L0,read('-9449/16800'),read('-7801/16800'),read('-667/2100')],nw=[L0,read('-509753/1000000'),read('-398149/1000000'),read('-122187/500000')],Vls=[0,1,2,4];
function interval(axes,initLo=Z,initHi=Q(1,2)){let l=initLo,h=initHi,al=false,ah=false,flat=false;for(const [d,r]of axes){let sg=cmp(d,Z);if(!sg){assert(cmp(r,Z)<=0n,'infeasible');if(eq(r,Z))flat=true;continue}let t=div(r,d);if(sg>0n){if(cmp(t,l)>0n){l=t;al=true}else if(eq(t,l))al=true}else{if(cmp(t,h)<0n){h=t;ah=true}else if(eq(t,h))ah=true}}assert(cmp(l,h)<=0n,'empty');return{l,h,al,ah,flat}}
function solve(V,T,L,expect){let up=[[add(U[V],mul(T,sd)),Z]];for(let [lam,mu,lnZ]of anchors){let f=mul(T,Q(1,2)),den=sub(O,mul(f,lam));if(cmp(den,Z)>0n)up.push([div(add(U[V],mul(T,lnZ)),den),neg(div(mul(f,add(mul(lam,Q(V)),mu)),den))])}
let axes=[];for(let [a,b]of up)for(let i=0;i<4;i++)axes.push([sub(b,Q(V-Vls[i])),sub(L[i],a)]);let {l,h}=interval(axes);assert(eq(l,read(expect.Cmin))&&eq(h,read(expect.Cmax)),'C range');
let neg0=read(expect.neg),nax=up.map(([a,b])=>[sub(b,Q(V-2)),neg(add(a,mul(B,neg0)))]);let nb=interval(nax,l,h);
assert(cmp(neg0,Z)>=0n,'nonnegative');
if(cmp(neg0,Z)>0n)assert(nb.flat||(eq(nb.l,nb.h)&&(nb.al||nb.ah)),'no strict feasible reduction below selected negativity');
let M=max(Z,sub(O,mul(Q(32),h))),st=sub(O,mul(Q(4),h));assert(eq(M,read(expect.M2))&&eq(M,read(expect.strong_prob))&&eq(st,read(expect.staggered_nn_lower))&&Number(ceil(mul(Q(64),neg0)))===expect.positive_bonds,'observable fields');
return {Cmin:fmt(l),Cmax:fmt(h),neg:fmt(neg0),M2:fmt(M),staggered_nn_lower:fmt(st),activeNeg:{feasibleLo:fmt(nb.l),feasibleHi:fmt(nb.h),...{activeLo:nb.al,activeHi:nb.ah,flat:nb.flat}}}}
let rows=[],counts={Cmin:0,Cmax:0,neg:0,M2:0,rescues:0};assert(A.rows.length===42&&P.rows.length===42,'row count');
for(let i=0;i<42;i++){let r=A.rows[i],p=P.rows[i];assert(r.V===p.V&&r.T===p.T,'join');for(let k of ['Cmin','Cmax','neg','M2','strong_prob','staggered_nn_lower'])assert(eq(read(r.old[k]),read(p.matching[k])),'prior '+k);let x=solve(r.V,read(r.T),old,r.old),y=solve(r.V,read(r.T),nw,r.new);for(let k of ['Cmin','Cmax','neg','M2']){let pass=(k==='Cmax'?cmp(read(y[k]),read(x[k]))<0n:cmp(read(y[k]),read(x[k]))>0n);assert(pass===r.gains[k],'gain '+k);if(pass)counts[k]++;}if(eq(read(x.Cmin),Z)&&cmp(read(y.Cmin),Z)>0n)counts.rescues++;rows.push({V:r.V,T:r.T,old:x,new:y})}
assert(counts.Cmin===12&&counts.Cmax===3&&counts.neg===0&&counts.M2===0&&counts.rescues===4,'counts');
return {counts,anchors:anchors.map(v=>v.map(fmt)),rows}}

if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2))}
