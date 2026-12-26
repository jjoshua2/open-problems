
function independent(sel,old){
const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},parse=x=>{let s=String(x);if(s.includes("/"))return F(...s.split("/"));let [a,b=""]=s.split(".");return F(a+b,10n**BigInt(b.length))},plus=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>F(-a[0],a[1]),sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join("/"),zero=F(0),one=F(1),Z=10n**85n;
let chk=0;const ck=(c,m)=>{chk++;if(!c)throw Error(m)};
function fl(a,b){let q=a/b;if(a<0n&&a%b)q--;return q} const ce=(a,b)=>-fl(-a,b);
function floorQ(a,scale){return F(fl(a[0]*scale,a[1]),scale)} function ceilQ(a,scale){return F(ce(a[0]*scale,a[1]),scale)}
const iv=a=>[fl(a[0]*Z,a[1]),ce(a[0]*Z,a[1])],addI=(a,b)=>[a[0]+b[0],a[1]+b[1]],subI=(a,b)=>[a[0]-b[1],a[1]-b[0]],mulI=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(v.reduce((a,b)=>a<b?a:b),Z),ce(v.reduce((a,b)=>a>b?a:b),Z)]},divI=(a,b)=>{ck(b[0]>0n,"interval denominator");let v=[F(a[0]*Z,b[0]),F(a[0]*Z,b[1]),F(a[1]*Z,b[0]),F(a[1]*Z,b[1])];let lo=v.reduce((a,b)=>cmp(a,b)<0n?a:b),hi=v.reduce((a,b)=>cmp(a,b)>0n?a:b);return[fl(...lo),ce(...hi)]},scaleI=(a,m)=>mulI(a,iv(F(m)));
function expMinus(x){// alternating e^(-x/8), followed by exact directed cubed squaring
let y=iv(div(x,F(8)));ck(y[0]>=0n&&y[1]<=Z,"exp domain");let t=[Z,Z],s=[Z,Z];for(let j=1;j<=150;j++){t=divI(mulI(t,y),iv(F(j)));s=j%2?subI(s,t):addI(s,t)}let next=divI(mulI(t,y),iv(F(151)));s=[s[0]-next[1],s[1]];for(let j=0;j<3;j++)s=mulI(s,s);return s
}
function lnUnit(x){// atanh log with explicit geometric bound
ck(cmp(x,one)>=0n&&cmp(x,F(2))<=0n,"ln domain");let t=iv(div(sub(x,one),plus(x,one))),tt=mulI(t,t),term=t,sum=[0n,0n];for(let j=0;j<170;j++){sum=addI(sum,divI(term,iv(F(2*j+1))));term=mulI(term,tt)}let tail=divI(divI(term,iv(F(341))),subI([Z,Z],tt));return [2n*sum[0],2n*(sum[1]+tail[1])]
}
const log2=lnUnit(F(2));function logarithm(x){if(cmp(x,one)<0n){let g=logarithm(div(one,x));return[-g[1],-g[0]]}let n=0;while(cmp(x,F(2))>0n){x=div(x,F(2));n++}return addI(lnUnit(x),scaleI(log2,n))}
function logZ(beta,levels){// use a different shift and exact sum of intervals
let ground=levels.reduce((a,x)=>cmp(a,x[0])<0n?a:x[0],levels[0][0]),acc=[0n,0n];for(let [lev,d] of levels)acc=addI(acc,scaleI(expMinus(mul(beta,sub(lev,ground))),d));let lo=logarithm(F(acc[0],Z)),hi=logarithm(F(acc[1],Z)),shift=iv(neg(mul(beta,ground)));return[lo[0]+shift[0],hi[1]+shift[1]]
}
function checkSpectrum(k,levels){// full literal swap matrix and all dimension trace powers, uniquely determines spectrum
let n=1<<k,H=Array.from({length:n},()=>Array(n).fill(0n));for(let m=0;m<n;m++)for(let j=1;j<k;j++){let diff=((m>>0)^(m>>j))&1;let p=diff?m^(1<<0)^(1<<j):m;H[m][m]-=1n;H[p][m]+=2n}
let W=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));let trc=[];
for(let t=1;t<=n;t++){W=W.map(row=>Array.from({length:n},(_,j)=>row.reduce((a,v,i)=>a+v*H[i][j],0n)));let tr=W.reduce((a,row,i)=>a+row[i],0n),target=levels.reduce((a,[v,d])=>a+(v[0]*4n/v[1])**BigInt(t)*BigInt(d),0n);ck(tr===target,"star spectrum "+k+" "+t);trc.push(String(tr))}return trc
}
const levH=[[F(-5,4),3],[F(-3,4),2],[F(1,4),6],[F(3,4),5]],levE=[[F(-1),2],[zero,2],[F(1,2),4]],levB=[[F(-3,4),1],[F(1,4),3]],spectra=[checkSpectrum(4,levH),checkSpectrum(3,levE),checkSpectrum(2,levB)];
// partial transpose direct on first spin; iY sends |0> to -|1>, |1> to |0>
let sw=(i)=>(i>>1)|((i&1)<<1),hs=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>(sw(j)===i?2n:0n)-(i===j?1n:0n))),ps=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>(i===j?1n:0n)-(sw(j)===i?1n:0n)));
function pt(M){return M.map((row,i)=>row.map((_,j)=>M[(j&2)|(i&1)][(i&2)|(j&1)]))}
let ptH=pt(hs),ptP=pt(ps);
for(let i=0;i<4;i++)for(let j=0;j<4;j++){let sign=((i^j)&2)?-1n:1n;ck(sign*ptH[i^2][j^2]===-hs[i][j],"PT sign");ck(ptP[i].reduce((a,x,k)=>a+x*ptP[k][j],0n)===(i===j?1n:0n),"singlet PT square")}
ck(ptP.reduce((a,v,i)=>a+v[i],0n)===2n,"singlet PT trace");
let b=Array.from({length:7},(_,i)=>F(i,2)),H=b.map(x=>logZ(x,levH)),E=b.map(x=>logZ(x,levE)),B=b.map(x=>logZ(x,levB)),controls=[];
const cap=(kind,h,e,a,b)=>({kind,h,e,a,b});controls.push(cap("dimension",0,0,log2,zero));for(let h=0;h<7;h++){controls.push(cap("hub",h,0,mulI(addI(H[h],log2),iv(F(1,5))),div(b[h],F(2))));controls.push(cap("bond",h,0,addI(mulI(B[h],iv(F(2,5))),mulI(log2,iv(F(1,5)))),div(b[h],F(3))));for(let e=0;e<7;e++)controls.push(cap("mixed",h,e,addI(mulI(H[h],iv(F(4,25))),mulI(E[e],iv(F(3,25)))),plus(mul(F(2,5),b[h]),mul(F(1,5),b[e]))))}
const cut=F(-3,10),ah=x=>F(x.a[1],Z),cost=x=>plus(ah(x),mul(x.b,cut)),kinds=["dimension","bond","hub","mixed"];
for(let i=0;i<controls.length;i++){let x=controls[i],p=old.controls[i];ck(x.kind===p.kind&&x.h===p.h&&x.e===p.e&&cmp(x.b,parse(p.b))===0n,"control label/slope");ck(cmp(ah(x),parse(p.a))<=0n,"author entropy conservative");ck(cmp(cost(x),parse(p.sAtCut))<=0n,"author threshold cost conservative")}
let best=kinds.map(kind=>controls.filter(c=>c.kind===kind).reduce((a,b)=>cmp(cost(a),cost(b))<0n?a:b));let results=[];
for(let [idx,s] of sel.entries()){
let L=s.L,N=s.N,expected=old.rows[idx],id=(x,y,z)=>[x,y,z].map((v,i)=>i<2?(v+L)%L:v).join(","),edges=[],adj=new Map,hub=[],insert=[];
for(let y=0;y<L;y++)for(let x=0;x<L;x++){let A=id(x,y,0),B=id(x,y,1),ee=[0,1,2].map(t=>id(x,y,t+2));hub.push(A,B);insert.push(...ee);for(let e of ee)edges.push([A,e]);edges.push([B,id(x,y,2)],[B,id(x+1,y,3)],[B,id(x,y+1,4)])}
for(let t of [...hub,...insert])adj.set(t,new Set);for(let [a,b] of edges){ck(adj.has(a)&&adj.has(b)&&!adj.get(a).has(b),"actual edge");adj.get(a).add(b);adj.get(b).add(a)}
ck(hub.length+insert.length===N&&edges.length===6*L*L&&hub.every(a=>adj.get(a).size===3)&&insert.every(a=>adj.get(a).size===2),"degree/count");
const starsH=hub.map(x=>new Set([x,...adj.get(x)])),starsE=insert.map(x=>new Set([x,...adj.get(x)]));
for(let x of adj.keys()){let h=starsH.filter(s=>s.has(x)).length,e=starsE.filter(s=>s.has(x)).length;ck(2*h+e===5&&h+(hub.includes(x)?1:0)===2&&adj.get(x).size+(insert.includes(x)?1:0)===3,"site cover")}
for(let [a,b] of edges){ck(starsH.filter(s=>s.has(a)&&s.has(b)).length===1&&starsE.filter(s=>s.has(a)&&s.has(b)).length===1,"independent edge cover")}
let U=parse(s.U),ll=parse(s.Lphys),gap=sub(cut,U),den=sub(neg(ll),cut),hi=neg(cut),pp=div(sub(U,ll),sub(hi,ll)),qq=div(sub(cut,ll),sub(hi,ll));
let gr={global:str(div(gap,den)),meanBond:str(mul(F(5,6),gap)),fraction:str(mul(F(5,3),gap))};
let kl=plus(mul(pp,F(logarithm(div(pp,qq))[0],Z)),mul(sub(one,pp),F(logarithm(div(sub(one,pp),sub(one,qq)))[0],Z)));
gr.pureNat=str(floorQ(kl,10n**12n));gr.pureBits=str(floorQ(div(kl,F(log2[1],Z)),10n**12n));gr.pinsker=str(floorQ(mul(F(2),mul(sub(qq,pp),sub(qq,pp))),10n**12n));
for(let k of Object.keys(gr))ck(gr[k]===expected.ground[k],"ground "+k);
let thresholds=best.map((x,i)=>{let t=floorQ(div(gap,cost(x)),1000000n),next=plus(t,F(1,1000000));ck(str(t)===expected.thresholds[i].T&&str(next)===expected.thresholds[i].next,"threshold exact");ck(cmp(mul(t,x.b),one)<0n&&cmp(mul(t,cost(x)),gap)<0n&&cmp(mul(next,cost(x)),gap)>=0n,"threshold signs");return {kind:x.kind,T:str(t),next:str(next),h:x.h,e:x.e}});
let thermal=[];for(let o of expected.thermal){let T=parse(o.T),forms={};for(let kind of kinds){let valid=controls.filter(x=>x.kind===kind&&cmp(mul(T,x.b),one)<0n),eu=x=>div(plus(U,mul(T,ah(x))),sub(one,mul(T,x.b))),pick=valid.reduce((a,b)=>cmp(eu(a),eu(b))<=0n?a:b),v=eu(pick),g=sub(cut,v);if(cmp(g,zero)<0n)g=zero;
let res={global:str(floorQ(div(g,den),10n**12n)),meanBond:str(floorQ(mul(F(5,6),g),10n**12n)),fraction:str(floorQ(mul(F(5,3),g),10n**12n)),strict:cmp(g,zero)>0n};
let oldF=o.forms[kind];if(cmp(T,zero)>0n)ck(pick.h===oldF.h&&pick.e===oldF.e,"thermal best reference label");ck(cmp(v,parse(oldF.Eupper))<=0n,"thermal energy upper");for(let k of Object.keys(res))ck(res[k]===oldF[k],"thermal "+kind+" "+o.T+" "+k);forms[kind]=res}
let mx=Object.values(forms).reduce((a,b)=>cmp(parse(a.global),parse(b.global))>=0n?a:b);ck(mx.global===o.best,"best");ck((cmp(parse(mx.global),parse(forms.dimension.global))>0n)===o.improvesDimension&&(cmp(parse(mx.global),parse(forms.hub.global))>0n)===o.improvesHub&&(!forms.dimension.strict&&mx.strict)===o.rescue,"counts");thermal.push({T:o.T,forms,best:mx.global,improvesDimension:o.improvesDimension,improvesHub:o.improvesHub,rescue:o.rescue})}
results.push({id:s.id,N,edges:edges.length,hubStars:starsH.length,edgeStars:starsE.length,ground:gr,thresholds,thermal})}
return {spectra,controls:controls.length,checks:chk,rows:results};
}
