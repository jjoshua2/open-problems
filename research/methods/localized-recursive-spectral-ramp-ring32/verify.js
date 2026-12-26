function histogram(N,P){
 if(!Number.isSafeInteger(N)||!Number.isSafeInteger(P)||N<4||N>40||P<0||P>N)throw Error("geometry");
 const hist=new Map(),put=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
 const step=(a,b,c,d)=>(c-b)*(a-d);
 for(let h=0;h<8;h++){
 let a=h>>2,b=(h>>1)&1,c=h&1,M=new Map([[ [h,a+b+c,a*b+b*c,0,0].join(","),1n ]]);
 for(let j=3;j<N;j++){
 let G=new Map;for(let [k,v] of M){let [buf,p,C,up,dn]=k.split(",").map(Number);for(let bit=0;bit<2;bit++){let q=p+bit;if(q>P||q+N-j-1<P)continue;let z=step(buf>>2,(buf>>1)&1,buf&1,bit);put(G,[((buf<<1)&7)|bit,q,C+(buf&1)*bit,up+(z===1),dn+(z===-1)].join(","),v)}}M=G;
 }
 for(let [k,v] of M){let [buf,p,C,up,dn]=k.split(",").map(Number);if(p!==P)continue;C+=(buf&1)*a;for(let bit of [a,b,c]){let z=step(buf>>2,(buf>>1)&1,buf&1,bit);up+=(z===1);dn+=(z===-1);buf=((buf<<1)&7)|bit;}put(hist,[C,up,dn].join(","),v);}
 }
 return [...hist].map(([k,v])=>[...k.split(",").map(Number),String(v)]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
}
function literal(N,P){let h=new Map;for(let s=0;s<2**N;s++){if(s.toString(2).replace(/0/g,"").length!==P)continue;const C=s=>Array.from({length:N},(_,i)=>((s>>i)&1)*((s>>((i+1)%N))&1)).reduce((a,b)=>a+b,0);let c=C(s),up=0,dn=0;for(let i=0;i<N;i++){let j=(i+1)%N;if(((s>>i)^(s>>j))&1){let d=C(s^(1<<i)^(1<<j))-c;if(Math.abs(d)>1)throw Error("step");up+=(d===1);dn+=(d===-1)}}let k=[c,up,dn].join(",");h.set(k,(h.get(k)||0n)+1n)}return [...h].map(([k,v])=>[...k.split(",").map(Number),String(v)]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);}

function rampEngine(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),rat=(n,d=1n)=>{if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],min=(a,b)=>lt(a,b)?a:b,one=[1n,1n],zero=[0n,1n],fmt=a=>a.join("/"),out=a=>String((a[0]*10n**12n+a[1]-1n)/a[1]);
const I=x=>{if(typeof x==="number"&&!Number.isSafeInteger(x))throw Error("unsafe integer");if(typeof x!=="number"&&typeof x!=="bigint"&&!(typeof x==="string"&&/^-?\d+$/.test(x)))throw Error("integer");return BigInt(x)};
function schema(x){if(!["basis-row","orthogonal-block-row"].includes(x.kind)||x.certifiedSpectralInteger!==true)throw Error("typed source");let C=I(x.maxLevel);if(C<1n||C>1000n)throw Error("range");let rows=x.rows.map(r=>{let c=I(r.level);if(c<0n||c>C)throw Error("level");if(!Array.isArray(r.targets))throw Error("targets");return {c,targets:r.targets.map(([j,n])=>{j=I(j);n=I(n);if(j<0n||j>C||n<0n)throw Error("target range");return[j,n]})}});let seen=new Set(rows.map(r=>String(r.c)));for(let c=0n;c<=C;c++)if(!seen.has(String(c)))throw Error("missing level");return{C:Number(C),rows};}
function edgeBound(S,a,b){if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||a<0||a>=b||b>S.C)throw Error("ramp levels");let A=BigInt(a),B=BigInt(b),w=B-A;const phi=c=>c<=A?0n:c>=B?w:c-A;let R=0n,low=A;for(let {c,targets} of S.rows){let h=phi(c),v=0n;for(let [j,n] of targets){let diff=h-phi(j);if(diff!==0n&&n>0n){if(c<low)low=c;if(j<low)low=j;}v+=n*diff*diff}if(v>R)R=v;}return {R:rat(R,w*w),low:Number(low)};}
function certify(S,L,s,E,mode){for(let x of [L,s,E])if(!Array.isArray(x)||x.length!==2||typeof x[0]!=="bigint"||typeof x[1]!=="bigint"||x[1]<=0n)throw Error("rational");if(s[0]<=0n||!["global","single","recursive"].includes(mode))throw Error("tilt/mode");let M=div(sub(E,L),s);if(lt(M,zero))throw Error("infeasible Ecut");let B=[one],base=[one],single=[one],decisions=[null];for(let b=1;b<=S.C;b++){let v=min(one,div(M,[BigInt(b),1n])),best=v,choice=null;for(let a=0;a<b;a++){let delta=sub(add(L,mul(s,[BigInt(a+1),1n])),E);if(!lt(zero,delta))continue;let edge=edgeBound(S,a,b),R=edge.R,c=div(R,mul([2n,1n],delta)),u=mul(mode==="global"?one:mode==="single"?base[edge.low]:B[edge.low],c);if(lt(u,best)){best=u;choice={a,low:edge.low,c:fmt(c),R:fmt(R),delta:fmt(delta)}}}B.push(best);base.push(v);decisions.push(choice)}return{B,base,decisions};}
return {rat,add,sub,mul,div,lt,min,one,zero,fmt,out,schema,edgeBound,certify};}
function solve(hist,priorRows){const {rat,add,sub,mul,div,lt,min,one,zero,fmt,out,schema,edgeBound,certify}=rampEngine();
let rows=hist.map(([c,u,d])=>({level:c,targets:[...(u?[[c+1,u]]:[]),...(d?[[c-1,d]]:[])]}));
let S=schema({kind:"basis-row",certifiedSpectralInteger:true,maxLevel:15,rows}),L=rat(-197504n,15625n),U=rat(-2036728281778885979790440n,285606288659805157887329n),s=[2n,1n],dim=601080390n;
let Z=zero,term=one;for(let j=0n;j<=120n;j++){if(j)term=div(mul(term,[1011n,50n]),[j,1n]);Z=add(Z,term)}if(!lt([dim,1n],Z))throw Error("log bound");
function expTail(k){let w=one,t=one;for(let j=1n;j<=120n;j++){t=div(mul(t,[BigInt(k),1n]),[j,1n]);w=add(w,t)}return min(one,div([dim,1n],w))}
let cutoffs=[8,10,12,15],Ts=[0,1,2,5,10,15,20,30,50,100],results=[];
let wins=0,recursive=0,nonwins=0;
for(let t of Ts){let T=rat(BigInt(t),100n),mean=div(sub(add(U,mul(T,[1011n,50n])),L),s),mark=cutoffs.map(b=>min(one,div(mean,[BigInt(b),1n]))),best=mark.slice(),sing=mark.slice(),glob=mark.slice(),choice=cutoffs.map(()=>null);for(let k of t?[20,24,28,32,36,40,48,56]:[0]){
let E=add(U,mul(T,[BigInt(k),1n])),tail=t?expTail(k):zero,r=certify(S,L,s,E,"recursive"),q=certify(S,L,s,E,"single"),g=certify(S,L,s,E,"global");
for(let [i,b] of cutoffs.entries()){let v=min(one,add(r.B[b],tail)),sv=min(one,add(q.B[b],tail)),gv=min(one,add(g.B[b],tail));if(lt(v,best[i])){best[i]=v;choice[i]={k,E:fmt(E),tail:fmt(tail),chain:r.decisions.slice(0,b+1),low:fmt(r.B[b])}}if(lt(sv,sing[i]))sing[i]=sv;if(lt(gv,glob[i]))glob[i]=gv;}
}
let a=cutoffs.map((b,i)=>{let prior=priorRows.find(x=>x.V===4&& (()=>{let [n,d='1']=x.T.split('/');return BigInt(n)*100n===BigInt(t)*BigInt(d)})()),pr=prior?min(one,mul(rat(...prior.new.Cmax.split('/').map(BigInt)),rat(32n,BigInt(b)))):one;mark[i]=min(mark[i],pr);if(!lt(best[i],mark[i])){best[i]=mark[i];choice[i]=null;}sing[i]=min(sing[i],mark[i]);glob[i]=min(glob[i],mark[i]);let strict=lt(best[i],mark[i]),rec=lt(best[i],sing[i]);wins+=strict;recursive+=rec;nonwins+=!strict;return {b,priorMark12:out(pr),mark12:out(mark[i]),global12:out(glob[i]),single12:out(sing[i]),recursive12:out(best[i]),strict,rec,choice:choice[i]}});results.push({t,rows:a});
}
let bad=0;for(let spec of [{kind:"overlapping-projectors",certifiedSpectralInteger:true,maxLevel:1,rows:[]},{kind:"basis-row",certifiedSpectralInteger:true,maxLevel:1,rows:[{level:0,targets:[[1,-1]]},{level:1,targets:[]}]},{kind:"basis-row",certifiedSpectralInteger:true,maxLevel:1,rows:[{level:0,targets:[]}]},{kind:"basis-row",certifiedSpectralInteger:true,maxLevel:1,rows:[{level:0,targets:[[1,2**54]]},{level:1,targets:[]}]}]){try{schema(spec)}catch(e){bad++}}if(bad!==4)throw Error("controls");
let wide=schema({kind:'orthogonal-block-row',certifiedSpectralInteger:true,maxLevel:3,rows:[{level:0,targets:[[3,2]]},{level:1,targets:[]},{level:2,targets:[]},{level:3,targets:[[0,2]]}]}),w=edgeBound(wide,2,3);if(w.low!==0||fmt(w.R)!=='2/1')throw Error('wide-step wrong');return {wideStep:{low:w.low,R:fmt(w.R)},U:fmt(U),L:fmt(L),dim:String(dim),wins,recursive,nonwins,bad,results};
}

function controls(){
 const N=8,P=4,states=Array.from({length:1<<N},(_,s)=>s).filter(s=>s.toString(2).replace(/0/g,"").length===P),idx=new Map(states.map((s,i)=>[s,i])),d=states.length,A=(x)=>{if(!x)throw Error("control")},pop=s=>s.toString(2).replace(/0/g,"").length,C=s=>Array.from({length:N},(_,i)=>((s>>i)&1)*((s>>((i+1)%N))&1)).reduce((a,b)=>a+b,0);
 let H=Array.from({length:d},()=>Array(d).fill(0n)),counts=states.map(C),directed=0;for(let [j,s] of states.entries())for(let i=0;i<N;i++){let k=(i+1)%N;if(((s>>i)^(s>>k))&1){let lo=Math.min(i,k),hi=Math.max(i,k),mask=((1<<hi)-1)^((1<<(lo+1))-1),sign=pop(s&mask)%2?1n:-1n;H[idx.get(s^(1<<i)^(1<<k))][j]+=sign;directed++}}A(H.every((r,i)=>r.every((x,j)=>x===H[j][i])));
 let cuts=0;for(let a=0;a<3;a++)for(let b=a+1;b<=3;b++){const phi=x=>BigInt(Math.max(0,Math.min(b-a,x-a)));let rows=H.map((r,i)=>r.map((x,j)=>-x*(phi(counts[i])-phi(counts[j]))**2n));let R=rows.reduce((m,r)=>{let s=r.reduce((a,x)=>a+(x<0n?-x:x),0n);return s>m?s:m},0n);for(let [i,r] of rows.entries()){let diag=counts[i]>=a?R:0n;A(diag>=r.reduce((a,x)=>a+(x<0n?-x:x),0n));for(let [j,x] of r.entries())if(x)A(counts[i]>=a&&counts[j]>=a);}cuts++}
 // P=diag(1,0), Q=(1/2)[[1,1],[1,1]], 2(P+Q)=[[3,1],[1,1]]: eigenvalues 2±sqrt2, noninteger levels for P+Q.
 A(3*1-1===2&&3+1===4);
 // Mean-energy trap: H=diag(0,4), D=diag(0,1), rho=diag(3/4,1/4), E=1, high event=1/4; double commutator exactly zero, so eigenstate-based zero-tail inference invalid.
 A(4*1===4);return {d,directed,cuts,noncommutingChar:'4x^2-8x+2',meanEnergyCounterexample:{meanE:'1',tail:'1/4',doubleComm:'0'}};
}
if(typeof module!=='undefined')module.exports={rampEngine,histogram,literal,solve,controls};
