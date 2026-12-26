function hubbardRamp(mom,attr,ext,ground,Lrows){
const A=(x,m)=>{if(!x)throw Error(m||"assert")},g=(a,b)=>b?g(b,a%b):a<0n?-a:a,F=(a,b=1n)=>{if(b<0n){a=-a;b=-b}A(b!==0n);let k=g(a,b);return[a/k,b/k]},p=x=>F(...String(x).split("/").map(BigInt)),I=x=>F(BigInt(x)),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>!lt(a,b)&&!lt(b,a),min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,Z=I(0),O=I(1),str=a=>a.join("/"),floor=(n,d)=>n/d-(n%d<0n?1n:0n),ceil=(n,d)=>-floor(-n,d);
const clip=a=>min(O,max(Z,a)),out=a=>String(ceil(a[0]*10n**12n,a[1])),sq=a=>mul(a,a);
function root(n){if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function sqrtup(a,S=10n**20n){A(a[0]>=0n);return F(root(floor(a[0]*S*S,a[1]))+1n,S)}
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-k+j)/BigInt(j);return x}
const Q=10n**50n;
function expsum(n){let t=Q,s=Q;for(let k=1n;k<=240n;k++){t=floor(t*BigInt(n),k);s+=t}return s}
const Tnames=["0","1/100","1/40","1/20","1/10","1/5","1/2","1","2"],results=[],donorMeta=[],normMeta=[];let counts={high:{n:0,ramp:0,hybrid:0,recursive:0,nonwins:0},low:{n:0,ramp:0,hybrid:0,recursive:0,nonwins:0}};
for(let [n,U] of [[32,2],[32,4],[32,6],[32,8],[28,8]]){
let id="Hubbard/square_64_P_"+n+"_"+U,model=mom.rows.find(x=>x.id===id&&x.T==="0"),upper=p(model.Fp),dim=choose(64,n)**2n;A(expsum(85)>dim*Q);
let actual=Lrows.filter(r=>r.n===n).map(r=>({u:r.U,L:p(r.total),name:r.id}));let K0=sub(p(model.Fdiag),F(BigInt(U*n*n),64n));actual.push({u:0,L:K0,name:"exact finite free canonical kinetic"});
for(let kind of ["high","low"]){
let lines=[];for(let x of actual){if(kind==="high"&&x.u<U)lines.push({s:I(U-x.u),L:x.L,name:x.name});if(kind==="low"&&x.u>U)lines.push({s:I(x.u-U),L:sub(x.L,I((x.u-U)*n)),name:x.name});}
if(kind==="low")for(let r of ["1/16","1/8","1/4","1/2","3/4","1"]){let t=p(r),s=sub(add(I(U-8),mul(I(8),t)),div(I(8),t));if(lt(s,Z)){let L=sub(I(-4*(64-2*n)),mul(I(8*n),t));lines.push({s:sub(Z,s),L:add(L,mul(s,I(n))),name:"certified auxiliary weighted absolute row r="+r})}}
A(lines.length>0);
let levels=Array.from({length:n+1},(_,b)=>lines.reduce((a,x)=>{let v=add(x.L,mul(x.s,I(b)));return a===null||lt(a.v,v)?{v,name:x.name}:a},null));donorMeta.push({id,kind,lines:lines.map(x=>({name:x.name,L:str(x.L),s:str(x.s)})),levelFloors:levels.map(x=>[x.name,str(x.v)])});
const mean=(E)=>lines.reduce((a,x)=>min(a,max(Z,div(sub(E,x.L),x.s))),I(n));
let Rtab=Array.from({length:n},()=>Array(n+1).fill(null));
const w=(c)=>sqrtup(I(64*(n-c)*(c+1)),10n**6n);
for(let a=0;a<n;a++)for(let b=a+1;b<=n;b++){let basis=Z,block=Z;for(let c=a;c<=b;c++){let up=c<b?8*(n-c):0,dn=c>a?8*c:0;basis=max(basis,I(up+dn));let v=Z;if(c<b)v=add(v,w(c));if(c>a)v=add(v,w(c-1));block=max(block,v)}let d=I((b-a)**2);Rtab[a][b]={basis:div(basis,d),block:div(block,d),best:div(min(basis,block),d)}}
normMeta.push({id,kind,adj:Array.from({length:n},(_,i)=>str(w(i))),rowExamples:[str(Rtab[0][n].basis),str(Rtab[0][n].block)]});
function cert(E){let m=mean(E),base=[O],ramp=[O],direct=[O],hybrid=[O],choice=[null],rchoice=[null],global=[O],single=[O];for(let b=1;b<=n;b++){let M=clip(div(m,I(b)));base.push(M);let rb=M,hb=M,gb=M,db=M,sb=M,rc=null,hc=null;for(let a=0;a<b;a++){let delta=sub(levels[a+1].v,E);if(!lt(Z,delta))continue;let fac=div(Rtab[a][b].best,mul(I(2),delta)),r=mul(fac,ramp[a]),h=mul(fac,hybrid[a]);if(lt(fac,gb))gb=fac;sb=min(sb,mul(fac,base[a]));if(lt(r,rb)){rb=r;rc={a,mode:"ramp",factor:str(fac),delta:str(delta),donor:levels[a+1].name}}if(lt(h,hb)){hb=h;hc={a,mode:"ramp",factor:str(fac),delta:str(delta),donor:levels[a+1].name}}}
let delta=sub(levels[b].v,E);if(lt(Z,delta)){let B=I(64*(n-b+1)*b),fac=div(B,add(B,sq(delta))),h=mul(fac,hybrid[b-1]);db=min(db,fac);sb=min(sb,mul(fac,base[b-1]));if(lt(h,hb)){hb=h;hc={a:b-1,mode:"local Schur",factor:str(fac),delta:str(delta),donor:levels[b].name}}}
ramp.push(rb);hybrid.push(min(hb,rb));global.push(gb);direct.push(db);single.push(sb);choice.push(hc);rchoice.push(rc);}
return {ramp,hybrid,global,direct,single,base,choice,rchoice};}
let thresholds=kind==="high"?[Math.ceil(n/2),Math.ceil(3*n/4),n-4,n]:[n,n-2,n-4,n-8];
for(let T of Tnames){let t=p(T),priorM=mom.rows.find(x=>x.id===id&&eq(p(x.T),t)),FU=priorM?p(priorM.Fupper):upper,ex=ext.rows.find(x=>x.id===id.slice(8)&&x.event===(kind==="high"?n:0)&&eq(p(x.T),t)),gr=ground.rows.find(x=>x.id===id.slice(8)&&x.event===(kind==="high"?n:0));
let thermalBudget=mul(t,I(85));if(ex)thermalBudget=min(thermalBudget,p(ex.new_energy));let Emean=min(add(FU,mul(t,I(85))),add(upper,thermalBudget)),M=mean(Emean),priorAttr=n===32?[4,8].includes(U)?attr.find(x=>x.p===32&&x.u===U&&eq(p(x.T),t)):null:null;
if(kind==="high"){M=min(M,F(BigInt(n*n),64n));if(priorM&&priorM.Dbound!==null)M=min(M,mul(I(64),p(priorM.Dbound)));if(priorAttr)M=min(M,sub(I(n),mul(I(64),p(priorAttr.selected[0]))));}
else if(priorAttr)M=min(M,mul(I(64),p(priorAttr.selected[1])));
let priorBase=thresholds.map(b=>clip(div(M,I(b)))),matched=priorBase.slice();
if(gr){let j=thresholds.indexOf(n);A(j>=0);let B=ex?p(ex.weightedB):p(ext.rows.find(x=>x.id===gr.id&&x.event===gr.event).weightedB),oldB=p(gr.B);let L=p(gr.L);let delta=sub(L,upper);
if(lt(Z,delta))for(let BB of [B,oldB]){let a2=sq(delta),den=add(BB,a2),C=div(BB,den),k=lt(BB,mul(I(3),a2))?div(add(delta,sqrtup(den)),mul(I(2),den)):div(mul(I(2),mul(BB,delta)),sq(den));matched[j]=min(matched[j],clip(add(C,mul(k,thermalBudget))));}
matched[j]=min(matched[j],T==="0"?p(ext.rows.find(x=>x.id===gr.id&&x.event===gr.event).ground_weighted):ex?p(ex.combined):O)}
let bestR=matched.slice(),bestH=matched.slice(),bestD=matched.slice(),bestG=matched.slice(),bestS=matched.slice(),rc=thresholds.map(()=>null),hc=thresholds.map(()=>null);
for(let k of T==="0"?[0]:[86,90,96,104,112,128]){let E=T==="0"?upper:add(FU,mul(t,I(k))),tail=T==="0"?Z:clip(F(dim*Q,expsum(k)));let rr=cert(E);
for(let [j,b] of thresholds.entries()){let r=clip(add(rr.ramp[b],tail)),h=clip(add(rr.hybrid[b],tail)),d=clip(add(rr.direct[b],tail)),g=clip(add(rr.global[b],tail));if(lt(r,bestR[j])){bestR[j]=r;rc[j]={k,E:str(E),tail:str(tail),steps:rr.rchoice.slice(0,b+1)}}if(lt(h,bestH[j])){bestH[j]=h;hc[j]={k,E:str(E),tail:str(tail),steps:rr.choice.slice(0,b+1)}}bestD[j]=min(bestD[j],d);bestG[j]=min(bestG[j],g);bestS[j]=min(bestS[j],clip(add(rr.single[b],tail)));}
}
for(let [j,b] of thresholds.entries()){let r=lt(bestR[j],matched[j]),h=lt(bestH[j],matched[j]),rec=lt(bestH[j],min(bestS[j],min(bestD[j],bestG[j])));counts[kind].n++;counts[kind].ramp+=r;counts[kind].hybrid+=h;counts[kind].recursive+=rec;counts[kind].nonwins+=!h;results.push({id,kind,T,event:kind==="high"?">="+b:"<="+(n-b),b,matched12:out(matched[j]),markov12:out(priorBase[j]),globalRamp12:out(bestG[j]),directSchur12:out(bestD[j]),singleLocalized12:out(bestS[j]),recursiveRamp12:out(bestR[j]),hybrid12:out(bestH[j]),strictRamp:r,strictHybrid:h,recursiveGain:rec,priorExtreme:gr&&b===n?true:false,rampChoice:rc[j],hybridChoice:hc[j]})}
}
}}
return {counts,results,donorMeta,normMeta};
}
function controls(){
function geom(L){let e=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++){let i=x+L*y;e.push([i,((x+1)%L)+L*y],[i,x+L*((y+1)%L)])}if(new Set(e.map(([i,j])=>[i,j].sort((a,b)=>a-b).join(","))).size!==2*L*L)throw Error("graph");return e}
const pop=x=>(x>>>0).toString(2).replace(/0/g,"").length,A=(x,m)=>{if(!x)throw Error(m||"control")};let E=geom(8),deg=Array(64).fill(0);for(let [i,j] of E){deg[i]++;deg[j]++}A(deg.every(x=>x===4));let L=4,N=16,p=2,words=Array.from({length:1<<N},(_,i)=>i).filter(i=>pop(i)===p),edges=geom(L),count=0,hops=0,levels=Array.from({length:p+1},()=>[0,0,0,0]),blocks=Array.from({length:p},()=>({up:0,dn:0}));
for(let u of words)for(let v of words){let d=pop(u&v),r=[0,0,0];for(let spin=0;spin<2;spin++){let x=spin?v:u,y=spin?u:v;for(let [i,j] of edges)for(let [a,b] of [[i,j],[j,i]])if((x>>b&1)&&!(x>>a&1)){let z=x^(1<<a)^(1<<b),delta=pop(z&y)-d;A([-1,0,1].includes(delta));let occA=(x>>a&1)+(y>>a&1),occB=(x>>b&1)+(y>>b&1);if(delta===1)A(occA===1&&occB===1);if(delta===-1)A(occA===0&&occB===2);if(delta===0)A((occA===0&&occB===1)||(occA===1&&occB===2));r[delta+1]++;hops++}}
A(r[2]<=8*(p-d)&&r[0]<=8*d&&r[1]<=4*(N-2*p)+8*d);for(let i=0;i<3;i++)levels[d][i]=Math.max(levels[d][i],r[i]);levels[d][3]++;if(d<p)blocks[d].up=Math.max(blocks[d].up,r[2]);if(d>0)blocks[d-1].dn=Math.max(blocks[d-1].dn,r[0]);count++;}
A(count===14400);for(let i=0;i<p;i++)A(blocks[i].up*blocks[i].dn<=64*(p-i)*(i+1));let toy={levels,blocks,count,hops};return{actualEdges:E.length,actualDegree:4,toy,formula:"ΔD=n_other(dest)-n_other(src); all directed neighboring occupancy cases"};
}
if(typeof module!=='undefined')module.exports={hubbardRamp,controls};
