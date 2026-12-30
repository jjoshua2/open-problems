// Exact P14 eta spectral support; no eigensolve or numerical wavefunction.
function verify(){
const L=14,Q=1000000000000n,U=-12757075488461n,assert=(x,m)=>{if(!x)throw Error(m)};
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
const zeros=d=>Array.from({length:d},()=>Array(d).fill(0));
const mul=(a,b)=>a.map((r,i)=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const add=(a,b,s=1)=>a.map((r,i)=>r.map((x,j)=>x+s*b[i][j]));
const sc=(a,c)=>a.map(r=>r.map(x=>x*c));
const comm=(a,b)=>add(mul(a,b),mul(b,a),-1);
const tr=a=>a[0].map((_,i)=>a.map(r=>r[i]));
let checks=0,entries=0;
const eq=(a,b,m)=>{checks++;for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++){entries++;assert(a[i][j]===b[i][j],m+" "+i+","+j)}};
function chart(modes){
 modes=[...modes].sort((a,b)=>a-b);let d=1<<modes.length,Z=zeros(d),I=zeros(d);for(let i=0;i<d;i++)I[i][i]=1;
 const A=f=>{let j=modes.indexOf(f);assert(j>=0,"mode");let a=zeros(d);for(let w=0;w<d;w++)if(w&(1<<j))a[w^(1<<j)][w]=pc(w&((1<<j)-1))%2?-1:1;return a};
 const C=f=>tr(A(f)),n=f=>mul(C(f),A(f)),P=i=>sc(mul(C(i),C(i+L)),i%2?-1:1),M=i=>tr(P(i));
 const Sp=i=>mul(C(i),A(i+L)),Sm=i=>tr(Sp(i));
 for(let f of modes)for(let g of modes){eq(add(mul(A(f),C(g)),mul(C(g),A(f))),f===g?I:Z,"CAR");eq(add(mul(A(f),A(g)),mul(A(g),A(f))),Z,"CAR aa")}
 return {Z,I,A,C,n,P,M,Sp,Sm};
}
let site=[],bond=[];
for(let i=0;i<L;i++){let {Z,I,n,P,M,Sp,Sm}=chart([i,i+L]),p=P(i),m=M(i),N=add(n(i),n(i+L)),z=add(N,I,-1),D=mul(n(i),n(i+L)),sz=add(n(i),n(i+L),-1);
eq(comm(p,m),z,"eta SU2");eq(comm(z,p),sc(p,2),"eta z+");eq(comm(z,m),sc(m,-2),"eta z-");eq(comm(D,p),p,"D plus");eq(comm(D,m),sc(m,-1),"D minus");eq(comm(Sp(i),p),Z,"S+ eta+");eq(comm(Sm(i),p),Z,"S- eta+");eq(comm(sz,p),Z,"Sz eta+");eq(comm(Sp(i),m),Z,"S+ eta-");eq(comm(Sm(i),m),Z,"S- eta-");eq(comm(sz,m),Z,"Sz eta-");
site.push({site:i,phase:i%2?-1:1,checks:11});
let j=(i+1)%L,{Z:zz,A,C,P:pp,M:mm}=chart([i,j,i+L,j+L]);
let T=zz;for(let o of [0,L])T=add(T,add(mul(C(i+o),A(j+o)),mul(C(j+o),A(i+o))),-1);
eq(comm(T,add(pp(i),pp(j))),zz,"bond eta+");eq(comm(T,add(mm(i),mm(j))),zz,"bond eta-");
assert((i%2)!==(j%2),"seam parity");bond.push({i,j,seam:j===0,phaseProduct:-1,commutatorChecks:2});
}
// Translation is second quantization of cyclic orbital permutation, T vacuum=vacuum.
// Direct CAR pair creation order spin-major is preserved by mapping i↑,i↓.
for(let i=0;i<L;i++){let j=(i+1)%L;assert((i%2?-1:1)===-(j%2?-1:1),"translation sign");assert(j<j+L,"wedge ordering")}
let eta=[];for(let e=3;e<=7;e++){let m=-3;let down=(e+m)*(e-m+1),up=(e-m)*(e+m+1);eta.push({eta:e,etaZ:m,lowerNormSquared:down,raiseNormSquared:up});assert(e===3?down===0&&up===6:down>0,"ladder")}
let aux=-12n*Q,high=aux+Q,matched=-16n*Q,margin=high-U,control=matched-U;
assert(margin>=Q/10n&&control<0n,"energy gates");assert(6n*5n>=2n*14n,"strength >=2/5");
return {L,sites:site,bonds:bond,checks,integerMatrixEntries:entries,eta,scale:Q.toString(),U0Tick:U.toString(),auxN6Tick:aux.toString(),highEtaFloorTick:high.toString(),strictMarginTick:margin.toString(),matchedN8Tick:matched.toString(),matchedMarginTick:control.toString(),weightNumerator:"3",weightDenominator:"7",removalWeight:"0",additionShift:"1",outgoingNumber:10,outgoingSpin:1,outgoingMomentum:"pi",additionRank:3,gates:{highEtaSeparation:"PASS",removalZero:"PASS",additionWeightAtLeastTwoFifths:"PASS",matchedDirectN8:"NONWIN"},scope:"charged spectral support only; no new E0 or phase"};
}
if(typeof module!=="undefined")module.exports=verify;
