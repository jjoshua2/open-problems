function verify(T,G,H,I,R,S){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a||1n};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]};
function parse(s){let x=String(s);if(x.includes('/'))return Q(...x.split('/'));if(x.includes('.')){let sign=x.startsWith('-')?-1n:1n;x=x.replace('-','');let [a,b]=x.split('.');return Q(sign*BigInt(a+b),10n**BigInt(b.length))}return Q(x)}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,fmt=a=>a[1]===1n?String(a[0]):a.join('/');
const Z=Q(0),O=Q(1),D=10n**40n;function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=D)=>neg(fl(neg(a),d));
function isqrt(n){if(n<0n)throw Error('sqrt');if(n===0n)return 0n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function sqUp(a){return Q(isqrt(a[0]*D*D/a[1])+1n,D)}
const asrt=(x,msg)=>{if(!x)throw Error(msg||'assert')};
function expNeg(x){asrt(cmp(x,Z)>=0n);let m=Number((x[0]+x[1]-1n)/x[1]);m=Math.max(m,1);let y=div(x,Q(m)),t=O,s=O;for(let j=1;j<=50;j++){t=div(mul(t,y),Q(j));s=add(s,t)}let u=add(s,mul(div(mul(t,y),Q(51)),Q(52,51)));let lo=fl(div(O,u)),hi=ce(div(O,s)),l=O,h=O;for(let j=0;j<m;j++){l=fl(mul(l,lo));h=ce(mul(h,hi))}return[l,h]}
function sf(A,x){let p=O,t=O;for(let j=1;j<A;j++){t=div(mul(t,x),Q(j));p=add(p,t)}let [l,h]=expNeg(x);return[fl(mul(p,l)),ce(mul(p,h))]}
function shell(n){let s=0,k=1;while(n){let a=Math.min(n,k);s+=a*k;n-=a;k++}return s}

const pow=(x,n)=>Q(x[0]**BigInt(n),x[1]**BigInt(n));let out=[];
for(let row of T){let id=row.id,z=row.z,q=I.targets.find(x=>x.id===id),N=q.n,A=row.A,w=parse(q.w),src=S.find(x=>x.id===id);asrt(src.sha===src.live&&src.sha===I.sources.find(x=>x.id===id).sha&&src.params.N_up===q.a&&src.params.N_dn===q.b&&cmp(parse(src.params.omega),w)===0n);
let Yhi=O,exc=parse(row.exc_upper),ar;
if(z==='ground')ar=G.find(x=>x.id===id);
else{let r=R.thermal.find(x=>x.id===id&&String(x.betaomega)===z);Yhi=parse(r.COM_y[1]);ar=H.find(x=>x.id===id&&x.z===z)}
let c0=Q(1,N-1),clo=div(c0,Yhi),f=pow(div(O,add(O,c0)),A),freeAlo=max(Z,sub(sub(O,f),exc)),freeAhi=min(O,add(sub(O,f),exc)),Aupper=ar?(z==='ground'?parse(ar.upper):parse(ar.collective_event[1])):O;
asrt(cmp(freeAlo,Z)>0n&&cmp(Aupper,Z)>0n);
let cases=[];
for(let t of row.cases){let x=parse(t.Y_cut),base=parse(t.actual_lower);asrt(cmp(mul(clo,x),O)>=0n,'cx threshold');
 let [sl,sh]=sf(A,x),[rl,rh]=sf(A,mul(add(O,c0),x)),jl=max(Z,sub(sub(sl,mul(f,rh)),exc)),jh=min(O,add(sub(sh,mul(f,rl)),exc));
 let actualJoint=base,actualCond=min(O,div(actualJoint,Aupper)),freeCondHi=min(O,div(jh,freeAlo)),freeCondLo=max(Z,div(jl,freeAhi));
 let actualAcondB=cmp(base,Z)>0n?sub(O,expNeg(mul(clo,x))[1]):null,freeBlo=max(Z,sub(sl,exc)),freeBhi=min(O,add(sh,exc)),freeAcondBhi=cmp(freeBlo,Z)>0n?min(O,div(jh,freeBlo)):O;
 let gJ=sub(actualJoint,jh),gC=sub(actualCond,freeCondHi),gA=actualAcondB===null?Z:sub(actualAcondB,freeAcondBhi);
 cases.push({ratio:t.ratio,Ycut:t.Y_cut,actual_joint_lower:fmt(fl(actualJoint,10n**12n)),free_joint_upper:fmt(ce(jh,10n**12n)),joint_strict:cmp(gJ,Z)>0n,joint_gain:fmt(fl(max(Z,gJ),10n**12n)),marginal_tail_strict:t.strict,actual_B_given_A_lower:fmt(fl(actualCond,10n**12n)),free_B_given_A:[fmt(fl(freeCondLo,10n**12n)),fmt(ce(freeCondHi,10n**12n))],conditional_strict:cmp(gC,Z)>0n,conditional_gain:fmt(fl(max(Z,gC),10n**12n)),actual_A_given_B_lower:actualAcondB===null?null:fmt(fl(actualAcondB,10n**12n)),free_A_given_B_upper:fmt(ce(freeAcondBhi,10n**12n)),reverse_conditional_strict:cmp(gA,Z)>0n});
}
out.push({id,z,A:row.A,actual_A_upper:fmt(Aupper),free_A_interval:[fmt(fl(freeAlo,10n**12n)),fmt(ce(freeAhi,10n**12n))],cases});
}
return out;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');const a=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));console.log(JSON.stringify(verify(...a),null,2))}
