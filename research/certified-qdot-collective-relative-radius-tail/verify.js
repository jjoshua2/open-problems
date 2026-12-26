function verify(I,G,T,F,S){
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
const ids=['QDot2D/harmonic_6_O_3_3_w0.01','QDot2D/harmonic_6_O_3_3_w0.1','QDot2D/harmonic_6_O_3_3_w100','QDot2D/harmonic_3_O_2_1_w0.25','QDot2D/harmonic_9_O_6_3_w0.04'];
const jobs=ids.map(id=>[id,'ground']);for(let z of ['16','32','64'])jobs.push([ids[0],z]);for(let z of ['8','64'])jobs.push([ids[2],z]);
let out=[];
for(let [id,z] of jobs){
 let q=I.targets.find(x=>x.id===id),source=S.find(x=>x.id===id);asrt(source.sha===source.live&&source.sha===I.sources.find(x=>x.id===id).sha&&source.params.N_up===q.a&&source.params.N_dn===q.b&&cmp(parse(source.params.omega),parse(q.w))===0n);let N=q.n,w=parse(q.w),A=shell(q.a)+shell(q.b)-1,M=N*(N-1)/2,prior=z==='ground'?G.rows.find(x=>x.id===id):T.thermal.find(x=>x.id===id&&String(x.betaomega)===z);asrt(prior);
 let Ylo=O,Yhi=O,exc=Z,rad=z==='ground'?prior.radius2:prior.rad2;
 if(z!=='ground'){[Ylo,Yhi]=prior.COM_y.map(parse);let e=F.find(x=>x.id===id&&x.z===z);asrt(e&&e.strict_enhanced);exc=parse(e.free_exc_upper)}
 let Shi=sub(mul(Q(N),parse(rad[1])),div(Ylo,w)),Tr=div(sub(mul(mul(w,w),Shi),parse(prior.C[0])),Q(2));asrt(cmp(Tr,Z)>0n);
 let Cu=parse(prior.C[1]),M1=sqUp(div(mul(Q(N),mul(Cu,Cu)),mul(Q(M**3),w))),M2=div(mul(Q(2),Tr),mul(Q((A-1)**2),w));M1=min(M1,sqUp(M2));let cases=[];
 for(let j=5;j<=10;j++){let x=Q(A*j,5),c=mul(sqUp(x),M1),h=mul(x,M2),low=max(Z,sub(O,min(c,h))),upper=min(O,div(mul(w,Shi),x)),[fl0,fh0]=sf(A,x),freeLo=max(Z,sub(fl0,exc)),freeHi=min(O,add(fh0,exc));asrt(cmp(low,upper)<=0n);let gain=sub(low,freeHi);cases.push({ratio:fmt(Q(j,5)),Y_cut:fmt(x),actual_lower:fmt(fl(low,10n**12n)),actual_upper:fmt(ce(upper,10n**12n)),free_lower:fmt(fl(freeLo,10n**12n)),free_upper:fmt(ce(freeHi,10n**12n)),strict:cmp(gain,Z)>0n,gain_lower:fmt(fl(max(Z,gain),10n**12n))})}
 out.push({id,z,A,exc_upper:fmt(exc),cases});
}
return out;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');const a=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));console.log(JSON.stringify(verify(...a),null,2))}
