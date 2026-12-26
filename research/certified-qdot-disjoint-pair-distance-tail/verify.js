function audit(R,F){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a||1n};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]};
function parse(s){let x=String(s);if(x.includes('/'))return Q(...x.split('/'));if(x.includes('.')){let sign=x.startsWith('-')?-1n:1n;x=x.replace('-','');let [a,b]=x.split('.');return Q(sign*BigInt(a+b),10n**BigInt(b.length))}return Q(x)}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,fmt=a=>a[1]===1n?String(a[0]):a.join('/');
const Z=Q(0),O=Q(1),D=10n**40n;function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=D)=>neg(fl(neg(a),d));
function isqrt(n){if(n<0n)throw Error('sqrt');if(n===0n)return 0n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function sqUp(a){return Q(isqrt(a[0]*D*D/a[1])+1n,D)}
const asrt=(x,msg)=>{if(!x)throw Error(msg||'assert')};
function expNeg(x){asrt(cmp(x,Z)>=0n);let m=Number((x[0]+x[1]-1n)/x[1]);m=Math.max(m,1);let y=div(x,Q(m)),t=O,s=O;for(let j=1;j<=50;j++){t=div(mul(t,y),Q(j));s=add(s,t)}let u=add(s,mul(div(mul(t,y),Q(51)),Q(52,51)));let lo=fl(div(O,u)),hi=ce(div(O,s)),l=O,h=O;for(let j=0;j<m;j++){l=fl(mul(l,lo));h=ce(mul(h,hi))}return[l,h]}


const v=Array.from({length:8},(_,i)=>{let a=Array(8).fill(0);a[i]=1;return new Map([[a.join(""),1n]])}), con=n=>new Map([["00000000",BigInt(n)]]);
function ad(...ps){let m=new Map;for(let p of ps)for(let[k,c]of p)m.set(k,(m.get(k)||0n)+c);return new Map([...m].filter(([k,c])=>c))}
const ng=p=>new Map([...p].map(([k,c])=>[k,-c]));
function ml(a,b){let m=new Map;for(let[k,c]of a)for(let[l,d]of b){let s=[...k].map((x,i)=>Number(x)+Number(l[i])).join("");m.set(s,(m.get(s)||0n)+c*d)}return new Map([...m].filter(([k,c])=>c))}
const sq=a=>ml(a,a),p=[ [ad(v[0],v[2]),ad(v[1],v[3])],[ad(v[0],ng(v[2])),ad(v[1],ng(v[3]))],[ad(v[4],v[6]),ad(v[5],v[7])],[ad(v[4],ng(v[6])),ad(v[5],ng(v[7]))] ];
let dot=(a,b)=>ad(ml(a[0],b[0]),ml(a[1],b[1])),n=i=>ad(con(1),dot(p[i],p[i])),two=(i,j)=>ad(ml(n(i),n(j)),ng(sq(ad(con(1),dot(p[i],p[j]))))),cross=(a,b)=>ad(ml(a[0],b[1]),ng(ml(a[1],b[0]))),dif=(a,b)=>a.map((x,i)=>ad(x,ng(b[i]))),three=(i,j,k)=>sq(cross(dif(p[j],p[i]),dif(p[k],p[i])));
let polys=[ml(three(0,1,2),n(3)),ml(two(0,1),two(2,3)),ml(two(0,2),two(1,3))];
const fact=n=>n<2?1n:BigInt(n)*fact(n-1),mom=n=>Q(fact(n),4n**BigInt(n/2)*fact(n/2));
let co=polys.map(p=>{let a=Array.from({length:9},()=>Q(0));for(let[k,c]of p){let v=[...k].map(Number);asrt(v.every(n=>n<10));if(v.some(n=>n%2))continue;let m=v.reduce((s,n)=>mul(s,mom(n)),Q(c));for(let i=0;i<=(v[2]+v[3])/2;i++)for(let j=0;j<=(v[6]+v[7])/2;j++)a[i+j]=add(a[i+j],mul(m,Q(1,fact(i)*fact(j))))}return a});
let joint=[];for(let i=0;i<9;i++){let a=mul(co[0][i],Q(1,45)),b=mul(co[1][i],Q(1,180)),c=mul(co[2][i],Q(1,90));joint.push(add(add(a,b),c))}
asrt(joint.map(fmt).join(',')==='1,4/3,37/60,13/180,1/240,0,0,0,0');
let edges=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)edges.push([i,j]);let mins=Array(16).fill(1000);
for(let mask=0;mask<32768;mask++){let a=edges.filter((e,i)=>mask>>i&1),c=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i].every(v=>!a[j].includes(v)))c++;mins[a.length]=Math.min(mins[a.length],c);asrt(c>=Math.max(0,3*(a.length-5),6*a.length-45))}
asrt(mins.join(',')==='0,0,0,0,0,0,3,6,9,12,15,21,27,33,39,45');
let rows=[];for(let r of R){let x=parse(r.x),p=parse(r.joint_lower),L=max(Z,max(sub(p,Q(1,3)),sub(mul(Q(2),p),O))),base=max(Z,max(sub(parse(r.simple_lower),Q(1,3)),sub(mul(Q(2),parse(r.simple_lower)),O)));
let poly=Z;for(let i=joint.length-1;i>=0;i--)poly=add(mul(poly,x),joint[i]);let [el,eh]=expNeg(mul(Q(2),x)),exc=r.z==='ground'?Z:parse(F.find(a=>a.id===r.id&&a.z===r.z).free_exc_upper);
let fl0=max(Z,sub(mul(poly,el),exc)),fh0=min(O,add(mul(poly,eh),exc));let st=cmp(L,fh0)>0n;
rows.push({id:r.id,z:r.z,x:r.x,pairLower:r.joint_lower,actualJointLower:fmt(fl(L,10n**12n)),freeLower:fmt(fl(fl0,10n**12n)),freeUpper:fmt(ce(fh0,10n**12n)),simpleLower:fmt(fl(base,10n**12n)),strict:st,simpleStrict:cmp(base,fh0)>0n,gainLower:fmt(fl(max(Z,sub(L,fh0)),10n**12n))})
}
return {minDisjoint:mins,polynomials:co.map(a=>a.map(fmt)),jointPolynomial:joint.map(fmt),rows}
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
