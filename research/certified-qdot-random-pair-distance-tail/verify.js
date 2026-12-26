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

function sqLo(a){return Q(isqrt(a[0]*D*D/a[1]),D)}
const ids=['QDot2D/harmonic_6_O_3_3_w0.01','QDot2D/harmonic_6_O_3_3_w0.1','QDot2D/harmonic_6_O_3_3_w100'];
const jobs=ids.map(id=>[id,'ground']);for(const z of ['16','32','64'])jobs.push([ids[0],z]);for(const z of ['8','64'])jobs.push([ids[2],z]);
let out=[];
for(const [id,z] of jobs){
 const q=I.targets.find(x=>x.id===id),src=S.find(x=>x.id===id),meta=JSON.parse(src.raw),w=parse(q.w);
 asrt(src.pin_sha===src.live_sha&&src.pin_sha===src.expected&&src.pin_sha===I.sources.find(x=>x.id===id).sha);
 asrt(meta.instance_id===id&&meta.model==='QDot2D'&&meta.n_sites===6&&meta.boundary==='O'&&meta.params.N_up===3&&meta.params.N_dn===3&&cmp(parse(meta.params.omega),w)===0n);
 const ground=z==='ground',prior=ground?G.rows.find(x=>x.id===id):T.thermal.find(x=>x.id===id&&String(x.betaomega)===z);
 const exc=ground?Z:parse(F.find(x=>x.id===id&&x.z===z).free_exc_upper);
 const Shi=sub(mul(Q(6),parse((ground?prior.radius2:prior.rad2)[1])),div(ground?O:parse(prior.COM_y[0]),w));
 const B=div(mul(w,Shi),Q(5)),C=mul(div(parse(prior.C[1]),Q(15)),sqUp(div(Q(2),w)));
 for(const x0 of ['1/2','1','3/2','2','5/2','3','4','5','6','8']){
 const x=parse(x0),rinv=sqLo(div(O,x)),grid=10n**12n;
 const simple=max(Z,sub(O,mul(C,sqUp(x))));
 let pcap=O;
 if(cmp(B,x)>0n){
 function impossible(p){
  const a=mul(p,rinv),q=sub(O,p),den=sub(B,mul(p,x));
  let b=sqLo(div(mul(mul(q,q),q),den));
  return cmp(add(a,b),C)>0n;
 }
 if(impossible(O)){
 let lo=0n,hi=grid;while(hi-lo>1n){let mid=(hi+lo)/2n;if(impossible(Q(mid,grid)))hi=mid;else lo=mid}
 pcap=Q(hi,grid);asrt(impossible(pcap));
 }
 }
 const joint=max(simple,sub(O,pcap));
 const [el,eh]=expNeg(x),poly=add(O,add(mul(Q(2,3),x),div(mul(x,x),Q(15))));
 const freeLo=max(Z,sub(mul(poly,el),exc)),freeHi=min(O,add(mul(poly,eh),exc));
 const strict=cmp(joint,freeHi)>0n,base=cmp(simple,freeHi)>0n;
 out.push({id,z,x:x0,B:fmt(B),C_upper:fmt(C),simple_lower:fmt(fl(simple,grid)),joint_lower:fmt(fl(joint,grid)),free_lower:fmt(fl(freeLo,grid)),free_upper:fmt(ce(freeHi,grid)),strict,base,rescue:strict&&!base,gain:fmt(fl(max(Z,sub(joint,freeHi)),grid))});
 }
}
return out;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
