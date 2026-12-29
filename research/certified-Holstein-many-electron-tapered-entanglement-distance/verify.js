// Node stdlib; usage: node verify.js source-receipt.json source-dir
const fs=require('fs'),crypto=require('crypto'),path=require('path');
function run(sources){
const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(n,d=1n)=>{if(!d)throw Error('den');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fmt=a=>a.map(String),floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},cmp=(a,b)=>{let c=a[0]*b[1]-b[0]*a[1];return c>0n?1:c<0n?-1:0},max=(a,b)=>cmp(a,b)>=0?a:b,ceil=(a,s)=>-floor(neg(a),s);
const T=10n**12n,S=10n**50n;
function isqrt(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function sqrt(a){let l=isqrt(a[0]*S*S/a[1]),h=l;if(l*l*a[1]<a[0]*S*S)h++;let lo=F(l,S),hi=F(h,S);if(cmp(sq(lo),a)>0||cmp(sq(hi),a)<0)throw Error('root bracket');return[lo,hi]}
const specs=[
['P4spinful','chain_4_P_e4_w4_g2',4,4,8,4,F(2n),-10291999438226n,-10291988626865n,-9763297828555n,109096926n],
['P6','chain_6_P_f3_w1_g1.5',6,3,3,1,F(3n,2n),-8584533931550n,-8584287186261n,-8024142418337n,null],
['AP8','chain_8_A_f4_w1_g1.5',8,4,4,1,F(3n,2n),-11550000000000n,-11388161391493n,-10691606481268n,null],
['P12spinful','chain_12_P_e4_w1_g1',12,4,8,1,F(1n),-12000000000000n,-10788619603198n,-10591796875000n,null]
];
if(sources.length!==4)throw Error('scope');return specs.map((s,i)=>{let[tag,id,sites,N,D,w,g,Ltick,Utick,sepTick,prior]=s,x=sources[i].source??sources[i];if(x.instance_id!=='Holstein/'+id||x.n_sites!==sites||x.boundary!==(i===2?'A':'P')||x.params.t!==1||x.params.w!==w||x.params.g!==Number(g[0])/Number(g[1])||(x.params.spinless?x.params.N:x.params.N_up+x.params.N_dn)!==N||x.params.spinless!==(D===N)||(!x.params.spinless&&(x.params.N_up!==2||x.params.N_dn!==2)))throw Error('source');
const L=F(Ltick,T),U=F(Utick,T),sep=F(sepTick,T),K=F(BigInt(2*N)),omega=F(BigInt(w)),d=F(BigInt(D)),M=64n,cap=128n;
const C=div(mul(F(2n),add(add(U,K),div(mul(F(2n),mul(sq(g),d)),omega))),omega),delta=sub(sep,U);
if(cmp(L,U)>0||delta[0]<=0n||C[0]<0n)throw Error('physical');
let sqrtD=sqrt(d),sqrtCap=sqrt(F(cap)),sqrtDcap=sqrt(mul(d,F(cap))),amp=mul(g,sqrtD[1]),R=add(sub(add(K,mul(omega,F(cap))),L),mul(F(2n),mul(g,sqrtDcap[1])));if(R[0]<=0n)throw Error('range');
const calc=(tag,prob,err)=>{let margin=sub(mul(delta,prob),err),A=max(F(0n),margin),dist=div(A,R);return{tag,prob:fmt(prob),errorUpper:fmt(err),rawMarginLower:fmt(margin),A:fmt(A),distanceLower:fmt(dist),distanceTicks12:String(floor(dist,T)),gate:cmp(dist,F(1n,10000n))>=0}};
const a=calc('taper64',max(F(0n),sub(F(1n),div(C,F(M)))),div(mul(amp,C),F(M*M*8n))),b=calc('sharp128',max(F(0n),sub(F(1n),div(C,F(cap+1n)))),div(mul(amp,C),mul(F(2n),sqrtCap[0])));
let ad=F(...a.distanceLower.map(BigInt)),bd=F(...b.distanceLower.map(BigInt)),gain=sub(ad,bd),old=prior===null?null:F(prior,T);
return{tag,instance:x.instance_id,N,D,K:fmt(K),w,g:fmt(g),L:fmt(L),U:fmt(U),sep:fmt(sep),C:fmt(C),delta:fmt(delta),sqrtD:sqrtD.map(fmt),sqrtCap:sqrtCap.map(fmt),sqrtDcap:sqrtDcap.map(fmt),Rupper:fmt(R),taper:a,sharp:b,matchedGainTicks12:String(floor(gain,T)),matchedStrict:gain[0]>0n,priorP4Distance:old?fmt(old):null,priorP4GainTicks12:old?String(floor(sub(ad,old),T)):null}
})
}
const receipt=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const src=receipt.sources.map(x=>{let b=fs.readFileSync(path.join(process.argv[3],x.id+'.json')),h=crypto.createHash('sha1').update('blob '+b.length+'\x00').update(b).digest('hex');if(h!==x.sha)throw Error('source identity');return JSON.parse(b)});console.log(JSON.stringify(run(src),null,2));
