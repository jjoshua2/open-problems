function matching(D,Uin,Lin){
const gcd=(a,b)=>{if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a},Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},p=x=>Q(...String(x).split('/')),a=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),s=(x,y)=>a(x,Q(-y[0],y[1])),m=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),d=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),c=(x,y)=>x[0]*y[1]-y[0]*x[1],min=(x,y)=>c(x,y)<=0n?x:y,max=(x,y)=>c(x,y)>=0n?x:y,neg=x=>Q(-x[0],x[1]),pow=(x,k)=>Q(x[0]**BigInt(k),x[1]**BigInt(k)),fmt=x=>x[1]===1n?String(x[0]):x.join('/'),F=10n**45n;
function floor(x,D){let n=x[0]*D;return n>=0n?n/x[1]:-((-n+x[1]-1n)/x[1])}function ceil(x,D){return -floor(neg(x),D)}
function lg1(x){let z=d(s(x,Q(1)),a(x,Q(1))),lo=floor(z,F),hi=ceil(z,F),sl=(lo*lo)/F,sh=(hi*hi+F-1n)/F,L=0n,H=0n;for(let j=0;j<20;j++){let k=BigInt(2*j+1);L+=2n*lo/k;H+=(2n*hi+k-1n)/k;lo=lo*sl/F;hi=(hi*sh+F-1n)/F}H+=(2n*hi*F+41n*(F-sh)-1n)/(41n*(F-sh));return [Q(L,F),Q(H,F)]}
const log2=lg1(Q(2));function log(x){if(c(x,Q(1))<0n){let [l,h]=log(d(Q(1),x));return[neg(h),neg(l)]}let k=0;while(c(x,Q(2))>0n){x=d(x,Q(2));k++}let [l,h]=lg1(x);l=a(l,m(Q(k),log2[0]));h=a(h,m(Q(k),log2[1]));return [Q(floor(l,10n**13n),10n**13n),Q(ceil(h,10n**13n),10n**13n)]}
function comb(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
let R=["1","9/8","5/4","3/2","7/4","2","5/2","3","4","5","6","8"],W=["1/64","1/32","1/16","1/8","1/4","1/3","1/2","2/3","3/4","1","4/3","3/2","2"],anchors=[];
for(let r of R)for(let w of W){let rr=p(r),ww=p(w),u=a(rr,d(Q(1),rr)),z=Q(0);for(let k=0;k<=8;k++)z=a(z,m(Q(comb(16,k)*comb(16-k,k)),m(pow(u,16-2*k),pow(ww,k))));let l=log(rr)[0],mu=log(ww)[0],A=d(log(z)[1],Q(32));anchors.push([l,mu,A,r+","+w])}
let old={0:p(D.free_lower),...Object.fromEntries(Object.entries(Lin).map(([k,v])=>[k,p(v)]))},U=Object.fromEntries(Object.entries(Uin).map(([k,v])=>[k,p(v)])),sd=p(D.dimupper);
function solve(V,T,L){let K=[[a(U[V],m(T,sd)),Q(0),"dimension"]];for(let [l,mu,A,name] of anchors){let den=s(Q(1),m(T,d(l,Q(2))));if(c(den,Q(0))<=0n)continue;K.push([a(U[V],d(m(T,a(A,m(d(l,Q(2)),U[V]))),den)),neg(d(m(d(T,Q(2)),a(m(l,Q(V)),mu)),den)),name])}
let lo=Q(0),hi=Q(1,2),lw="fixed",hw="fixed";for(let [A,B,n] of K)for(let [v,L0] of Object.entries(L)){let delta=s(B,Q(V-Number(v))),rhs=s(L0,A);if(c(delta,Q(0))>0n){let z=d(rhs,delta);if(c(z,lo)>0n){lo=z;lw=n+"/"+v}}else if(c(delta,Q(0))<0n){let z=d(rhs,delta);if(c(z,hi)<0n){hi=z;hw=n+"/"+v}}else if(c(rhs,Q(0))>0n)throw Error("infeasible")}if(c(lo,hi)>0n)throw Error("empty");
let map=new Map;for(let [A,B,n] of K){let k=fmt(B),v=map.get(k);if(!v||c(A,v[0])<0n)map.set(k,[A,B,n])}let sorted=[...map.values()].sort((x,y)=>c(x[1],y[1])>0n?-1:1),env=[];for(let k of sorted){let z=null;while(env.length){let last=env[env.length-1];z=d(s(k[0],last[0]),s(last[1],k[1]));if(last[3]===null||c(z,last[3])>0n)break;env.pop()}env.push([...k,env.length?z:null])}
let pts=[lo,hi,...env.map(x=>x[3]).filter(x=>x&&c(x,lo)>0n&&c(x,hi)<0n)],B=null;for(let x of pts){let E=K.map(([a0,b])=>a(a0,m(b,x))).reduce(min);let n=max(Q(0),d(s(m(Q(V-2),x),E),Q(2)));if(B===null||c(n,B)<0n)B=n}let M=max(Q(0),s(Q(1),m(Q(32),hi)));return {Cmin:fmt(lo),Cmax:fmt(hi),neg:fmt(B),M2:fmt(M),strong_prob:fmt(M),staggered_nn_lower:fmt(s(Q(1),m(Q(4),hi))),positive_bonds:Number(ceil(m(Q(64),B),1n)),lw,hw}}
let rows=[];for(let r of D.rows){rows.push({V:r.V,T:r.T,result:solve(r.V,p(r.T),old)})}return{rows}}

if(typeof require!=='undefined'&&require.main===module){
 const fs=require('fs');
 if(process.argv.length<3||process.argv.length>5)throw Error('usage: node matching-transfer-fixed.js ORIGINAL_INPUT.json [old|new] [named|extra]');
 const D=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),mode=process.argv[3]??'new',grid=process.argv[4]??'named';
 if(!['old','new'].includes(mode)||!['named','extra'].includes(grid))throw Error('unknown frozen anchor mode or grid');
 const named=['0','1/20','1/10','1/5','3/10','2/5','1/2','3/5','3/4','1','5/4','3/2','2','5'],extra=['7/20','9/25','37/100','13/20','33/50','67/100','17/25','69/100'];
 if(D.free_lower!=='-317286574613/500000000000'||D.dimupper!=='202142392439537/320000000000000'||!Array.isArray(D.rows)||D.rows.length!==42||JSON.stringify(D.rows.filter(x=>x.V===2).map(x=>x.T))!==JSON.stringify(named))throw Error('original frozen input shape/anchors mismatch');
 const U={1:'-97244096431/200000000000',2:mode==='old'?'-210513999426527/578387371978272':'-189805907193/500000000000',4:'-254591035222360747473805/1142425154639220631549316'};
 const L={1:'-507143/1000000',2:'-6172/15625',4:'-59767/250000'};
 D.rows=(grid==='named'?named:extra).map(T=>({V:2,T}));
 console.log(JSON.stringify(matching(D,U,L),null,2));
}
