'use strict';
function verify(D){
 const Big=x=>x.map(BigInt),cmp=(a,b)=>{let z=a[0]*b[1]-b[0]*a[1];return z<0n?-1:z>0n?1:0},MIN=(a,b)=>cmp(a,b)<0?a:b,mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],ceil=(a,b)=>(a+b-1n)/b;
 const old=D.old.filter(r=>r.C).map(r=>({t:Big(r.T),c:Big(r.C)})),nw=D.newrows.filter(r=>r.C).map(r=>{let[a,b]=Big(r.C);if(cmp(Big(r.A3),[1n,1n])>=0||cmp(Big(r.X),[1n,1n])>=0)throw Error('bad Teff');return{t:Big(r.T),c:[ceil(a,b),1n]}});
 function best(f,T,d){let z=f.map(x=>[x.c[0]*x.t[0]**BigInt(d),x.c[1]*(x.t[1]*BigInt(T))**BigInt(d)]),k=z.reduce((i,v,j)=>cmp(v,z[i])<0?j:i,0);return{v:z[k],t:f[k].t.map(String)}}
 // Exact outward 14 significant-decimal-digit scientific rational, b*10^e.
 function up(x){let [a,b]=x;if(a<0n||b<=0n)throw Error('bad nonnegative bound');if(a===0n)return["0",0];let e=a.toString().length-b.toString().length;
 function ge10(e){return e>=0?a>=b*10n**BigInt(e):a*10n**BigInt(-e)>=b}while(!ge10(e))e--;while(ge10(e+1))e++;
 const k=13-e;let n=k>=0?ceil(a*10n**BigInt(k),b):ceil(a,b*10n**BigInt(-k));
 return[n.toString(),-k];}
 const rows=[],wins={};
 for(const model of [{id:'Holstein/square_inf_e0.5_w1_g1',n:[1n,2n],v:[3n,4n],a:[2n,1n]},{id:'Holstein/square_inf_e1_w1_g0.7',n:[1n,1n],v:[1n,1n],a:[7n,5n]}]){
 let count=0,wc=0,ws=0,locC=0,locS=0,off=mul(model.a,model.a);
 for(let T of [8,10,12])for(let d of [1,10,25,50,60,75,100,150,200,300,400,500,568,569,600,700]){
 const A=best(old,T,d),B=best(nw,T,d),v0=MIN(A.v,model.v),v1=MIN(v0,B.v),s0=MIN(A.v,model.n),s1=MIN(s0,B.v),strictC=cmp(v1,v0)<0,strictS=cmp(s1,s0)<0;
 count++;wc+=strictC;ws+=strictS;locC+=cmp(v1,model.v)<0;locS+=cmp(s1,model.n)<0;
 rows.push({id:model.id,T,d,oldTeff:A.t,newTeff:B.t,oldCharge:up(v0),charge:up(v1),oldSpin:up(s0),spin:up(s1),oldXn:up(mul(model.a,v0)),Xn:up(mul(model.a,v1)),oldXXoffsite:up(mul(off,v0)),XXoffsite:up(mul(off,v1)),strictC,strictS});
 }
 wins[model.id]={count,strictC:wc,strictS:ws,localStrictC:locC,localStrictS:locS};
 }
 return {representation:'[mantissa integer string, decimal exponent]; outward upper = mantissa*10^exponent',wins,rows};
}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(verify(JSON.parse(require('fs').readFileSync(0,'utf8')))));
