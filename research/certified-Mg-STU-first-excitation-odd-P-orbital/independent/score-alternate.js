function audit(s0,p0,prep,oldhist,newhist,oldgate,newgate){
const ck=(x,m)=>{if(!x)throw Error(m)},P=10n**30n,E=10n**12n,Q=10n**8n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}
function hist(s,p){
s=s.map(BigInt);p=p.map(BigInt);let ss=Array(320).fill(0n),pp=ss.slice(),xx=ss.slice();
for(let i=0;i<6200;i++){let x=nodes[i],h=nodes[i+1]-x,a=s[i]*h,b=p[i]*h,d=s[i+1]-s[i],e=p[i+1]-p[i],scale=25600n/(h*h);ck(scale*h*h===25600n,'LC');
 for(let k=Number(x/500n);BigInt(k)*500n<nodes[i+1];k++){
 let u=max(x,BigInt(k)*500n)-x,v=min(nodes[i+1],BigInt(k+1)*500n)-x,t=v-u,t2=v*v-u*u,t3=v**3n-u**3n;
 ss[k]+=scale*(3n*a*a*t+3n*a*d*t2+d*d*t3);pp[k]+=scale*(3n*b*b*t+3n*b*e*t2+e*e*t3);xx[k]+=scale*(6n*a*b*t+3n*(a*e+b*d)*t2+2n*d*e*t3);
 }}
let n=ss.reduce((a,b)=>a+b,0n)*pp.reduce((a,b)=>a+b,0n),m=xx.reduce((a,b)=>a+b,0n),den=[32n*(4n*n+m*m),32n*(4n*n-m*m)];ck(den.every(d=>d>0n),'norm ±');return{den,ss,pp,xx}}
let canonical=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?String(v):v),h0=hist(s0,p0),h1=hist(prep.newS0.q,prep.newS2.q);
ck(canonical(h0)===JSON.stringify(oldhist)&&canonical(h1)===JSON.stringify(newhist),'raw bins');
function root(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function geomroot(n){let x=BigInt(Math.floor(Math.sqrt(Number(n))));while(x*x>n)x--;while((x+1n)*(x+1n)<=n)x++;return x}
let arms=[h0,h1].map((h,i)=>{let a=i?prep.newF:prep.oldF;return {h,F:BigInt(a.F),ell:P-BigInt(a.F),delta:22978n*1000000n,mass:[0n,0n],targets:[-710000n,-700103n,-699603n].map(t=>({t,s:(-693969n-t)*1000000n,A:[0n,0n],K:[0n,0n],BA:[0n,0n],BK:[0n,0n],IA:[0n,0n],IK:[0n,0n],clip:0}))}});
function y(i,j,m){let v=[];for(let a of [i,i+1n])for(let b of [j,j+1n])v.push(16n*(a*a+b*b)-2n*m*a*b);return v.reduce(max)}
// Original negative ceil routine can be one tick above mathematical ceil, still safe; retain same outward rounding.
let f=i=>(max(-56n,56n-i)*E+391n)/392n,count=0;
for(let i=0n;i<320n;i++)for(let j=i;j<320n;j++){
 let fac=i===j?1n:2n,fsum=f(i)+f(j),cells=arms.map(a=>{let d=a.h.ss[Number(i)]*a.h.pp[Number(j)]+a.h.pp[Number(i)]*a.h.ss[Number(j)],x=a.h.xx[Number(i)]*a.h.xx[Number(j)];return{a,w:[fac*(2n*d+x),fac*(2n*d-x)]}}),Y=y(i,j,-16n);
 let rad=max(0n,F(8n*E,i+j+2n)-fsum);
 for(let {a,w}of cells){ck(w.every(x=>x>=0n),'signed weights');for(let r of a.targets){let av=C(r.s*P,r.s+rad),kv=C(P*P,2n*P-av);for(let k=0;k<2;k++){r.A[k]+=32n*w[k]*av;r.K[k]+=32n*w[k]*kv}}}
 for(let m=-16n;m<16n;m++){let Z=y(i,j,m+1n),dh=geomroot(C(Y*Q*Q,1024n))+1n,dl=geomroot(F(Z*Q*Q,1024n)),dy=Y-Z;ck(dh>0n&&dy>=0n,'geometry');
 for(let {a,w}of cells){for(let k=0;k<2;k++)a.mass[k]+=w[k];
 for(let r of a.targets){let s=r.s,ca=s-fsum,cb=s-2n*fsum,na=E*Q+ca*dh,nk=2n*E*Q+cb*dh,av=P,kv=P,da0=0n,dk0=0n;
 if(na<=s*dh)r.clip++;else{ck(na>0n&&nk>0n,'den');av=C(s*dh*P,na);kv=C(na*P,nk);let da=E*Q+ca*(ca<0n?dl:dh),dk=2n*E*Q+cb*(cb<0n?dl:dh);ck(da>0n&&dk>0n,'deriv');let c=s*E*Q**3n*P;da0=F(c,2n*dh*da*da);dk0=F(c,2n*dh*dk*dk)}
 for(let k=0;k<2;k++){r.BA[k]+=w[k]*av;r.BK[k]+=w[k]*kv;let ia=w[k]*av-F(da0*dy*w[k],2048n),ik=w[k]*kv-F(dk0*dy*w[k],2048n);ck(ia>=0n&&ik>=0n,'integrated');r.IA[k]+=ia;r.IK[k]+=ik}
 }}
 Y=Z;count++}
}
function gate(a,v,k,i,s){let p=C(v,a.h.den[i]),K=C(k,a.h.den[i]),ell=a.ell,f=a.F,x=root((P-p)*f),y=root(p*ell)+1n,q=max(0n,x-y),hell=P-F(q*q,P),tv=min(P,p+root(ell*P)+1n),nested=min(P,2n*P-F(f*P,K)),best=min(hell,min(tv,nested));return{exchange:i===0?'plus':'minus',p:String(p),k:String(K),hell:String(hell),tv:String(tv),nested:String(nested),pass:a.delta*best<=s*P,test:String(C(a.delta*best,s))}}
let result=arms.map(a=>{ck(a.mass.every((x,i)=>x===a.h.den[i])&&count===1643520,'mass');return{count,mass:a.mass.map(String),targets:a.targets.map(r=>({target:String(r.t),s:String(r.s),clipped:r.clip,radial:r.A.map((x,i)=>gate(a,x,r.K[i],i,r.s)),box:r.BA.map((x,i)=>gate(a,x,r.BK[i],i,r.s)),integrated:r.IA.map((x,i)=>gate(a,x,r.IK[i],i,r.s))}))}});
ck(JSON.stringify(result[0])===JSON.stringify(oldgate)&&JSON.stringify(result[1])===JSON.stringify(newgate),'all exact gate ticks');
return {oldHist:JSON.parse(canonical(h0)),newHist:JSON.parse(canonical(h1)),old:result[0],adapted:result[1]}
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('literal-donor.json').s.q,r('literal-s2.json'),r('prep.json'),r('old-histogram.json'),r('new-histogram.json'),r('old-gates.json'),r('new-gates.json')),null,2))}
