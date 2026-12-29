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
let den=4096n*ss.reduce((a,b)=>a+b,0n)*pp.reduce((a,b)=>a+b,0n);return{den,ss,pp,xx}
}
let canonical=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?String(v):v),h0=hist(s0,p0),h1=hist(prep.newS.q,prep.newP.q);
ck(canonical(h0)===JSON.stringify(oldhist)&&canonical(h1)===JSON.stringify(newhist),'all exact radial bins');
function root(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function geomroot(n,up){let x=BigInt(Math.floor(Math.sqrt(Number(n))));while(x*x>n)x--;while((x+1n)*(x+1n)<=n)x++;return up&&x*x<n?x+1n:x}
let arms=[h0,h1].map((h,i)=>{let a=i?prep.newAnch:prep.oldAnch;return {h,ell:BigInt(a.ell),delta:BigInt(a.delta),mass:0n,targets:[-900000n,-895562n,-895062n].map(t=>({t,s:BigInt(a.rem)-t,abox:0n,kbox:0n,aint:0n,kint:0n,clip:0}))}});
function y(i,j,m){let v=[];for(let a of [i,i+1n])for(let b of [j,j+1n])v.push(16n*(a*a+b*b)-2n*m*a*b);return v.reduce(max)}
let f=i=>C(max(-48n,48n-i)*E,288n),count=0;
for(let i=0n;i<320n;i++)for(let j=i;j<320n;j++){
 let fac=i===j?1n:2n,fsum=f(i)+f(j),cells=arms.map(a=>({a,d:a.h.ss[Number(i)]*a.h.pp[Number(j)]+a.h.pp[Number(i)]*a.h.ss[Number(j)],x:a.h.xx[Number(i)]*a.h.xx[Number(j)]})),Y=y(i,j,-16n);
 for(let m=-16n;m<16n;m++){
 let Z=y(i,j,m+1n),dh=geomroot(C(Y*Q*Q,1024n),true),dl=geomroot(F(Z*Q*Q,1024n),false),dy=Y-Z;ck(dh>0n&&dy>=0n,'geometry');
 for(let {a,d,x}of cells){let w=64n*d+(2n*m+1n)*x;ck(w>=0n,'positive weights');a.mass+=fac*w;
  for(let r of a.targets){let s=r.s*1000000n,ca=s-fsum,cb=s-2n*fsum,na=E*Q+ca*dh,nk=2n*E*Q+cb*dh;
   if(na<=s*dh){r.clip++;r.abox+=fac*w*P;r.kbox+=fac*w*P;r.aint+=fac*w*P;r.kint+=fac*w*P;continue}
   ck(na>0n&&nk>0n,'denom');let av=C(s*dh*P,na),kv=C(na*P,nk);
   let da=E*Q+ca*(ca<0n?dl:dh),dk=2n*E*Q+cb*(cb<0n?dl:dh);ck(da>0n&&dk>0n,'deriv denom');
   let common=s*E*Q**3n*P,derA=F(common,2n*dh*da*da),derK=F(common,2n*dh*dk*dk);
   // Integrate affine density w+x(2u-1), u angular parameter from 0 to1.
   // Mean u = (3w+x)/6; y-distance decrement dy*u/1024.
   let moment=(3n*w+x)*dy,ai=av*w-F(derA*moment,6144n),ki=kv*w-F(derK*moment,6144n);ck(ai>=0n&&ki>=0n,'positive integrated');
   r.abox+=fac*w*av;r.kbox+=fac*w*kv;r.aint+=fac*ai;r.kint+=fac*ki;
  }
 }
 Y=Z;count++;
 }
}
function gate(a,v,k,s){let p=C(v,a.h.den),K=C(k,a.h.den),ell=a.ell,f=P-ell,x=root((P-p)*f),y=root(p*ell)+1n,q=max(0n,x-y),hell=P-F(q*q,P),tv=min(P,p+root(ell*P)+1n),nested=min(P,2n*P-F(f*P,K)),best=min(hell,min(tv,nested));return {p:String(p),K:String(K),hell:String(hell),tv:String(tv),nested:String(nested),best:String(best),pass:a.delta*best<=s*P,nestedPass:a.delta*nested<=s*P}}
let result=arms.map(a=>{ck(a.mass===a.h.den,'mass');return{count,mass:String(a.mass),targets:a.targets.map(r=>({target:String(r.t),s:String(r.s),clipped:r.clip,box:gate(a,r.abox,r.kbox,r.s),integrated:gate(a,r.aint,r.kint,r.s)}))}});
ck(JSON.stringify(result[0])===JSON.stringify(oldgate)&&JSON.stringify(result[1])===JSON.stringify(newgate),'all exact gate ticks');
return {oldHist:JSON.parse(canonical(h0)),newHist:JSON.parse(canonical(h1)),old:result[0],adapted:result[1]}
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('donor-s.json'),r('donor-p.json').q,r('prep.json'),r('old-histogram.json'),r('new-histogram.json'),r('old-gates.json'),r('new-gates.json')),null,2))}
