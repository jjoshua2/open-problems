function audit(F){
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},ad=([a,b],[c,d])=>r(a*d+b*c,b*d),su=(x,[a,b])=>ad(x,[-a,b]),mu=([a,b],[c,d])=>r(a*c,b*d),di=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,z=r(0),p=x=>{let [a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},str=x=>x.join('/'),assert=(x,s)=>{if(!x)throw Error(s)};
 const S=10n**100n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b);
 function atan(k){let lo=0n,hi=0n,K=BigInt(k);for(let j=0;j<160;j++){let a=(j%2?-S:S),d=BigInt(2*j+1)*K**BigInt(2*j+1);lo+=fl(a,d);hi+=ce(a,d)}hi+=ce(S,321n*K**321n);return [lo,hi]}
 let a=atan(5),b=atan(239),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]],rt=x=>{let t=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(true){let y=(t+x/t)/2n;if(y>=t)return t;t=y}},root=[r(rt(pi[0]*S),S),r(rt(pi[1]*S)+1n,S)];
 function poly(a,b){let c=Array(a.length+b.length-1).fill(z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=ad(c[i+j],mu(a[i],b[j]));return c}
 function ip(a,b){let c=poly(a,b),ev=z,od=z;for(let k=0;k<c.length;k++){let m=2n;for(let j=k;j>=2;j-=2)m*=2n*BigInt(j);if(k%2)od=ad(od,mu(c[k],r(m)));else ev=ad(ev,mu(c[k],r(m)))}let A=ad(ev,mu(od,root[0])),B=ad(ev,mu(od,root[1]));return lt(A,B)?[A,B]:[B,A]}
 const outward=(x,n,upper)=>{let s=10n**BigInt(n);return str(r((upper?ce:fl)(x[0]*s,x[1]),s))};
 function op(p,w){let y=Array(p.length+1).fill(z); // Laurent slot k+1; add independent derivative contributions.
 for(let k=0;k<p.length;k++){y[k+1]=ad(y[k+1],mu(w,mu(r(k+1),p[k])));y[k]=ad(y[k],p[k]);if(k>=1)y[k-1]=su(y[k-1],mu(r(k*k),p[k]))}
 assert(y[0][0]===0n,'cusp');return y.slice(1)}
 let rows=[];for(let t of JSON.parse(F['witnesses.json'])){let P=t.p.map(p),w=r(1,2),L=op(P,w),R=L.map((x,i)=>su(x,mu(p('1.1597721499943'),P[i]))),nn=ip(P,P),ee=ip(P,L),rr=ip(R,R);assert(lt(z,nn[0])&&lt(z,ee[0]),'norm');let elo=di(ee[0],nn[1]),ehi=di(ee[1],nn[0]),varhi=di(rr[1],nn[0]),gap=su(r(3,2),ehi);assert(lt(z,gap),'Temple');
 let lo=ad(w,su(elo,di(varhi,gap))),hi=ad(w,ehi);
 let out={d:P.length-1,lo:outward(lo,15,false),hi:outward(hi,15,true),relativeLo:outward(elo,20,false),relativeHi:outward(ehi,20,true),residualUpper:outward(varhi,65,true),gapLower:outward(gap,20,false)};for(let k of Object.keys(out))assert(out[k]===t[k],k);rows.push(out)}
 let L=op([r(1),r(1)],r(1));assert(L.every(x=>str(x)==='2/1'),'exact omega1');let rejected=false;try{op([r(1),r(9999,10000)],r(1,2))}catch{rejected=true}assert(rejected,'cusp reject');
 return {rows,calibration:'3/1',rejected}
}