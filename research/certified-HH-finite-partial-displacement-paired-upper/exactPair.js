function pair(w){
 const n=w.n,U=BigInt(w.U),sn=BigInt(Math.round(w.ss[0]*20));if(w.ss.length!==1||Number(sn)/20!==w.ss[0])throw Error("branch");
 const g=316227766017n,Qg=100000000000n,den=400n*5n*Qg*Qg,g2=g*g,S=10n**40n;
 const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 let p=g2*2n*sn*sn,q=2n*25n*Qg*Qg*400n,t=0;while(2n*p>q){q*=2n;t++}
 let yl=S,yh=S,tl=S,th=S;for(let j=1n;j<=80n;j++){tl=fl(tl*p,q*j);th=ce(th*p,q*j);if(j%2n){yl-=th;yh-=tl}else{yl+=tl;yh+=th}}yl-=ce(th*p,81n*q);while(t--){yl=fl(yl*yl,S);yh=ce(yh*yh,S)}
 let masks=[];for(let m=0;m<1<<n;m++)if(pop(m)===n/2)masks.push(m);let f=new Map();for(let a of masks)for(let b of masks)f.set(a+(b<<n),BigInt(w.q[f.size][0]));
 function pop(m){let x=0;for(;m;m&=m-1)x++;return x}
 function apply(f,k,creation){let a=new Map();for(let [m,v] of f){if(Boolean(m>>k&1)===creation)continue;let z=m^(1<<k),s=pop(m&((1<<k)-1))%2?-1n:1n;a.set(z,v*s)}return a}
 function moment(f){let Z=0n,V=0n,K=0n;for(let [m,v] of f){let a=m&((1<<n)-1),b=m>>n,D=BigInt(pop(a&b)),N=BigInt(pop(a)+pop(b)),M=BigInt(n)-N+2n*D;Z+=v*v;V+=v*v*(den*U*D+g2*(400n*(BigInt(n)-2n*N)+(sn*sn-40n*sn)*M));
 for(let sp=0;sp<2;sp++)for(let i=0;i<n-1;i++){let k=i+sp*n;if(((m>>k)^(m>>(k+1)))&1)K-=v*(f.get(m^(3<<k))||0n)}
 }return [Z,V,K]}
 let [Z,V,K]=moment(f),B=0n,V2=0n,K2=0n,channels=[];
 for(let sp=0;sp<2;sp++)for(let cr of [true,false]){let a=moment(apply(f,n-1+sp*n,cr)),b=moment(apply(f,sp*n,!cr));B+=a[0]*b[0];V2+=a[1]*b[0]+b[1]*a[0];K2+=a[2]*b[0]+b[2]*a[0];channels.push([a.map(String),b.map(String)])}
 let rows=[];for(let eps=-50;eps<=0;eps++){let e=BigInt(eps),d=100n,NN=Z*Z*d*d+e*e*B,VV=2n*V*Z*d*d+e*e*V2,KK=2n*K*Z*d*d+2n*e*d*B+e*e*K2,lo=VV*S+KK*(KK<0n?yh:yl)*den,hi=VV*S+KK*(KK<0n?yl:yh)*den,dd=NN*den*S*BigInt(2*n),scale=10n**12n;rows.push({eps,lo:String(fl(lo*scale,dd)),hi:String(ce(hi*scale,dd))})}
 let best=rows.reduce((x,y)=>BigInt(y.hi)<BigInt(x.hi)?y:x);
 return {n,U:w.U,ss:w.ss,seed:[Z,V,K].map(String),B:String(B),V2:String(V2),K2:String(K2),channels,yl:String(yl),yh:String(yh),den:String(den),rows,best};
}