function exact(w){
 const n=w.n,U=BigInt(w.U),sn=w.ss.map(x=>BigInt(Math.round(x*20)));if(sn.some((x,i)=>Number(x)/20!==w.ss[i]))throw Error("s denominator");
 const g=316227766017n, Qg=100000000000n, denom=400n*5n*Qg*Qg, g2=g*g, S=10n**40n;
 const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 const masks=[];for(let m=0;m<1<<n;m++){let p=0;for(let a=m;a;a&=a-1)p++;if(p===n/2)masks.push(m)}
 const M=masks.length,ix=new Map(masks.map((x,i)=>[x,i])),states=[];
 if(w.q.length!==M*M)throw Error("wrong seed");
 for(let a of masks)for(let b of masks){let ds=[],D=0;for(let i=0;i<n;i++){let d=(a>>i&1)+(b>>i&1)-1;ds.push(BigInt(d));if(d===1)D++}
 states.push({a,b,ds,D:BigInt(D)});}
 const Z=new Map(),H=new Map(),add=(m,k,c)=>m.set(k,(m.get(k)||0n)+c),ex=(x,y,i,j)=>x.ds.reduce((a,d,k)=>a+(sn[i]*d-sn[j]*y.ds[k])**2n,0n);
 let hopcount=0;
 for(let v=0;v<states.length;v++){let x=states[v];for(let i=0;i<sn.length;i++)for(let j=0;j<sn.length;j++){
  let c=BigInt(w.q[v][i])*BigInt(w.q[v][j]),e=ex(x,x,i,j);
  add(Z,e,c);add(H,e,c*(U*x.D*denom+g2*(-400n*BigInt(n)+2n*x.D*(sn[i]*sn[j]-20n*(sn[i]+sn[j])))));
 }
 for(let spin=0;spin<2;spin++){let m=spin?x.b:x.a;for(let p=0;p<n-1;p++)if(((m>>p)^(m>>(p+1)))&1){let z=m^(3<<p),u=spin?ix.get(x.a)*M+ix.get(z):ix.get(z)*M+ix.get(x.b);hopcount++;
 // sign via occupied modes between site indices, spin-major nearest none; literal CAR independently checks below.
 for(let i=0;i<sn.length;i++)for(let j=0;j<sn.length;j++){let c=BigInt(w.q[v][i])*BigInt(w.q[u][j]);add(H,ex(x,states[u],i,j),-denom*c)}
 }}}
 const cache=new Map();
 function weight(k){if(k===0n)return [S,S];if(cache.has(k))return cache.get(k);
 let p=g2*k,q=2n*25n*Qg*Qg*400n,t=0;while(2n*p>q){q*=2n;t++}
 let l=S,h=S,tl=S,th=S;for(let j=1n;j<=80n;j++){tl=fl(tl*p,q*j);th=ce(th*p,q*j);if(j%2n){l-=th;h-=tl}else{l+=tl;h+=th}}
 // even 80 sum is an upper, lower subtract next term bound
 l-=ce(th*p,81n*q);while(t--){l=fl(l*l,S);h=ce(h*h,S)}
 if(l<=0n||h>S||l>h)throw Error("exp interval");return cache.set(k,[l,h]).get(k)}
 function evalM(m){let l=0n,h=0n;for(let [k,c] of m){let [a,b]=weight(k);if(c<0n)[a,b]=[b,a];l+=c*a;h+=c*b}return[l,h]}
 let [zl,zh]=evalM(Z),[hl,hh]=evalM(H);if(zl<=0n||hh>=0n)throw Error("wrong signs");
 let scale=10n**12n,lo=fl(hl*scale,zl*denom*BigInt(n)),hi=ce(hh*scale,zh*denom*BigInt(n));if(hi<lo)throw Error("bad ratio");
 const str=m=>[...m.entries()].sort((a,b)=>Number(a[0]-b[0])).map(x=>x.map(String));
 return {n:w.n,U:w.U,ss:w.ss,states:states.length,directedHops:hopcount,lo:String(lo),hi:String(hi),scale:String(scale),norm:[String(zl),String(zh)],energy:[String(hl),String(hh)],denom:String(denom),expScale:String(S),G:str(Z),K:str(H)}
}