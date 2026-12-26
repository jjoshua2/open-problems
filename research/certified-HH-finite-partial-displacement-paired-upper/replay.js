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
function checkToy(pair){
 let w={n:2,U:1,g:3.16227766017,w:5,ss:[.85],q:[[1,0],[2,0],[3,0],[4,0]]},r=pair(w),P=new Map(),A=new Map();
 const pop=m=>{let s=0;for(;m;m&=m-1)s++;return s},mask=[1,2],add=(map,k,v)=>map.set(k,(map.get(k)||0n)+v),hops=(m,i,j)=>{if(!(m>>j&1)||(m>>i&1))return null;let z=m^(1<<j),p=pop(m&((1<<j)-1))+pop(z&((1<<i)-1));return[z^(1<<i),p%2?1n:-1n]};
 let local=[];for(let a of mask)for(let b of mask)local.push(a+(b<<2));for(let i=0;i<4;i++)for(let j=0;j<4;j++)P.set(local[i]+(local[j]<<4),BigInt(i+1)*BigInt(j+1));
 let seam=[[1,4],[3,6]],internal=[[0,1],[2,3],[4,5],[6,7]];
 for(let [m,v] of P)for(let [i,j] of seam)for(let [a,b] of [[i,j],[j,i]]){let x=hops(m,a,b);if(x)add(A,x[0],x[1]*v)}
 function moment(M){let B=0n,V=0n,K=0n;const den=BigInt(r.den),g2=316227766017n**2n,sn=17n;for(let [m,v] of M){let a=m&3,b=m>>2&3,c=m>>4&3,d=m>>6&3,D=BigInt(pop(a&b)+pop(c&d)),N=BigInt(pop(m)),Nsite=4n,F=Nsite-N+2n*D;B+=v*v;V+=v*v*(den*D+g2*(400n*(Nsite-2n*N)+(sn*sn-40n*sn)*F));for(let [i,j] of internal)for(let [a,b] of [[i,j],[j,i]]){let x=hops(m,a,b);if(x)K+=v*x[1]*(M.get(x[0])||0n)}}return [B,V,K]}
 let direct=moment(A).map(String),factor=[r.B,r.V2,r.K2];if(direct.some((x,i)=>x!==factor[i]))throw Error("charged direct mismatch");
 let R=new Map();for(let [m,v] of A)for(let [i,j] of seam)for(let [a,b] of [[i,j],[j,i]]){let x=hops(m,a,b);if(x)add(R,x[0],x[1]*v)}
 let cross=0n,diagonal=0n;for(let [m,v] of R){cross+=v*(P.get(m)||0n);diagonal+=v*(A.get(m)||0n)}if(String(cross)!==r.B||diagonal!==0n)throw Error("seam selection");
 return {direct,factor,cross:String(cross),seamResponseDiagonal:String(diagonal),P:P.size,A:A.size};
}
function replay(inputs, sourceRows, expectedPair, expectedTwo, expectedTransfer) {
 if (!Array.isArray(inputs)||inputs.length!==4||!Array.isArray(sourceRows)||sourceRows.length!==12) throw Error("invalid input packet");
 let modes=[[1,[.85]],[2,[.8]],[1,[.6,1]],[2,[.6,1]]];
 for(let i=0;i<inputs.length;i++){let w=inputs[i];if(w.n!==8||w.U!==modes[i][0]||w.w!==5||w.g!==3.16227766017||JSON.stringify(w.ss)!==JSON.stringify(modes[i][1])||w.q.length!==4900||w.q.some(q=>q.length!==2||q.some(x=>!Number.isSafeInteger(x))||w.ss.length===1&&q[1]!==0))throw Error("bad witness");}
 let r=inputs.slice(0,2).map(pair),c=inputs.slice(2).map(exact);
 if(JSON.stringify(r)!==JSON.stringify(expectedPair)||JSON.stringify(c)!==JSON.stringify(expectedTwo))throw Error("exact changed");
 let rows=[];for(let x of sourceRows.filter(y=>y.ref==="main")){let j=JSON.parse(x.raw),w=r.find(a=>a.U===j.params.U),L=BigInt(j.n_sites),np=L/16n,ns=L%16n/8n;if(j.instance_id!==x.id||j.model!=="HubbardHolstein"||j.lattice!=="chain"||j.params.t!==1||j.params.w!==5||j.params.g!==3.16227766017||j.params.spinless!==false||j.params.N_up!==j.n_sites/2||j.params.N_dn!==j.n_sites/2||!(j.boundary==="A"||j.boundary==="O")||!(L===32n||L===504n)||16n*np+8n*ns!==L)throw Error("bad source");let s=w.rows.at(-1),b=w.best,fl=(a,d)=>a>=0n?a/d:-((-a+d-1n)/d),ce=(a,d)=>-fl(-a,d);let lo=fl(BigInt(b.lo)*np*16n+BigInt(s.lo)*ns*8n,L),hi=ce(BigInt(b.hi)*np*16n+BigInt(s.hi)*ns*8n,L);if(!expectedTransfer.some(v=>v.id===x.id&&v.hi===String(hi)&&v.lo===String(lo)&&v.pairs===Number(np)&&v.singletons===Number(ns)&&v.strictGain===String(BigInt(s.hi)-hi)&&v.source===x.sha))throw Error("transfer mismatch");rows.push(x.id)}
 if(new Set(rows).size!==6||expectedTransfer.length!==6)throw Error("duplicate source");
 return {exactPair:2,exactTwoBranch:2,transfer:rows,heldout:checkToy(pair)};
}