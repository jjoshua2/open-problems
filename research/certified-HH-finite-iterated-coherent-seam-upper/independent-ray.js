function ray48(mats,coeff,expected,old,tr){const A=(x,m)=>{if(!x)throw Error(m||"assert")},pop=x=>x.toString(2).replace(/0/g,"").length,g=316227766017n,g2=g*g,Qg=10n**11n,DEN=2000n*Qg*Qg,S=10n**50n,F=10n**12n,fl=(n,d)=>n/d-(n%d<0n?1n:0n),ce=(n,d)=>-fl(-n,d);
function expneg(n,d){if(!n)return[S,S];let lo=S,hi=S,t=S,u=S;for(let k=1n;k<=100n;k++){t=fl(t*n,d*k);u=ce(u*n,d*k);lo+=t;hi+=u}A(n<102n*d);hi+=ce(ce(u*n,101n*d)*102n*d,102n*d-n);return[fl(S*S,hi),ce(S*S,lo)]}
function maskList(n){return Array.from({length:2**n},(_,k)=>k).filter(k=>pop(k)===n/2)}
function words(w){let m=maskList(w.n),z=[];for(let a of m)for(let b of m)z.push(a+(b<<w.n));A(z.length===w.q.length);return z}
function annih(s,k,n){let list=Array.from({length:2*n},(_,i)=>i).filter(i=>(s>>i)&1),i=list.indexOf(k);if(i<0)return null;list.splice(i,1);return[list.reduce((a,b)=>a+(1<<b),0),i%2?-1n:1n]}
function create(s,k,n){let list=Array.from({length:2*n},(_,i)=>i).filter(i=>(s>>i)&1);if(list.includes(k))return null;let j=list.filter(i=>i<k).length;list.splice(j,0,k);return[list.reduce((a,b)=>a+(1<<b),0),j%2?-1n:1n]}
function hop(s,i,j,n){let a=annih(s,j,n);if(!a)return null;let b=create(a[0],i,n);return b?[b[0],-a[1]*b[1]]:null}
const occ=(s,n)=>Array.from({length:n},(_,i)=>BigInt(((s>>i)&1)+((s>>(i+n))&1)));
function diag(s,n,U,a,b){let d=0n;for(let v of occ(s,n)){let x=20n+a*(v-1n),y=20n+b*(v-1n);d+=DEN*U*(v===2n?1n:0n)+g2*(x*y-20n*v*(x+y))}return d}
function edges(n){let E=[];for(let sp=0;sp<2;sp++)for(let k=0;k<n-1;k++){let i=k+sp*n;E.push([i,i+1],[i+1,i])}return E}
function mom(f,n,U,a){let z=0n,v=0n,k=0n,nh=0;for(let [s,x] of f){z+=x*x;v+=x*x*diag(s,n,U,a,a);for(let [i,j] of edges(n)){let h=hop(s,i,j,n);if(h){nh++;k+=x*h[1]*(f.get(h[0])||0n)}}}return {z,v,k,nh}}
function channel(f,n,k,c){let o=new Map;for(let [s,x] of f){let a=(c?create:annih)(s,k,n);if(a)o.set(a[0],a[1]*x)}return o}
function evalRatio(V,K,N,n,y){let [l,h]=y;if(K<0n)[l,h]=[h,l];let dd=N*DEN*S*BigInt(n);return [fl((V*S+K*DEN*l)*F,dd),ce((V*S+K*DEN*h)*F,dd)]}

let rays=[];for(let [j,x] of coeff.entries()){let m=mats[x.U-1],c=x.q.map(BigInt),U=x.U,a=U===1?17n:16n,vals=[m.G,m.V,m.K].map(M=>M.reduce((v,r,i)=>v+r.reduce((z,x,j)=>z+BigInt(x)*c[i]*c[j],0n),0n)),[N,V,K]=vals;A(N>0n);let [lo,hi]=evalRatio(V,K,N,16,expneg(g2*a*a,25n*Qg*Qg*400n));let o=expected[j];A(JSON.stringify(vals.map(String))===JSON.stringify([o.N,o.V,o.K])&&String(lo)===o.lo&&String(hi)===o.hi);let t=tr[j],seed=old[U-1].rows.at(-1),l504=fl(496n*lo+8n*BigInt(seed.lo),504n),h504=ce(496n*hi+8n*BigInt(seed.hi),504n);A(String(l504)===t.site504[0]&&String(h504)===t.site504[1]&&String(BigInt(old[U-1].best.hi)-hi)===t.gain32);rays.push({U,kind:x.kind,N:String(N),V:String(V),K:String(K),lo:String(lo),hi:String(hi),site504:[String(l504),String(h504)],gain32:t.gain32});}A(JSON.stringify(coeff[0].q)===JSON.stringify(coeff[1].q));return rays;}
