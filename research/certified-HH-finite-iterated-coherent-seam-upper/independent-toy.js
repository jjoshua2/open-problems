function toy48(expected){const A=(x,m)=>{if(!x)throw Error(m||"assert")},pop=x=>x.toString(2).replace(/0/g,"").length,g=316227766017n,g2=g*g,Qg=10n**11n,DEN=2000n*Qg*Qg,S=10n**50n,F=10n**12n,fl=(n,d)=>n/d-(n%d<0n?1n:0n),ce=(n,d)=>-fl(-n,d);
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

let w={n:2,U:1,q:[[1,0],[2,0],[3,0],[4,0]]},q=new Map(words(w).map((x,i)=>[x,BigInt(i+1)])),P=new Map;
for(let [a,x] of q)for(let [b,y] of q){let k=(a&3)+((b&3)<<2)+((a>>2)<<4)+((b>>2)<<6);P.set(k,-x*y);}
const seam=[[1,2],[2,1],[5,6],[6,5]],inside=[[0,1],[1,0],[2,3],[3,2],[4,5],[5,4],[6,7],[7,6]],add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
function apply(f,es){let m=new Map;for(let [s,v] of f)for(let [i,j] of es){let h=hop(s,i,j,4);if(h)add(m,h[0],h[1]*v)}return m}
function local(s){return [(s&3)+((s>>4&3)<<2),(s>>2&3)+((s>>6&3)<<2)]}
function proposal(f){let o=new Map;for(let [s,v] of f){let [a,b]=local(s),V=diag(a,2,1n,17n,17n)*1000n/DEN+diag(b,2,1n,17n,17n)*1000n/DEN+12000n;add(o,s,v*V)}for(let [s,v] of apply(f,inside))add(o,s,749n*v);return o}
let T=apply(P,seam),basis=[P,T,proposal(T),apply(T,seam)],G=[],V=[],K=[];let n=0;for(let i=0;i<4;i++){G.push([]);V.push([]);K.push([]);for(let j=0;j<4;j++){let a=0n,b=0n,c=0n,k=apply(basis[j],seam.concat(inside));for(let [s,x] of basis[i]){let y=basis[j].get(s)||0n,[u,v]=local(s);a+=x*y;b+=x*y*(diag(u,2,1n,17n,17n)+diag(v,2,1n,17n,17n));c+=x*(k.get(s)||0n)}G[i].push(String(a));V[i].push(String(b));K[i].push(String(c));n+=3}}
for(let [k,val] of Object.entries({G,V,K}))A(JSON.stringify(val)===JSON.stringify(expected.r[k]));return {G,V,K,n};
}
