function run(L,params,exact=false){
const n=L*L,S=1<<L, K=S*S,z=exact?0n:0,o=exact?1n:1;
const weights=params.map(([p,q])=>exact?[BigInt(p*p),BigInt(q*q),BigInt(p*q)]:[1,(q/p)*(q/p),q/p]);
const deg=(r,c)=>4-(r===0)-(c===0)-(r===L-1)-(c===L-1);
let edges=[]; let plaquettes=[]; for(let r=0;r<L-1;r++)for(let c=0;c<L-1;c++)plaquettes.push([r,c]);
for(let r=0;r<L;r++)for(let c=0;c<L;c++)for(let [dr,dc,t] of [[0,1,0],[1,0,0],[1,1,1],[1,-1,1],[0,2,2],[2,0,2]]){
let a=r+dr,b=c+dc;if(a>=L||b<0||b>=L)continue;
let g=t===0?Math.min(2,8-deg(r,c)-deg(a,b)):t+2;
edges.push([r,c,a,b,g,t===0]);
}
const PC=Array.from({length:S},(_,x)=>{let k=0;while(x){k+=x&1;x>>=1}return k});
const hor=Array.from({length:S},(_,x)=>L-1-PC[(x^(x>>1))&(S/2-1)]);
function part(hole,withM){
const A=exact?Array:Float64Array;let R=Array.from({length:L},()=>[]),C=Array.from({length:L},()=>[]),P=Array.from({length:L},()=>[]),Far=Array.from({length:L},()=>[]),hf=o;
for(let e of edges){let[r,c,a,b,g,phys]=e;if(r*L+c===hole||a*L+b===hole){hf*=weights[g][2];continue}
if(a===r)R[r].push([c,b,g]);else if(a===r+1)C[a].push([c,b,g]);else Far[a].push([c,g]);}
if(params.length>5)for(let [r,c] of plaquettes){if([r*L+c,r*L+c+1,(r+1)*L+c,(r+1)*L+c+1].includes(hole))hf*=weights[5][2];else P[r+1].push(c);}
function row(r,x){let v=o;for(let[c,b,g]of R[r])v*=weights[g][((x>>c)^(x>>b))&1];return v}
function near(r,x,y){let v=o;for(let[c,b,g]of C[r])v*=weights[g][((x>>c)^(y>>b))&1];for(let c of P[r])v*=weights[5][((x>>c)^(x>>(c+1))^(y>>c)^(y>>(c+1)))&1];return v}
let f=new A(K),m=withM?new A(K):null;
let rw=Array.from({length:L},(_,r)=>Array.from({length:S},(_,x)=>row(r,x)));
for(let x=0;x<S;x++)for(let y=0;y<S;y++){
let i=x*S+y;f[i]=rw[0][x]*rw[1][y]*near(1,x,y);
if(withM)m[i]=f[i]*(exact?BigInt(hor[x]+hor[y]+L-PC[x^y]):hor[x]+hor[y]+L-PC[x^y]);}
for(let r=2;r<L;r++){
let nf=new A(K),nm=withM?new A(K):null;let a=new A(S),b=withM?new A(S):null;
let far=Array.from({length:L},(_,i)=>{let e=Far[r].find(x=>x[0]===i);return e?weights[e[1]]:[o,o]});
for(let y=0;y<S;y++){
for(let x=0;x<S;x++){a[x]=f[x*S+y];if(withM)b[x]=m[x*S+y]}
for(let j=0;j<L;j++){let d=1<<j,[p,q]=far[j];for(let x=0;x<S;x++)if(!(x&d)){let u=a[x],v=a[x+d];a[x]=p*u+q*v;a[x+d]=q*u+p*v;if(withM){u=b[x];v=b[x+d];b[x]=p*u+q*v;b[x+d]=q*u+p*v}}}
for(let u=0;u<S;u++){let i=y*S+u,w=rw[r][u]*near(r,y,u);nf[i]=a[u]*w;if(withM)nm[i]=(b[u]+a[u]*(exact?BigInt(hor[u]+L-PC[y^u]):hor[u]+L-PC[y^u]))*w}
}
f=nf;m=nm;}
let Z=z,M=z;for(let i=0;i<K;i++){Z+=f[i];if(withM)M+=m[i]}return [Z,M,hf];}
let [Z,M]=part(-1,true);let X=z,holes=[];
for(let r=0;r<Math.ceil(L/2);r++)for(let c=r;c<Math.ceil(L/2);c++){
let orbit=new Set;for(let i of [r,L-1-r])for(let j of [c,L-1-c]){orbit.add(i*L+j);orbit.add(j*L+i)}
let [p,_,hf]=part(r*L+c,false);X+=p*hf*(exact?BigInt(orbit.size):orbit.size);holes.push([r,c,orbit.size,p,hf])}
let B=2*L*(L-1);if(exact)return {Z:String(Z),M:String(M),X:String(X),num:String(BigInt(B)*Z-2n*M-3n*X),den:String(BigInt(n)*Z),holes:holes.map(x=>x.map(String)),edges:edges.length};
return {E:(B-2*M/Z-3*X/Z)/n, Z,M,X};}
function literal(L,p){let N=L*L,B=2*L*(L-1),edges=[],pl=[];const deg=(r,c)=>4-(r===0)-(c===0)-(r===L-1)-(c===L-1);
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let r=Math.floor(i/L),c=i%L,s=Math.floor(j/L),d=j%L,dr=s-r,dc=Math.abs(c-d),k=-1;
if(dr+dc===1)k=Math.min(2,8-deg(r,c)-deg(s,d));else if(dr===1&&dc===1)k=3;else if(dr+dc===2&&(!dr||!dc))k=4;if(k>=0)edges.push([i,j,k]);}
if(p.length>5)for(let r=0;r<L-1;r++)for(let c=0;c<L-1;c++)pl.push([r*L+c,r*L+c+1,(r+1)*L+c,(r+1)*L+c+1]);
let w=Array(1<<N),Z=0n,M=0n,X=0n;for(let s=0;s<w.length;s++){let v=1n,m=0;for(let [i,j,k] of edges){let b=((s>>i)^(s>>j))&1;v*=BigInt(p[k][b]);if(k<3&&!b)m++}for(let ids of pl){let b=ids.reduce((q,i)=>q^((s>>i)&1),0);v*=BigInt(p[5][b])}w[s]=v;Z+=v*v;M+=BigInt(m)*v*v}
for(let s=0;s<w.length;s++)for(let i=0;i<N;i++)X+=w[s]*w[s^(1<<i)];return {Z:String(Z),M:String(M),X:String(X),num:String(BigInt(B)*Z-2n*M-3n*X),den:String(BigInt(N)*Z)};}
if(typeof module!=="undefined")module.exports={run,literal};
