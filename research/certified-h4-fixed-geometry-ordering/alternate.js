const D=10n**90n;
function floor(n,d){if(d<=0n)throw Error('den');return n<0n?-((-n+d-1n)/d):n/d}const ceil=(n,d)=>-floor(-n,d);
function Q(n,d=1){n=BigInt(n);d=BigInt(d);return [floor(n*D,d),ceil(n*D,d)]}
const A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],S=(x,y)=>A(x,N(y)),lo=x=>x.reduce((a,b)=>a<b?a:b),hi=x=>x.reduce((a,b)=>a>b?a:b),Z=Q(0),I=Q(1);
const M=(x,y)=>{let a=x.flatMap(u=>y.map(v=>u*v));return [floor(lo(a),D),ceil(hi(a),D)]};
const B=(x,y)=>{if(y[0]<=0n)throw Error('division');return [lo(x.flatMap(u=>y.map(v=>floor(u*D,v)))),hi(x.flatMap(u=>y.map(v=>ceil(u*D,v))))]};
function rt(n){if(n<0n)throw Error('negative');let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){const m=(a+b)>>1n;if(m*m<=n)a=m;else b=m}return a}
const R=x=>[rt(x[0]*D),rt(x[1]*D)+1n],sum=a=>a.reduce(A,Z);
function atan(k){let s=Z,t=Q(1,k);for(let j=0;j<140;j++){const u=B(t,Q(2*j+1));s=A(s,j%2?N(u):u);t=B(t,Q(k*k))}return [s[0],s[1]+B(t,Q(281))[1]]}
const PI=S(M(Q(16),atan(5)),M(Q(4),atan(239)));
const cache=new Map();
function gaussian(x,boys){if(x[0]<0n)throw Error('x');const key=boys+':'+x.join(',');if(cache.has(key))return cache.get(key);
let t=I,s=I;let j=0;for(j=1;j<=440;j++){t=B(M(t,x),Q(j));const u=boys?B(t,Q(2*j+1)):t;s=A(s,j%2?N(u):u)}if(x[1]>=D*440n)throw Error('tail');t=B(M(t,x),Q(j));const u=boys?B(t,Q(2*j+1)):t;const r=[s[0]-u[1],s[1]];cache.set(key,r);return r}
function dec(x){let [a,b='']=String(x).split('.');return Q(BigInt(a+b),10n**BigInt(b.length))}
function calc(w){
const r=[[Z,Z],[dec(w.x),Z],[Z,dec(w.y)],[dec(w.x),dec(w.y)]],pr=w.exps.map(([a,c])=>[dec(a),dec(c)]);
const dist=(x,y)=>sum(x.map((u,i)=>{let v=S(u,y[i]);if(v[0]<=0n&&v[1]>=0n)return [0n,ceil(hi(v.map(t=>t*t)),D)];return M(v,v)}));
const pairs=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++){const a=[];for(let [p,c] of pr)for(let [q,d] of pr){let t=A(p,q),u=B(M(p,q),t),v=dist(r[i],r[j]),P=r[i].map((x,k)=>B(A(M(p,x),M(q,r[j][k])),t)),amp=M(M(c,d),gaussian(M(u,v),false)),ov=B(amp,M(t,R(t)));let h=M(M(ov,u),S(Q(3),M(Q(2),M(u,v))));for(let C of r)h=S(h,B(M(M(Q(2),amp),gaussian(M(t,dist(P,C)),true)),M(t,R(PI))));a.push({t,P,amp,ov,h})}pairs.push(a)}
const s=pairs.map(a=>sum(a.map(x=>x.ov))),h=pairs.map(a=>sum(a.map(x=>x.h))),v=[];
for(let a of pairs)for(let b of pairs){let ints=[];for(let x of a)for(let y of b){let t=A(x.t,y.t),pq=M(x.t,y.t),u=B(pq,t);ints.push(B(M(M(Q(2),M(x.amp,y.amp)),gaussian(M(u,dist(x.P,y.P)),true)),M(pq,R(M(PI,t)))))}v.push(sum(ints))}
const sign=(i,j)=>((i&j)===1||(i&j)===2)?-1:1;
function transform(vals,n){return Array.from({length:4**n},(_,i)=>sum(vals.map((x,j)=>{let p=1;for(let k=0;k<n;k++)p*=sign((i>>(2*k))&3,(j>>(2*k))&3);return p===1?x:N(x)})))}
const G=transform(s,2),H=transform(h,2),V=transform(v,4),norm=Array.from({length:4},(_,i)=>G[5*i]);for(let i=0;i<16;i++)if(i%5!==0&&(G[i][0]>0n||G[i][1]<0n))throw Error('parity');
const orb=m=>Array.from({length:8},(_,i)=>i).filter(i=>m>>i&1);const masks=Array.from({length:256},(_,i)=>i).filter(i=>orb(i&15).length===2&&orb(i&240).length===2);if(JSON.stringify(masks)!==JSON.stringify(w.states)||!w.q.every(Number.isSafeInteger))throw Error('sector');const perms=[];function perm(a,b=[],sg=1){if(!a.length)perms.push([b,sg]);else a.forEach((v,i)=>perm(a.filter((_,j)=>j!==i),b.concat(v),sg*(-1)**i))}perm([0,1,2,3]);
let den=Z,num=Z;let elem=0;
for(let m=0;m<masks.length;m++){const x=orb(masks[m]);let d=Q(BigInt(w.q[m])**2n);for(let a of x)d=M(d,norm[a%4]);den=A(den,d);
for(let n=0;n<masks.length;n++){if(!w.q[m]||!w.q[n])continue;const y=orb(masks[n]);for(let [p,sg] of perms){const z=p.map(i=>y[i]);if(x.some((a,i)=>(a>>2)!==(z[i]>>2)))continue;
const weights=x.map((a,i)=>a===z[i]?norm[a%4]:Z);let k=Z;for(let i=0;i<4;i++){let t=H[4*(x[i]%4)+z[i]%4];for(let j=0;j<4;j++)if(j!==i)t=M(t,weights[j]);k=A(k,t);for(let j=i+1;j<4;j++){let g=V[((x[i]%4*4+z[i]%4)*4+x[j]%4)*4+z[j]%4];for(let l=0;l<4;l++)if(l!==i&&l!==j)g=M(g,weights[l]);k=A(k,g)}}num=A(num,M(Q(BigInt(w.q[m])*BigInt(w.q[n])*BigInt(sg)),k));elem++}}}
if(den[0]<=0n||norm.some(x=>x[0]<=0n))throw Error('Gram');let nn=Z;for(let i=0;i<4;i++)for(let j=0;j<i;j++)nn=A(nn,B(I,R(dist(r[i],r[j]))));const E=A(B(num,den),nn);return {x:w.x,den:den.map(String),num:num.map(String),E:E.map(String),norm:norm.map(x=>x.map(String)),permutations:elem,cache:cache.size};
}
if(typeof require==="function"){let ws=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));console.log(JSON.stringify(ws.map(calc),null,2))}
