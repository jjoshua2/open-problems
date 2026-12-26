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
if(![2.188,2.646].includes(w.x)||w.y!==2.4||JSON.stringify(w.e)!==JSON.stringify([[[2.5,4],[.5,4],[.14,1.2]],[[.125,1]]]))throw Error('scope');
const centers=[[Z,Z],[dec(w.x),Z],[Z,dec(w.y)],[dec(w.x),dec(w.y)]],ao=Array.from({length:8},(_,i)=>({r:centers[i%4],p:w.e[i>>2].map(([a,c])=>[dec(a),dec(c)])}));
const dist=(x,y)=>sum(x.map((u,i)=>{let v=S(u,y[i]);if(v[0]<=0n&&v[1]>=0n)return[0n,ceil(hi(v.map(t=>t*t)),D)];return M(v,v)}));
const pairs=[];for(let i=0;i<8;i++)for(let j=0;j<8;j++){const a=[];for(let [p,c] of ao[i].p)for(let [q,d] of ao[j].p){let t=A(p,q),u=B(M(p,q),t),v=dist(ao[i].r,ao[j].r),P=ao[i].r.map((x,k)=>B(A(M(p,x),M(q,ao[j].r[k])),t)),amp=M(M(c,d),gaussian(M(u,v),false)),ov=B(amp,M(t,R(t)));let h=M(M(ov,u),S(Q(3),M(Q(2),M(u,v))));for(let C of centers)h=S(h,B(M(M(Q(2),amp),gaussian(M(t,dist(P,C)),true)),M(t,R(PI))));a.push({t,P,amp,ov,h})}pairs.push(a)}
const s=pairs.map(a=>sum(a.map(x=>x.ov))),h=pairs.map(a=>sum(a.map(x=>x.h))),v=[];
for(let a of pairs)for(let b of pairs){let ints=[];for(let x of a)for(let y of b){let t=A(x.t,y.t),pq=M(x.t,y.t),u=B(pq,t);ints.push(B(M(M(Q(2),M(x.amp,y.amp)),gaussian(M(u,dist(x.P,y.P)),true)),M(pq,R(M(PI,t)))))}v.push(sum(ints))}
const sign=(i,j)=>((i&j)===1||(i&j)===2)?-1:1;
let C=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>(i>>2)===(j>>2)?Q(sign(i%4,j%4)):Z));
function bil(a,b,vals){return sum(a.flatMap((x,i)=>b.map((y,j)=>M(M(x,y),vals[8*i+j]))))}
let coeff=[],norm=[];for(let i=0;i<4;i++){let p=bil(C[i],C[i],s),g=bil(C[i+4],C[i+4],s),cross=bil(C[i],C[i+4],s),c=B(cross,p);coeff.push(c);norm[i]=p;norm[i+4]=S(g,B(M(cross,cross),p));C[i+4]=C[i+4].map((x,j)=>S(x,M(c,C[i][j])))}
for(let i=0;i<8;i++)for(let j=0;j<8;j++){let g=bil(C[i],C[j],s);if(i!==j&&(g[0]>0n||g[1]<0n))throw Error('Gram off');if(i===j&&(g[0]>norm[i][1]||g[1]<norm[i][0]||norm[i][0]<=0n))throw Error('Gram diagonal')}
const H=Array.from({length:64},(_,i)=>bil(C[i>>3],C[i&7],h));
let V=v;for(let axis=3;axis>=0;axis--){let stride=8**(3-axis);V=Array.from({length:4096},(_,i)=>{let k=Math.floor(i/stride)%8,b=i-k*stride;return sum(C[k].map((x,j)=>M(x,V[b+j*stride])))})}
const orb=m=>Array.from({length:16},(_,i)=>i).filter(i=>m>>i&1),par=m=>orb(m).reduce((x,i)=>x^(i%4),0);const states=[];for(let u=0;u<256;u++)if(orb(u).length===2)for(let d=0;d<256;d++)if(orb(d).length===2&&par(u)===par(d))states.push(u+256*d);states.sort((a,b)=>a-b);if(states.length!==208||JSON.stringify(states)!==JSON.stringify(w.states)||!w.q.every(Number.isSafeInteger))throw Error('masks');
const occ=states.map(orb);const perms=[[[0,1,2,3],1],[[1,0,2,3],-1],[[0,1,3,2],-1],[[1,0,3,2],1]];let den=Z,num=Z,one=0,two=0,pairsSeen=0;
for(let m=0;m<states.length;m++){const x=occ[m];let d=Q(BigInt(w.q[m])**2n);for(let a of x)d=M(d,norm[a%8]);den=A(den,d);
for(let n=0;n<states.length;n++){if(orb(states[m]^states[n]).length>4||!w.q[m]||!w.q[n])continue;const y=occ[n];pairsSeen++;for(let [p,sg] of perms){const z=p.map(i=>y[i]),different=x.map((a,i)=>a!==z[i]);if(different.filter(Boolean).length>2)continue;
const weights=x.map((a,i)=>!different[i]?norm[a%8]:Z);let k=Z;for(let i=0;i<4;i++){if(different.every((v,j)=>!v||j===i)){let t=H[8*(x[i]%8)+z[i]%8];for(let j=0;j<4;j++)if(j!==i)t=M(t,weights[j]);k=A(k,t);one++}for(let j=i+1;j<4;j++)if(different.every((v,l)=>!v||l===i||l===j)){let g=V[((x[i]%8*8+z[i]%8)*8+x[j]%8)*8+z[j]%8];for(let l=0;l<4;l++)if(l!==i&&l!==j)g=M(g,weights[l]);k=A(k,g);two++}}num=A(num,M(Q(BigInt(w.q[m])*BigInt(w.q[n])*BigInt(sg)),k))}}}
if(den[0]<=0n)throw Error('norm');let nn=Z;for(let i=0;i<4;i++)for(let j=0;j<i;j++)nn=A(nn,B(I,R(dist(centers[i],centers[j]))));const E=A(B(num,den),nn);return{x:w.x,den:den.map(String),num:num.map(String),E:E.map(String),norm:norm.map(x=>x.map(String)),mix:coeff.map(x=>x.map(String)),one,two,pairsSeen,cache:cache.size}}

if(typeof require==="function"){const w=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));console.log(JSON.stringify(w.map(calc),null,2))}
