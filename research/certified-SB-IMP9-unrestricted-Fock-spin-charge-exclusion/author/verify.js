'use strict';const fs=require('fs');
function chain(d){
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a};
 class Q{constructor(n,d=1n){if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g} add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)} neg(){return new Q(-this.n,this.d)} sub(b){return this.add(b.neg())} mul(b){return new Q(this.n*b.n,this.d*b.d)} div(b){return new Q(this.n*b.d,this.d*b.n)} str(){return this.n+'/'+this.d}}
 let z=new Q(0n),o=new Q(1n);
 function bin(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x);let b=v.getBigUint64(0),m=b&((1n<<52n)-1n),e=Number((b>>52n)&2047n);if(e)m+=1n<<52n;let k=(e||1)-1075; if(b>>63n)m=-m;return k>=0?new Q(m<<BigInt(k)):new Q(m,1n<<BigInt(-k))}
 let e=d[1].map(x=>bin(x[0])),v=d[1].map(x=>bin(x[1])),n=e.length+1;
 let H=x=>[x[0].mul(bin(d[0])).add(v.reduce((s,g,i)=>s.add(g.mul(x[i+1])),z)),...e.map((a,i)=>a.mul(x[i+1]).add(v[i].mul(x[0])))],dot=(a,b)=>a.reduce((s,x,i)=>s.add(x.mul(b[i])),z);
 let X=Array(n).fill(z);X[0]=o;let Y=Array(n).fill(z),last=o,al=[],be=[],vec=[];
 for(let i=0;i<n;i++){let norm=dot(X,X);if(norm.n<=0n)throw Error('cyclic');for(let t of vec)if(dot(t,X).n)throw Error('orthogonal');vec.push(X);let HX=H(X),a=dot(X,HX).div(norm),b=norm.div(last);al.push(a);if(i)be.push(b);let R=HX.map((x,j)=>x.sub(a.mul(X[j])).sub(i?b.mul(Y[j]):z));Y=X;X=R;last=norm}
 if(X.some(x=>x.n!==0n))throw Error('termination');
 let S=10n**16n;function fl(q){let t=q.n*S/q.d;return q.n<0n&&q.n*S%q.d?t-1n:t}function sqfloor(q){let a=q.n*S*S/q.d,l=0n,r=1n;while(r*r<=a)r*=2n;while(r-l>1n){let m=(r+l)/2n;if(m*m<=a)l=m;else r=m}return l}
 return {al:al.map(a=>a.str()),be:be.map(b=>b.str()),alo:al.map(a=>fl(a).toString()),blo:be.map(b=>sqfloor(b).toString()),scale:S.toString()}
}
function sectors(d){
let S=10n**12n,fl=(n,d)=>{let t=n/d;return n<0n&&n%d?t-1n:t};
function binfloor(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x);let b=v.getBigUint64(0),m=b&((1n<<52n)-1n),e=Number((b>>52n)&2047n);if(e)m+=1n<<52n;let k=(e||1)-1075;if(b>>63n)m=-m;return k>=0?(m<<BigInt(k))*S:fl(m*S,1n<<BigInt(-k))}
let h=d.spins.up,e=h[1].map(x=>binfloor(x[0])),v=h[1].map(x=>binfloor(x[1])),ed=binfloor(h[0]);
function inertia(x,a){let piv=e.map(b=>b-x);if(piv.some(t=>!t))return null;let n=piv.filter(t=>t<0n).length,p=ed+a-x,q=1n;for(let j=0;j<9;j++){p=p*piv[j]-v[j]*v[j]*q;q*=piv[j]}if(!p)return null;return n+(p*q<0n?1:0)}
let floor=[];
for(let j=0;j<=100;j++){let aa=BigInt(j)*S/50n,ev=[];for(let k=0;k<10;k++){let lo=-6n*S,hi=6n*S;if(inertia(lo,aa)!==0||inertia(hi,aa)!==10)throw Error('inertia ends');while(hi-lo>4n){let x=(hi+lo)/2n,c=inertia(x,aa);if(c===null){x+=1n;c=inertia(x,aa);if(c===null){x-=2n;c=inertia(x,aa);if(c===null)break}}if(c<=k)lo=x;else hi=x}ev.push(lo-10n)}let sp=[0n];for(let z of ev)sp.push(sp.at(-1)+z);floor.push({a:aa.toString(),ev:ev.map(String),sp:sp.map(String)})}
let rows=[];for(let u=0;u<=10;u++)for(let v=u;v<=10;v++){let best=null;for(let f of floor){let a=BigInt(f.a),b=BigInt(f.sp[u])+BigInt(f.sp[v])-a;if(best===null||b>best.L)best={L:b,a}}rows.push({u,v,L:best.L.toString(),a:best.a.toString()})}
return{scale:S.toString(),e:e.map(String),v:v.map(String),ed:ed.toString(),floor,rows}
}
function verifyMixed(a,w){
let S=BigInt(a.scale),T=10n**12n,n=a.alo.length,ms=k=>{let m=[];for(let x=0;x<1<<n;x++){let p=0;for(let y=x;y;y&=y-1)p++;if(p===k)m.push(x)}return m},U=ms(w.u),V=ms(w.v),M=U.length,N=V.length,D=M*N,q=w.q.map(BigInt);
if(q.length!==D||q.some(x=>x<=0n))throw Error('positive q');
let al=a.alo.map(BigInt),bl=a.blo.map(BigInt),diag=m=>m.map(x=>al.reduce((s,b,j)=>s+((x>>j)&1?b:0n),0n)),ne=m=>{let id=new Int32Array(1<<n).fill(-1);m.forEach((x,i)=>id[x]=i);return m.map(x=>bl.flatMap((b,j)=>((x>>j)^(x>>(j+1)))&1?[[id[x^(3<<j)],j]]:[]))},du=diag(U),dv=diag(V),nu=ne(U),nv=ne(V);
let Ln=null,Ld=null,Nm=0n,Hhi=0n,links=0;
for(let i=0;i<M;i++)for(let j=0;j<N;j++){let p=i*N+j,x=q[p],d=du[i]+dv[j]+2n*S*BigInt(U[i]&V[j]&1),lo=d*x,hi=(d+BigInt(w.u+w.v))*x;for(let [l,b]of nu[i]){let r=l*N+j;if(!nu[l].some(c=>c[0]===i&&c[1]===b))throw Error('reverse');lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r];links++}for(let [l,b]of nv[j]){let r=i*N+l;if(!nv[l].some(c=>c[0]===j&&c[1]===b))throw Error('reverse');lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r];links++}if(Ln===null||lo*Ld<Ln*x){Ln=lo;Ld=x}Nm+=x*x;Hhi+=x*hi}
let fl=(n,d)=>{let t=n/d;return n<0n&&n%d?t-1n:t};return{u:w.u,v:w.v,D,links,L12:fl(Ln*T,Ld*S).toString(),U12:(-fl(-Hhi*T,Nm*S)).toString(),min:[Ln.toString(),(Ld*S).toString()],N:Nm.toString(),Hhi:Hhi.toString()}
}
function assemble(a,r,m){
let U=-10487128484702n,abs=x=>x<0n?-x:x,err=2n*a.alo.slice(1).reduce((s,x)=>{x=BigInt(x);return s+(abs(x)>abs(x+1n)?abs(x):abs(x+1n))},0n),err12=(err+9999n)/10000n;
let rows=r.rows.map(x=>{let L=BigInt(x.L),method="scalar shift";if(x.u===4&&x.v===5){L=BigInt(m[0].L12);method="positive q"}if(x.u===4&&x.v===6){L=BigInt(m[1].L12);method="positive q"}if(x.u===5&&x.v===6){L=BigInt(m[0].L12)-err12;method="q+PH norm"}return {...x,selected:String(L),method,gap:String(L-U)}});return{err:String(err),err12:String(err12),rows}
}
const src=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),d=src.actual;if(d.U!==2||src.sector.join(',')!=='5,5'||d.spins.up[0]!==-1||JSON.stringify(d.spins.up)!==JSON.stringify(d.spins.dn)||d.spins.up[1].length!==9||d.spins.up[1].some(x=>x[2]!==0))throw Error('source guard');const a=chain(d.spins.up),r=sectors(d),m=[];for(let [u,v,n] of [[4,5,9],[4,6,8]]){let q=[];for(let i=0;i<n;i++)q.push(...JSON.parse(fs.readFileSync('q'+u+v+'_'+String(i).padStart(2,'0')+'.json','utf8')));m.push(verifyMixed(a,{u,v,q}));}let f=assemble(a,r,m);if(f.rows.filter(x=>x.u!==5||x.v!==5).some(x=>BigInt(x.gap)<=10000000000n))throw Error('gate');console.log(JSON.stringify({scalar:r,mixed:m,final:f},null,2));