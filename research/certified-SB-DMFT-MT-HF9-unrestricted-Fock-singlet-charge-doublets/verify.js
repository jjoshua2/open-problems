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
for(let j=0;j<=200;j++){let aa=BigInt(j)*S/50n,ev=[];for(let k=0;k<10;k++){let lo=-12n*S,hi=12n*S;if(inertia(lo,aa)!==0||inertia(hi,aa)!==10)throw Error('inertia ends');while(hi-lo>4n){let x=(hi+lo)/2n,c=inertia(x,aa);if(c===null){x+=1n;c=inertia(x,aa);if(c===null){x-=2n;c=inertia(x,aa);if(c===null)break}}if(c<=k)lo=x;else hi=x}ev.push(lo-10n)}let sp=[0n];for(let z of ev)sp.push(sp.at(-1)+z);floor.push({a:aa.toString(),ev:ev.map(String),sp:sp.map(String)})}
let rows=[];for(let u=0;u<=10;u++)for(let v=u;v<=10;v++){let best=null;for(let f of floor){let a=BigInt(f.a),b=BigInt(f.sp[u])+BigInt(f.sp[v])-a;if(best===null||b>best.L)best={L:b,a}}rows.push({u,v,L:best.L.toString(),a:best.a.toString()})}
return{scale:S.toString(),e:e.map(String),v:v.map(String),ed:ed.toString(),floor,rows}
}
function verify(a,Q,k=5){
 let n=a.alo.length,m=[];for(let x=0;x<(1<<n);x++){let p=0;for(let y=x;y;y&=y-1)p++;if(p==k)m.push(x)}
 let lookup=new Int32Array(1<<n).fill(-1);m.forEach((x,i)=>lookup[x]=i);let M=m.length,D=M*(M+1)/2,S=BigInt(a.scale),q=Q.map(BigInt);
 if(q.length!==D||q.some(x=>x<=0n))throw Error('positive q');
 let al=a.alo.map(BigInt),bl=a.blo.map(BigInt),diag=m.map(x=>al.reduce((s,b,j)=>s+((x>>j)&1?b:0n),0n)),ne=m.map(x=>bl.flatMap((b,j)=>((x>>j)^(x>>(j+1)))&1?[[lookup[x^(3<<j)],j]]:[])),idx=(i,j)=>i>=j?i*(i+1)/2+j:j*(j+1)/2+i;
 let N=0n,Hlo=0n,Hhi=0n,Ln=null,Ld=null,Rn=null,Rd=null,vis=0,full=0,rows=[];
 for(let i=0;i<M;i++)for(let j=0;j<=i;j++){let p=idx(i,j),mu=i==j?1n:2n,x=q[p],d=diag[i]+diag[j]+4n*S*BigInt(m[i]&m[j]&1),lo=d*x,hi=(d+BigInt(2*k))*x,links=[...ne[i].map(([l,b])=>[idx(l,j),b]),...ne[j].map(([l,b])=>[idx(i,l),b])];for(let [r,b]of links){lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r]} if(Ln===null||lo*Ld<Ln*x){Ln=lo;Ld=x}if(Rn===null||hi*Rd>Rn*x){Rn=hi;Rd=x}N+=mu*x*x;Hlo+=mu*x*lo;Hhi+=mu*x*hi;vis+=links.length;full+=Number(mu)*links.length;rows.push(links)}
 for(let p=0;p<D;p++){let i=Math.floor((Math.sqrt(8*p+1)-1)/2),j=p-i*(i+1)/2,mu=i===j?1:2;let cnt=new Map();for(let [r,b]of rows[p]){let key=r*10+b;cnt.set(key,(cnt.get(key)||0)+1)}for(let [key,v]of cnt){let r=Math.floor(key/10),b=key%10,ri=Math.floor((Math.sqrt(8*r+1)-1)/2),rj=r-ri*(ri+1)/2,mur=ri===rj?1:2;if(mu*v!==mur*rows[r].filter(y=>y[0]===p&&y[1]===b).length)throw Error('weighted Hermitian')}}
 function fl(n,d){let t=n/d;return n<0n&&n%d?t-1n:t}
 let T=10n**12n;return {D,fullStates:M*M,vis,full,N:N.toString(),Hlo:Hlo.toString(),Hhi:Hhi.toString(),S:S.toString(),min:[Ln.toString(),(Ld*S).toString()],max:[Rn.toString(),(Rd*S).toString()],L12:fl(Ln*T,Ld*S).toString(),U12:(-fl(-Hhi*T,N*S)).toString(),rayleighLo12:fl(Hlo*T,N*S).toString()}
}
function verifyMixed(a,w){
let S=BigInt(a.scale),T=10n**12n,n=a.alo.length,ms=k=>{let m=[];for(let x=0;x<1<<n;x++){let p=0;for(let y=x;y;y&=y-1)p++;if(p===k)m.push(x)}return m},U=ms(w.u),V=ms(w.v),M=U.length,N=V.length,D=M*N,q=w.q.map(BigInt);
if(q.length!==D||q.some(x=>x<=0n))throw Error('positive q');
let al=a.alo.map(BigInt),bl=a.blo.map(BigInt),diag=m=>m.map(x=>al.reduce((s,b,j)=>s+((x>>j)&1?b:0n),0n)),ne=m=>{let id=new Int32Array(1<<n).fill(-1);m.forEach((x,i)=>id[x]=i);return m.map(x=>bl.flatMap((b,j)=>((x>>j)^(x>>(j+1)))&1?[[id[x^(3<<j)],j]]:[]))},du=diag(U),dv=diag(V),nu=ne(U),nv=ne(V);
let Ln=null,Ld=null,Nm=0n,Hhi=0n,links=0;
for(let i=0;i<M;i++)for(let j=0;j<N;j++){let p=i*N+j,x=q[p],d=du[i]+dv[j]+4n*S*BigInt(U[i]&V[j]&1),lo=d*x,hi=(d+BigInt(w.u+w.v))*x;for(let [l,b]of nu[i]){let r=l*N+j;if(!nu[l].some(c=>c[0]===i&&c[1]===b))throw Error('reverse');lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r];links++}for(let [l,b]of nv[j]){let r=i*N+l;if(!nv[l].some(c=>c[0]===j&&c[1]===b))throw Error('reverse');lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r];links++}if(Ln===null||lo*Ld<Ln*x){Ln=lo;Ld=x}Nm+=x*x;Hhi+=x*hi}
let fl=(n,d)=>{let t=n/d;return n<0n&&n%d?t-1n:t};return{u:w.u,v:w.v,D,links,L12:fl(Ln*T,Ld*S).toString(),U12:(-fl(-Hhi*T,Nm*S)).toString(),min:[Ln.toString(),(Ld*S).toString()],N:Nm.toString(),Hhi:Hhi.toString()}
}
function assemble(r,m,f){let U=BigInt(f.U12),rows=r.rows.map(x=>{let L=BigInt(x.L),method="scalar shift";if(x.u===4&&x.v===5){L=BigInt(m[0].L12);method="positive q"}if(x.u===5&&x.v===6){L=BigInt(m[1].L12);method="positive q"}if(x.u===5&&x.v===5){L=BigInt(f.L12);method="positive q balanced"}return{...x,selected:String(L),method,gap:String(L-U)}});if(rows.filter(x=>x.u!==5||x.v!==5).some(x=>BigInt(x.gap)<10000000000n)||U-BigInt(f.L12)>10000000n)throw Error('gate');return rows}
let src=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),d=src.actual;if(d.U!==4||d.spins.up[0]!==-2||src.sector.join(',')!=='5,5'||d.spins.up[1].length!==9||JSON.stringify(d.spins.up)!==JSON.stringify(d.spins.dn)||d.spins.up[1].some(x=>x[2]!==0))throw Error('source guard');let read=(uv,n)=>{let q=[];for(let i=0;i<n;i++)q.push(...JSON.parse(fs.readFileSync('q'+uv+'_'+String(i).padStart(2,'0')+'.json','utf8')));return q};let a=chain(d.spins.up),r=sectors(d),q=read('55',8),f=verify(a,q,5),m=[verifyMixed(a,{u:4,v:5,q:read('45',9)}),verifyMixed(a,{u:5,v:6,q:read('56',9)})],rows=assemble(r,m,f),qm=[...q];qm[0]=(BigInt(qm[0])*101n/100n).toString();let mutation=verify(a,qm,5),zeroRejected=false;try{let z=[...q];z[0]='0';verify(a,z,5)}catch(e){if(!String(e).includes('positive q'))throw e;zeroRejected=true}if(!zeroRejected)throw Error('zero');console.log(JSON.stringify({chain:a,scalar:r,fixed:f,mixed:m,rows,mutation,zeroRejected},null,2));