'use strict'; const fs=require('fs');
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
function verify(a,Q,k=5){
 let n=a.alo.length,m=[];for(let x=0;x<(1<<n);x++){let p=0;for(let y=x;y;y&=y-1)p++;if(p==k)m.push(x)}
 let lookup=new Int32Array(1<<n).fill(-1);m.forEach((x,i)=>lookup[x]=i);let M=m.length,D=M*(M+1)/2,S=BigInt(a.scale),q=Q.map(BigInt);
 if(q.length!==D||q.some(x=>x<=0n))throw Error('positive q');
 let al=a.alo.map(BigInt),bl=a.blo.map(BigInt),diag=m.map(x=>al.reduce((s,b,j)=>s+((x>>j)&1?b:0n),0n)),ne=m.map(x=>bl.flatMap((b,j)=>((x>>j)^(x>>(j+1)))&1?[[lookup[x^(3<<j)],j]]:[])),idx=(i,j)=>i>=j?i*(i+1)/2+j:j*(j+1)/2+i;
 let N=0n,Hlo=0n,Hhi=0n,Ln=null,Ld=null,Rn=null,Rd=null,vis=0,full=0,rows=[];
 for(let i=0;i<M;i++)for(let j=0;j<=i;j++){let p=idx(i,j),mu=i==j?1n:2n,x=q[p],d=diag[i]+diag[j]+2n*S*BigInt(m[i]&m[j]&1),lo=d*x,hi=(d+BigInt(2*k))*x,links=[...ne[i].map(([l,b])=>[idx(l,j),b]),...ne[j].map(([l,b])=>[idx(i,l),b])];for(let [r,b]of links){lo-=(bl[b]+1n)*q[r];hi-=bl[b]*q[r]} if(Ln===null||lo*Ld<Ln*x){Ln=lo;Ld=x}if(Rn===null||hi*Rd>Rn*x){Rn=hi;Rd=x}N+=mu*x*x;Hlo+=mu*x*lo;Hhi+=mu*x*hi;vis+=links.length;full+=Number(mu)*links.length;rows.push(links)}
 for(let p=0;p<D;p++){let i=Math.floor((Math.sqrt(8*p+1)-1)/2),j=p-i*(i+1)/2,mu=i===j?1:2;let cnt=new Map();for(let [r,b]of rows[p]){let key=r*10+b;cnt.set(key,(cnt.get(key)||0)+1)}for(let [key,v]of cnt){let r=Math.floor(key/10),b=key%10,ri=Math.floor((Math.sqrt(8*r+1)-1)/2),rj=r-ri*(ri+1)/2,mur=ri===rj?1:2;if(mu*v!==mur*rows[r].filter(y=>y[0]===p&&y[1]===b).length)throw Error('weighted Hermitian')}}
 function fl(n,d){let t=n/d;return n<0n&&n%d?t-1n:t}
 let T=10n**12n;return {D,fullStates:M*M,vis,full,N:N.toString(),Hlo:Hlo.toString(),Hhi:Hhi.toString(),S:S.toString(),min:[Ln.toString(),(Ld*S).toString()],max:[Rn.toString(),(Rd*S).toString()],L12:fl(Ln*T,Ld*S).toString(),U12:(-fl(-Hhi*T,N*S)).toString(),rayleighLo12:fl(Hlo*T,N*S).toString()}
}
const src=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));if(src.actual.U!==2||src.sector.join(',')!=='5,5'||src.actual.spins.up[1].length!==9||JSON.stringify(src.actual.spins.up)!==JSON.stringify(src.actual.spins.dn)||src.actual.spins.up[1].some(x=>x[2]!==0))throw Error('source guards');
const a=chain(src.actual.spins.up),q=process.argv.slice(3).flatMap(p=>JSON.parse(fs.readFileSync(p,'utf8'))),r=verify(a,q);const qm=[...q];qm[0]=(BigInt(qm[0])*101n/100n).toString();let rejected=false;try{const q0=[...q];q0[0]='0';verify(a,q0)}catch(e){if(!String(e).includes('positive q'))throw e;rejected=true}if(!rejected)throw Error('zero mutation accepted');console.log(JSON.stringify({chain:a,result:r,mutation:verify(a,qm),zeroRejected:rejected},null,2));
