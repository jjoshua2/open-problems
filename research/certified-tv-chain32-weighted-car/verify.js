function certify(N,V,ws,niter){
const D=1<<N,S=ws.reduce((a,b)=>a+b,0), diag=new Int32Array(D),links=Array.from({length:D},()=>[]);
for(let x=0;x<D;x++)for(let i=0;i<N-1;i++){let a=(x>>i)&1,b=(x>>(i+1))&1;diag[x]+=V*ws[i]*(a===b?1:-1);if(a!==b)links[x].push([x^(3<<i),4*ws[i]])}
const shift=(V+4)*S;let u=new Float64Array(D).fill(1),v=new Float64Array(D);
for(let t=0;t<niter;t++){let m=0;for(let x=0;x<D;x++){let y=(shift-diag[x])*u[x];for(const [z,w] of links[x])y+=w*u[z];v[x]=y;m=Math.max(m,y)}for(let x=0;x<D;x++)u[x]=v[x]/m}
let q=Array.from(u,x=>BigInt(Math.max(1,Math.round(x*1e12))));
// normalize separately per charge! Above global power underflows high energy charge sectors. Instead redo each charge independently.
const charge=x=>{let n=0;while(x){x&=x-1;n++}return n};const groups=Array.from({length:N+1},()=>[]);for(let x=0;x<D;x++)groups[charge(x)].push(x);
u.fill(1);
for(let t=0;t<niter;t++){for(const g of groups){let m=0;for(const x of g){let y=(shift-diag[x])*u[x];for(const [z,w] of links[x])y+=w*u[z];v[x]=y;m=Math.max(m,y)}for(const x of g)u[x]=v[x]/m}}
q=Array.from(u,x=>BigInt(Math.max(1,Math.round(x*1e12))));
let nb=0n,db=1n,first=true,rows=[];
for(let p=0;p<=N;p++){let n=0n,d=1n,f=true; for(const x of groups[p]){let a=BigInt(diag[x])*q[x];for(const [z,w] of links[x])a-=BigInt(w)*q[z];if(f||a*d<n*q[x]){n=a;d=q[x];f=false}}if(first||n*db<nb*d){nb=n;db=d;first=false}rows.push([p,groups[p].length,String(n),String(d)])}
return {N,V,ws,niter,rows,bound:(Number(nb)/Number(db)/S+V)/4,n:String(nb+BigInt(V*S)*db),d:String(db*BigInt(4*S))}
}
const out=[];for(const V of [1,2,4])for(const [N,w] of [[8,[1,2,3,4,3,2,1]],[10,[1,3,5,7,8,7,5,3,1]],[12,[1,3,6,9,11,12,11,9,6,3,1]]])out.push(certify(N,V,w,600));for(const V of [1,2,4])out.push(certify(12,V,[1,4,9,15,20,22,20,15,9,4,1],900));
for(const [V,L] of [[1,-509753],[2,-398149],[4,-244374]]) {let candidates=out.filter(r=>r.V===V),good=candidates.some(r=>BigInt(r.n)*1000000n>=BigInt(L)*BigInt(r.d));if(!good)throw Error("floor failed");}
console.log(JSON.stringify(out));