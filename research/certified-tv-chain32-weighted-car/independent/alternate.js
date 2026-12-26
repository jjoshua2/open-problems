function alternate(rows){
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n},apply=(x,i,make)=>{let bit=1<<i;if(Boolean(x&bit)===make)return null;return[x^bit,pc(x&(bit-1))%2?-1:1]};
const assert=(b,m)=>{if(!b)throw Error(m)};
let results=[];
for(let r of rows){
 const {N,V,ws}=r,D=1<<N,S=ws.reduce((a,b)=>a+b,0),d=new Int32Array(D),cols=Array.from({length:D},()=>[]),groups=Array.from({length:N+1},()=>[]);
 const cover=new Array(32).fill(0);for(let j=0;j<32;j++){assert(new Set(Array.from({length:N},(_,i)=>(j+i)%32)).size===N);for(let i=0;i<N-1;i++)cover[(j+i)%32]+=ws[i]}assert(cover.every(x=>x===S));
 for(let x=0;x<D;x++){
  groups[pc(x)].push(x);
  for(let i=0;i<N-1;i++){const a=Number(Boolean(x&(1<<i))),b=Number(Boolean(x&(1<<(i+1))));d[x]+=V*ws[i]*(4*a*b-2*(a+b)+1);for(let [src,dst]of [[i,i+1],[i+1,i]]){let p=apply(x,src,false);if(!p)continue;let q=apply(p[0],dst,true);if(!q)continue;assert(p[1]*q[1]===1&&pc(q[0])===pc(x));cols[x].push([q[0],-4*ws[i]*p[1]*q[1]])}}
 }
 assert(groups.flat().length===D);
 let q=Array(D).fill(1n),shift=V*S+1,u=new Float64Array(D).fill(1),v=new Float64Array(D);
 // Distinct shift and sum normalization; only exact integer row checks are proof.
 for(let it=0;it<1300;it++){for(let g of groups){let s=0;for(let x of g){let z=(shift-d[x])*u[x];for(let [y,c]of cols[x])z-=c*u[y];v[x]=z;s+=z}for(let x of g)u[x]=v[x]/s}}
 let M=Math.max(...u);q=Array.from(u,x=>BigInt(Math.max(1,Math.round(x/M*1e14))));
 let lo=null,loc=[],cnt=0;
 for(let p=0;p<=N;p++){
  let val=null;for(let x of groups[p]){let a=BigInt(d[x])*q[x];for(let [y,c]of cols[x])a+=BigInt(c)*q[y];if(!val||a*val[1]<val[0]*q[x])val=[a,q[x]];cnt++}
  if(!lo||val[0]*lo[1]<lo[0]*val[1])lo=val;loc.push([p,groups[p].length,...val.map(String)]);
 }
 assert(cnt===D);
 let n=lo[0]+BigInt(V*S)*lo[1],den=lo[1]*BigInt(4*S);results.push({V,N,ws,n:String(n),d:String(den),rows:loc});
}
for(let [V,L]of [[1,-509753],[2,-398149],[4,-244374]])assert(results.some(r=>r.V===V&&BigInt(r.n)*1000000n>=BigInt(L)*BigInt(r.d)),"floor "+V);
return results;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(alternate(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
