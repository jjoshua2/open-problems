function certifySigned(rows,propose=true){
const D=rows.length,A=rows.map(r=>new Map(r.map(([j,x])=>[j,BigInt(x)]))),ck=(z,m)=>{if(!z)throw Error(m)};
for(let i=0;i<D;i++){ck(A[i].size===rows[i].length,'duplicate');for(let[j,v]of A[i]){ck(Number.isSafeInteger(j)&&j>=0&&j<D&&v!==0n,'entry');ck(A[j].get(i)===v,'Hermitian real symmetry')}}
const out=[];for(let sign of [1n,-1n]){let shift=A.reduce((a,r,i)=>{let v=-sign*(r.get(i)||0n);return v>a?v:a},0n)+1n,w=Array(D).fill(1n);
const action=(i,w)=>[...A[i]].reduce((a,[j,v])=>a+(i===j?sign*v:v<0n?-v:v)*w[j],0n);
for(let k=0;k<48;k++){let a=w.map((v,i)=>action(i,w)+shift*v),m=a.reduce((u,v)=>v>u?v:u,1n);w=a.map(v=>1n+v*1000000n/m)}
let cut=0n;for(let i=0;i<D;i++){let x=action(i,w)*1000n;let c=x>=0n?(x+w[i]-1n)/w[i]:x/w[i];if(c>cut)cut=c}let min=null;for(let i=0;i<D;i++){let s=cut*w[i]-1000n*action(i,w);ck(w[i]>0n&&s>=0n,'PSD weighted signed row');if(min===null||s<min)min=s}out.push({sign:String(sign),cut:String(cut),w:w.map(String),minSlack:String(min)})}return out}
