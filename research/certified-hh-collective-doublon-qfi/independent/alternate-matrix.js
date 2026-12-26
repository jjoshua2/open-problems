function independent(author){
function build(L,kind,e){let dim=4**L,rows=Array.from({length:dim},()=>new Map);const add=(r,j,c)=>{let v=(r.get(j)||0)+c;if(v)r.set(j,v);else r.delete(j)},D=m=>{let z=0;for(let i=0;i<L;i++)if((m>>(2*i)&3)===3)z++;return z};for(let x=0;x<dim;x++){
if(kind==='D'||kind==='n'){let p=x>>(2*e)&3,c=kind==='D'?+(p===3):((p&1)+((p>>1)&1)-1);if(c)add(rows[x],x,c);continue}
for(let spin=0;spin<2;spin++){let a=2*e+spin,b=a+2;if((x>>a&1)===(x>>b&1))continue;let y=x^(1<<a)^(1<<b),sign=(x>>(a+1)&1)?-1:1;
let c=kind==='K'?-sign:sign*(D(y)-D(x));if(c)add(rows[y],x,c)}}
return rows}
function prod(A,B){return A.map(r=>{let s=new Map;for(let[j,v]of r)for(let[k,w]of B[j]){let c=(s.get(k)||0)+v*w;if(c)s.set(k,c);else s.delete(k)}return s})}
function combine(A,B,sign){return A.map((r,i)=>{let s=new Map(r);for(let[k,v]of B[i]){let c=(s.get(k)||0)+sign*v;if(c)s.set(k,c);else s.delete(k)}return s})}
function comm(A,B){return combine(prod(A,B),prod(B,A),-1)}
let out=[];for(let a of author){let {kind,L}=a,dim=4**L,base=2,pairs=[];for(let e=0;e<=4;e++){let hs=kind==='K'?[2,3]:[2];if(!hs.some(x=>x===e||x===e+1))continue;let sites=new Set([...hs,e,e+1]);for(let f=0;f<=4;f++)if(sites.has(f)||sites.has(f+1))pairs.push([e,f])}let total=Array.from({length:dim},()=>new Map);for(let [e,f]of pairs){let off=kind==='n'?0:Math.min(e,f,base),H=build(L,kind,base-off),A=build(L,'A',e-off),B=build(L,'A',f-off);total=combine(total,comm(B,comm(H,A)),-1)}
let max=0,nnz=0,checks=0,slack=[];for(let i=0;i<dim;i++){let row=total[i];nnz+=row.size;max=Math.max(max,[...row.values()].reduce((s,v)=>s+Math.abs(v),0));for(let[j,v]of row)if(total[j].get(i)!==v)throw Error('not symmetric')}
for(let {sign,cut,w}of a.reserves){w=w.map(BigInt);let c=BigInt(cut),min=null;for(let i=0;i<dim;i++){if(w[i]<=0n)throw Error('zero');let z=0n;for(let[j,v]of total[i])z+=BigInt(j===i?sign*v:Math.abs(v))*w[j];let s=c*w[i]-1000n*z;if(s<0n)throw Error('cut');if(min===null||s<min)min=s;checks++}slack.push(String(min))}
if(max!==a.max||nnz!==a.nnz||JSON.stringify(pairs)!==JSON.stringify(a.pairs))throw Error('census');out.push({kind,L,pairs,max,nnz,checks,slack})}return out}
