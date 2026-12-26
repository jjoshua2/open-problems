function confirm(data,p=1013){
let mod=x=>(x%8+8)%8,can=A=>Math.min(...A.map(i=>A.map(j=>mod(j%8-i%8)+8*mod((j>>3)-(i>>3))).sort((a,b)=>a-b).reduce((z,x)=>64*z+x,0))),fit=A=>{for(let x=0;x<8;x++)for(let y=0;y<8;y++)if(A.every(i=>mod(i%8-x)<4&&mod((i>>3)-y)<4))return true;return false};
let inv=a=>{for(let b=1;b<p;b++)if(a*b%p===1)return b;throw Error("inverse")};let out=[];
for(let d of data){let idx=new Map(d.names.map((k,i)=>[k,i])),M=idx.size,mat=[];for(let w of d.witnesses){if(fit(w.subset))throw Error("nonlocal");let r=Array(M).fill(0);for(let j=0;j<d.d;j++)r[idx.get(can(w.subset.filter((_,i)=>i!==j)))]++;mat.push(r)}
let rank=0,det=1;for(let j=0;j<M;j++){let k=mat.findIndex((r,i)=>i>=rank&&r[j]);if(k<0)continue;if(k!==rank){[mat[k],mat[rank]]=[mat[rank],mat[k]];det=(p-det)%p}let a=mat[rank][j];det=det*a%p;let z=inv(a);for(let c=j;c<M;c++)mat[rank][c]=mat[rank][c]*z%p;for(let i=rank+1;i<M;i++)if(mat[i][j]){let f=mat[i][j];for(let c=j;c<M;c++)mat[i][c]=(mat[i][c]-f*mat[rank][c]+p*p)%p}rank++}
if(rank!==M||det===0)throw Error("rank");out.push({d:d.d,p,M,rank,det})}
return out
}