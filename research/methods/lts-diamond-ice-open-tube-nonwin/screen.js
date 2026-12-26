function matrix(W){
 let n=W*W,edges=[];for(let y=0;y<W;y++)for(let x=0;x<W;x++){let i=x+W*y;edges.push([i,i]);if(x)edges.push([i,i-1]);if(y)edges.push([i,i-W]);}
 let masks=Array.from({length:1<<n},(_,i)=>i).filter(i=>{let c=0;while(i){i&=i-1;c++}return c%2===0}),ix=new Map(masks.map((x,i)=>[x,i])),dim=masks.length,mat=Array.from({length:dim},()=>new Float64Array(dim)),d=new Int8Array(2*n),a=0,b=0,g=0,good=2*n,P=Array.from({length:2*n+1},(_,i)=>3**i),total=0;
 // Gray code update two endpoints at each toggle. Add integer weight 3^(# sites horiz degree0 or3).
 for(let k=0;k<1<<edges.length;k++){if(k){let z=k&-k,j=31-Math.clz32(z),[i,l]=edges[j];g^=z;let t=g&z?1:-1;for(let h of [i,l+n]){let old=d[h];good-=old===0||old===3?1:0;d[h]+=t;good+=d[h]===0||d[h]===3?1:0;}a^=1<<i;b^=1<<l;}
 if((ix.has(a))!==(ix.has(b)))throw Error("parity");if(ix.has(a)){mat[ix.get(a)][ix.get(b)]+=P[good];total+=P[good];}}
 if(!Number.isSafeInteger(total)||mat.some(r=>r.some(x=>!Number.isSafeInteger(x))))throw Error("integer range");
 return {W,n,edges,masks,mat,total};
}
function proposal(W){let {n,mat,masks}=matrix(W),v=new Float64Array(masks.length).fill(1);for(let j=0;j<80;j++){let w=v.map((_,i)=>mat[i].reduce((s,a,k)=>s+a*v[k],0)),m=w.reduce((a,b)=>Math.max(a,b));v=w.map(x=>x/m);}return Array.from(v,x=>Math.max(1,Math.round(x*1e10)))}
function certify(W,vec){let {n,edges,masks,mat,total}=matrix(W);if(vec.length!==masks.length||!vec.every(x=>Number.isSafeInteger(x)&&x>0))throw Error("witness");let lo=null,ld=null,hi=null,hd=null;for(let i=0;i<vec.length;i++){let s=mat[i].reduce((z,a,j)=>z+BigInt(a)*BigInt(vec[j]),0n),d=BigInt(vec[i]);if(lo===null||s*ld<lo*d){lo=s;ld=d}if(hi===null||s*hd>hi*d){hi=s;hd=d}}
 let p=1507044923400n,q=1000000000000n,k=BigInt(2*n),nonwin=hi*q**k<hd*(2n*p)**k;
 return {W,n,edges:edges.length,dim:vec.length,total:String(total),lo:[String(lo),String(ld)],hi:[String(hi),String(hd)],nonwin,lowerDisplay:.5*(Number(lo)/Number(ld))**(1/(2*n)),upperDisplay:.5*(Number(hi)/Number(hd))**(1/(2*n))};}
