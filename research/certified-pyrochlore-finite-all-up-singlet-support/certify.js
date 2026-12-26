function matrices(){
 let masks=Array.from({length:256},(_,x)=>x).filter(x=>{let c=0;while(x){x&=x-1;c++}return c===4}),ix=new Map(masks.map((x,i)=>[x,i])),n=masks.length;
 let mat=(edges)=>Array.from({length:n},(_,i)=>{let x=masks[i],r=Array(n).fill(0);for(let [a,b] of edges){let y=((x>>a)&1)!==((x>>b)&1)?x^(1<<a)^(1<<b):x;r[ix.get(y)]+=2;r[i]-=1}return r});
 let tet=o=>{let a=[];for(let j=o;j<o+4;j++)for(let k=j+1;k<o+4;k++)a.push([j,k]);return a};let A=mat(tet(0)),B=mat(tet(4)),C=mat([[0,4]]);
 let P=X=>X.map((r,i)=>r.map((x,j)=>r.reduce((s,z,k)=>s+z*X[k][j],0)-4*x-(i===j?12:0)));
 let PA=P(A),PB=P(B),M=A.map((r,i)=>r.map((x,j)=>48*(x+B[i][j])+576*C[i][j])),Q=A.map((r,i)=>r.map((x,j)=>(i===j?96:0)-PA[i][j]-PB[i][j]));
 return {M,Q,n,masks,A,B,C,PA,PB};
}
function certify(){
 let {M,Q,masks,PA,PB}=matrices(),ix=new Map(masks.map((x,i)=>[x,i]));let mat=e=>masks.map((x,i)=>{let r=Array(masks.length).fill(0);for(let [a,b] of e){let y=((x>>a&1)!==(x>>b&1))?x^(1<<a)^(1<<b):x;r[ix.get(y)]+=2;r[i]-=1}return r});let e=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e.push([2*i,2*j]);let A=mat(e),B=mat(Array.from({length:4},(_,i)=>[2*i,2*i+1]));
 function psd(A,den,mu){let X=A.map((r,i)=>r.map((x,j)=>BigInt(x)*1000000n-(i===j?BigInt(mu)*BigInt(den):0n))),p=1n,all=[];for(let k=0;k<X.length;k++){let v=X[k][k];if(v<=0n)throw Error("not PD");all.push(v);for(let i=k+1;i<X.length;i++)for(let j=i;j<X.length;j++){let z=v*X[i][j]-X[i][k]*X[k][j];if(z%p)throw Error("Bareiss");X[i][j]=X[j][i]=z/p;}p=v}return {pivots:all.length,min:String(all.reduce((a,b)=>a<b?a:b)),last:String(p)};}
 let star=[];for(let [l4,mu] of [[2,-2000001],[3,-1912231],[4,-1850783],[5,-1805104],[6,-1769780],[8,-1718758],[12,-1658299],[16,-1623831]]){let C=A.map((r,i)=>r.map((x,j)=>4*x+(1+l4)*B[i][j]+(i===j?12*l4-12:0)));star.push({l4,mu,allSectorMu:Math.min(mu,(-11+l4)*250000),proof:psd(C,16,mu)});}
 let pair=[];for(let [l4,mu] of [[4,-355787],[6,-318552],[8,-300444],[12,-282899],[16,-274380]]){let C=M.map((r,i)=>r.map((x,j)=>x+12*l4*Q[i][j]));pair.push({l4,mu,proof:psd(C,2304,mu)});}
 return {star,pair};
}