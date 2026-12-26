function chain(N,V,w,iters,scale=1e30){
let D=1<<N,S=w.reduce((a,b)=>a+b,0),diag=new Int32Array(D),deg=new Uint8Array(D),targets=new Uint32Array(D*(N-1)),weights=new Int32Array(D*(N-1)),groups=Array.from({length:N+1},()=>[]);
for(let x=0;x<D;x++){let k=0,y=x;while(y){y&=y-1;k++}groups[k].push(x);for(let i=0;i<N-1;i++){let a=(x>>i)&1,b=(x>>(i+1))&1;diag[x]+=V*w[i]*(a===b?1:-1);if(a!==b){let t=x*(N-1)+deg[x]++;targets[t]=x^(3<<i);weights[t]=4*w[i]}}}
let shift=(V+4)*S,u=new Float64Array(D).fill(1),v=new Float64Array(D),rows=[];
for(let p=0;p<=Math.floor(N/2);p++){let g=groups[p];for(let t=0;t<iters;t++){let m=0;for(let x of g){let y=(shift-diag[x])*u[x],i=x*(N-1),end=i+deg[x];for(;i<end;i++)y+=weights[i]*u[targets[i]];v[x]=y;m=Math.max(m,y)}for(let x of g)u[x]=v[x]/m}
let q=new Float64Array(D);for(let x of g)q[x]=Math.max(1,Math.round(u[x]*scale));
let ln=0n,ld=1n,first=true;for(let x of g){if(!Number.isInteger(q[x])||q[x]<=0)throw Error('invalid positive proposal');let a=BigInt(diag[x])*BigInt(q[x]),i=x*(N-1),end=i+deg[x];for(;i<end;i++)a-=BigInt(weights[i])*BigInt(q[targets[i]]);let b=BigInt(q[x]);if(first||a*ld<ln*b){ln=a;ld=b;first=false}}
rows.push({p,n:g.length,numerator:String(ln),denominator:String(ld),bound:(Number(ln)/Number(ld)/S+V)/4});}
let best=rows.reduce((a,b)=>BigInt(a.numerator)*BigInt(b.denominator)<BigInt(b.numerator)*BigInt(a.denominator)?a:b);return{N,V,w,S,iters,rows,bound:best.bound,n:String(BigInt(best.numerator)+BigInt(V*S)*BigInt(best.denominator)),d:String(BigInt(4*S)*BigInt(best.denominator))}
}
const w14=[1,4,8,13,17,20,21,20,17,13,8,4,1],w16=[1,4,9,15,21,26,29,30,29,26,21,15,9,4,1];let out=[];for(let v of [1,2,4])out.push(chain(14,v,w14,1200,1e12));out.push(chain(14,4,w14,1200,1e30),chain(14,4,w14,1500,1e30),chain(16,4,w16,1800,1e30));for(let [i,l] of [[0,-507143],[1,-395008],[5,-239068]])if(BigInt(out[i].n)*1000000n<BigInt(l)*BigInt(out[i].d))throw Error("target");console.log(JSON.stringify(out,null,2));