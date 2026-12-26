function independent(N,open){
const H=N/2,mask=(1<<N)-1,pop=v=>{let c=0;while(v){v&=v-1;c++}return c},one=[];for(let v=0;v<=mask;v++)if(pop(v)===H)one.push(v);
const windows=[];for(let s=0;s<(open?H+1:N);s++){let b=0;for(let j=0;j<H;j++)b|=1<<((s+j)%N);windows.push(b);}
const moves=new Map;for(let v of one){let L=[];for(let i=0;i<(open?N-1:N);i++){let j=(i+1)%N;if(((v>>i)^(v>>j))&1){let w=v^(1<<i)^(1<<j),lo=Math.min(i,j),hi=Math.max(i,j),sign=(i===N-1?1:-1)*((-1)**pop(v&(((1<<hi)-1)^((1<<(lo+1))-1))));L.push([w,sign]);}}for(let [w] of L)if(pop(w)!==H)throw Error("rank");moves.set(v,L);}
for(let [v,L] of moves)for(let [w,s] of L)if(!moves.get(w).some(([z,t])=>z===v&&s===t))throw Error("sign reverse");
const all=new Map,def=new Map;for(let a of one)def.set(a,windows.map(w=>H-pop(a&w)));
for(let a of one)for(let b of one){let r=def.get(a).map((x,j)=>x+def.get(b)[j]);all.set(a+(b<<N),{r:Math.min(...r),def:r,D:pop(a&b)});}
let rows=[],trans=0,P0diag=[],P0target=new Set;
for(let k=0;3*(k+1)<N;k++)rows.push({k,pcount:0,mp:0,mq:0,mw:0});
for(let [s,x] of all){let a=s&mask,b=s>>N,L=[...moves.get(a).map(([w,t])=>[w+(b<<N),t]),...moves.get(b).map(([w,t])=>[a+(w<<N),t])];trans+=L.length;if(new Set(L.map(x=>x[0])).size!==L.length||L.length>4*x.r+4||H-x.D<x.r%2)throw Error("class");if(x.r===0){P0diag.push(L.length);for(let [u] of L){if(all.get(u).r===0||P0target.has(u))throw Error("p0");P0target.add(u)}}for(let z of rows){let k=z.k,p=x.r<=k,c=L.filter(([u])=>(all.get(u).r<=k)!==p).length;if(p){z.pcount++;z.mp=Math.max(z.mp,c);if(c>4)throw Error("out")}else{z.mq=Math.max(z.mq,c);if(c>2*(k+2))throw Error("in");if(x.r===k+1){let w=x.def.flatMap((d,i)=>d===k+1?[i]:[]);if(w.length>k+2)throw Error("arc");z.mw=Math.max(z.mw,w.length);for(let j of w)if(L.filter(([u])=>all.get(u).def[j]===k).length>2)throw Error("max");}}}}
return {N,open,dim:all.size,trans,W:windows.length,P0diag:P0diag.sort((a,b)=>a-b),rows};
}
return [4,6,8,10].flatMap(N=>[true,false].map(o=>independent(N,o)));