function trial(n,edges,it=250,den=1000000000){
 let mask=(1<<n)-1,pop=x=>{let c=0;while(x){x&=x-1;c++}return c},b=Array.from({length:1<<n},(_,i)=>i).filter(i=>pop(i)===n/2),ix=new Map(b.map((x,i)=>[x,i])),d=b.length,diag=new Float64Array(d),adj=b.map((x,i)=>{let a=[];for(let [j,k,w] of edges){let opp=((x>>j^x>>k)&1);diag[i]+=opp?-w:w;if(opp)a.push([ix.get(x^(1<<j)^(1<<k)),-2*Math.abs(w)])}return a});
 let v=new Float64Array(d).fill(1),shift=edges.reduce((s,a)=>s+Math.abs(a[2]),0)+1;
 for(let k=0;k<it;k++){let w=v.map((x,i)=>(shift-diag[i])*x+adj[i].reduce((s,[j,a])=>s-a*v[j],0)),m=w.reduce((s,x)=>Math.max(s,x),0);v=w.map(x=>x/m)}
 let q=v.map(x=>Math.max(1,Math.round(den*x))),num=0n,norm=0n,mn=null,md=null;
 for(let i=0;i<d;i++){let x=BigInt(q[i]),h=BigInt(diag[i])*x+adj[i].reduce((s,[j,a])=>s+BigInt(a)*BigInt(q[j]),0n);num+=x*h;norm+=x*x;if(mn===null||h*md<mn*x){mn=h;md=x}}
 return {q:[...q],dim:d, num:String(num),norm:String(norm),mn:String(mn),md:String(md),E:Number(num)/Number(norm)/4,L:Number(mn)/Number(md)/4}}
