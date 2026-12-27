
function electron(L,nup,ndn){
 let masks=Array.from({length:1<<L},(_,i)=>i),pc=masks.map(x=>x.toString(2).replace(/0/g,"").length),up=masks.filter(x=>pc[x]===nup),dn=masks.filter(x=>pc[x]===ndn),N=up.length*dn.length,ixU=new Map(up.map((x,i)=>[x,i])),ixD=new Map(dn.map((x,i)=>[x,i])),adj=[],D=[];
 for(let a of up)for(let b of dn){let r=[];for(let j=0;j<L-1;j++){let m=3<<j;if(pc[a&m]===1)r.push(ixU.get(a^m)*dn.length+ixD.get(b));if(pc[b&m]===1)r.push(ixU.get(a)*dn.length+ixD.get(b^m))}adj.push(r);D.push(pc[a&b])}
 return {L,N,up,dn,adj,D}
}
function eig(b,U,iterations=250){
 let {N,adj,D}=b,x=new Float64Array(N).fill(1/Math.sqrt(N)),y=new Float64Array(N),shift=20+Math.max(0,U)*Math.max(...D),E=0;
 for(let t=0;t<iterations;t++){let norm=0;for(let i=0;i<N;i++){let z=(shift-U*D[i])*x[i];for(let j of adj[i])z+=x[j];y[i]=z;norm+=z*z}norm=Math.sqrt(norm);for(let i=0;i<N;i++)x[i]=y[i]/norm;E=shift-norm}
 let lo=Infinity,hi=-Infinity,ray=0;for(let i=0;i<N;i++){let z=U*D[i]*x[i];for(let j of adj[i])z-=x[j];ray+=x[i]*z;lo=Math.min(lo,z/x[i]);hi=Math.max(hi,z/x[i])}return {E,ray,lo,hi,x}
}