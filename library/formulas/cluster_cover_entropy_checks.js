const result=(()=>{
// Exact independent held-out checks of fixed-sector matching coefficient formula.
// No floating point; every local exponential is scaled by four (r=2).
const pc=n=>{let s=0;while(n){s+=n&1;n>>=1;}return s;};
function hop(mask,i,j){if(!(mask>>j&1)||(mask>>i&1))return null;let sign=(-1n)**BigInt(pc(mask&((1<<j)-1)));let v=mask^(1<<j);sign*=(-1n)**BigInt(pc(v&((1<<i)-1)));return [v|(1<<i),sign];}
function apply(m,e,w=1n){let out=new Map(),[i,j]=e;let put=(k,v)=>out.set(k,(out.get(k)||0n)+v);for(let [s,v] of m){let x=(s>>i)&1,y=(s>>j)&1;put(s,v*(x&&y?4n*w:x!==y?5n:4n));let h=hop(s,i,j)||hop(s,j,i);if(h)put(h[0],3n*v*h[1]);}return out;}
function trace(N,edges,sector,w=1n,multi=false){let m=multi?2*N:N,num=0n,actions=multi?edges.concat(edges.map(([i,j])=>[i+N,j+N])):edges;
 for(let s=0;s<1<<m;s++){if(multi?(pc(s&((1<<N)-1))!==sector[0]||pc(s>>N)!==sector[1]):pc(s)!==sector)continue;let v=new Map([[s,1n]]);for(let e of actions)v=apply(v,e,w);num+=v.get(s)||0n;}
 return [num,4n**BigInt(actions.length)];}
function poly(N,m,k,w=1n,dropMonomers=false){let a=[1n];let multiply=(q)=>{let b=Array(a.length+q.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<q.length;j++)b[i+j]+=a[i]*q[j];a=b;};for(let i=0;i<m;i++)multiply([2n,5n,2n*w]);if(!dropMonomers)for(let i=0;i<N-2*m;i++)multiply([1n,1n]);return [a[k]||0n,2n**BigInt(m)];}
const equal=([a,b],[c,d])=>a*d===b*c; const show=([a,b])=>a.toString()+"/"+b.toString();
const C5=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[(i+2)%5,(i+3)%5]]);
const H7=[[[0,1],[2,3],[4,5]],[[1,2],[3,4],[5,6]]];
let checks=0,controls=0;
for(const [N,cover] of [[5,C5],[7,H7]]){let loads=new Map;for(let e of cover.flat()){let k=e.slice().sort((a,b)=>a-b).join(",");loads.set(k,(loads.get(k)||0)+1)}
 if(new Set(loads.values()).size!==1)throw Error("nonuniform valid cover");
 for(const edges of cover)for(let k=0;k<=N;k++){if(!equal(trace(N,edges,k,3n),poly(N,edges.length,k,3n)))throw Error("spinless mismatch");checks++;}
 if(equal(trace(N,cover[0],1,3n),poly(N,cover[0].length,1,3n,true)))throw Error("missing monomer undetected");controls++;
}
for(const edges of C5)for(let u=0;u<=5;u++)for(let d=0;d<=5;d++){let [a,b]=poly(5,edges.length,u),[c,e]=poly(5,edges.length,d);if(!equal(trace(5,edges,[u,d],1n,true),[a*c,b*e]))throw Error("two species mismatch");checks++;}
let c=trace(5,C5[0],2,3n),d=trace(5,C5[0],[2,1],1n,true);
if(!equal(c,[69n,4n])||!equal(d,[159n,2n]))throw Error("independent target mismatch");
let bad=C5.slice(1).flat().reduce((m,e)=>{let k=e.slice().sort((a,b)=>a-b).join(",");m[k]=(m[k]||0)+1;return m},{});
if(new Set(Object.values(bad)).size===1)throw Error("missing cover undetected");controls++;
return {checks,negative_controls:controls,odd_cycle_spinless_Z:show(c),odd_cycle_two_species_Z:show(d),C5_load:"2/5",P7_load:"1/2"};

})();
console.log(JSON.stringify(result));
