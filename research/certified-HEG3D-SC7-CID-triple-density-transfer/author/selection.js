function select(base,cand,mat,q,rs,limit){
let L=Math.cbrt(4*Math.PI*7/3)*rs,va=1/(Math.PI*L),ta=2*Math.PI**2/L**2,kn=base.k.map(a=>a.reduce((s,v)=>s+v*v,0)),Q=(a,b)=>base.k[a].reduce((s,v,i)=>s+(v-base.k[b][i])**2,0),selected=[];
let old=base.orbits.flatMap((o,i)=>o.map(d=>({...d,z:q[i]*d.sg,b:d.a.reduce((s,i)=>s|(1n<<BigInt(i)),0n)})));
for(let o of cand.orbits){let a=o[0],rank=a.a.filter(i=>i>=7).length;if(rank!==3)continue;let b=a.a.reduce((s,i)=>s|(1n<<BigInt(i)),0n),r=0;
for(let d of old){let X=b^d.b,c=0;for(let v=X;v&&c<5;v&=v-1n)c++;if(c!==4)continue;let rem=d.a.filter(i=>!(b&(1n<<BigInt(i)))),add=a.a.filter(i=>!(d.b&(1n<<BigInt(i)))),[i,j]=rem,[u,v]=add,p=Q(u,i),s=Q(u,j);if(p===s)continue;let t=d.a.slice(),sg=1;for(let z of [i,j]){let q=t.indexOf(z);sg*=q%2?-1:1;t.splice(q,1);}for(let z of [v,u]){let q=t.filter(i=>i<z).length;sg*=q%2?-1:1;t.splice(q,0,z);}r+=d.z*sg*(1/p-1/s);}
let delta=a.a.reduce((s,i)=>s+kn[i],0)-6;selected.push({o,score:o.length*(r*va)**2/(delta*ta),rep:a.a});
}
selected.sort((a,b)=>b.score-a.score||String(a.rep).localeCompare(String(b.rep)));return selected.slice(0,limit);
}