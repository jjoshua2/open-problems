function toy(){
 const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v),dot=(a,b)=>[...a].reduce((s,[m,v])=>s+v*(b.get(m)||0n),0n);
 function seed(n){let q=new Map([[0,1n]]);for(let i=0;i<n;i++){let x=new Map();for(let [m,v] of q){x.set(m|(1<<(2*i)),v);x.set(m|(2<<(2*i)),-v)}q=x}return q}
 function K(q,u,v){let r=new Map();for(let [m,a] of q){let x=(m>>u&1)===(m>>v&1);add(r,m,x?a:-a);if(!x)add(r,m^(1<<u)^(1<<v),2n*a)}return r}
 function ket(n,edges){let q=seed(n);for(let e of edges)q=K(q,2*e,2*((e+1)%n));return q}
 let a=ket(3,[0]),b=ket(3,[1]),h=dot(a,K(b,4,0));let A=ket(6,[0,2,4]),B=ket(6,[1,3,5]),g=dot(A,B);if(h===0n||g===0n)throw Error("false guard controls");
 return {triangleClosingHamiltonian:String(h),triangleNormProduct:String(dot(seed(3),seed(3))),evenAlternatingGram:String(g),evenNormProduct:String(dot(seed(6),seed(6)))};
}