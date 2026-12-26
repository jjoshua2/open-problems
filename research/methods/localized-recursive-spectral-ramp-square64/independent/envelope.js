function altEnv(){
 function boundary(n){if(n===0)return 0;let c=16;for(let p=2;p<=16;p++)if(Math.floor(p*p/4)>=n)c=Math.min(c,2*p);return c}
 let all=[],simple=[],degree=[],strong=[];
 // include independent q slack and negative occupancy slack, solve 3×3 by cross products
 function vertices(C,mode){
  let E=128-2*C,B=0;if(C>0){B=1e6;for(let n=1;n<=Math.min(32,2*C);n++)if(4*n-2*C>=boundary(n))B=Math.min(B,4*n-2*C)}
  let cols=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++){let j=3-a-b;if(C+j<0||C+j>56)continue;cols.push({v:[1,12/(4-a)+12/(4-b),Number(a>0)+Number(b>0)],j})}
  cols.push({v:[0,1,0],j:null});
  // if degree-only: k equality to an arbitrary zero lower, with negative slack
  cols.push({v:[0,0,-1],j:null});let rhs=[E,768,mode?2*B:0],res=new Map();
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  for(let i=0;i<cols.length;i++)for(let j=i+1;j<cols.length;j++)for(let k=j+1;k<cols.length;k++){
   let a=cols[i].v,b=cols[j].v,c=cols[k].v,den=dot(a,cross(b,c));if(!den)continue;let q=[dot(rhs,cross(b,c)),dot(rhs,cross(c,a)),dot(rhs,cross(a,b))];if(den<0){den=-den;q=q.map(x=>-x)}if(q.some(x=>x<0))continue;
   for(let h=0;h<3;h++)if(q[0]*a[h]+q[1]*b[h]+q[2]*c[h]!==den*rhs[h])throw Error("linear solve");
   let w=Array(7).fill(0);[i,j,k].forEach((u,t)=>{if(cols[u].j!==null)w[cols[u].j+3]+=q[t]});
   let gcd=(x,y)=>y?gcd(y,x%y):x;let g=w.reduce(gcd,den);if(g>1){den/=g;w=w.map(x=>x/g)}
   let key=w.join(",")+":"+den;res.set(key,{w,den});
  }
  return {C,E,B,cols,v:[...res.values()]};
 }
 for(let C=0;C<=56;C++)all.push([vertices(C,0),vertices(C,1)]);
 const floor=(a,b)=>{let t=Math.floor(a/b);if(t*b>a||(t+1)*b<=a)throw Error("floor");return t};
 for(let b=0;b<=56;b++){simple[b]=[];degree[b]=[];strong[b]=[];for(let a=0;a<b;a++){let S=0,P=0,Q=0;const f=x=>Math.max(0,Math.min(b-a,x-a));for(let [d,e] of all){let C=d.C,w=Array.from({length:7},(_,i)=>(f(C+i-3)-f(C))**2),max=Math.max(...d.cols.filter(x=>x.j!==null).map(x=>w[x.j+3]));S=Math.max(S,d.E*max);for(let {w:m,den} of d.v)P=Math.max(P,floor(m.reduce((s,x,i)=>s+x*w[i],0),den));for(let {w:m,den} of e.v)Q=Math.max(Q,floor(m.reduce((s,x,i)=>s+x*w[i],0),den))}
 simple[b][a]=S;degree[b][a]=P;strong[b][a]=Q;}}
 return {simple,degreeOnly:degree,strong,boundary:all.map(x=>({C:x[1].C,E:x[1].E,B:x[1].B})),count:all.map(x=>x.map(y=>y.v.length))}
}