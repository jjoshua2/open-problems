function optimize(M,rs){
let D=M.W.length,L=Math.cbrt(4*Math.PI*19/3)*rs,ta=2*Math.PI**2/L**2,va=1/(Math.PI*L);
let H=M.M.map((row,i)=>row.map((v,j)=>(Object.entries(v).reduce((s,[m,x])=>s+x/Number(m),0)*va+(i===j?ta*M.T[i]:0))/Math.sqrt(M.W[i]*M.W[j])));
let shift=Math.max(...H.map((row,i)=>row[i]+row.reduce((s,x,j)=>s+(j===i?0:Math.abs(x)),0)))+1;
let a=Array(D).fill(0);a[0]=1;for(let t=0;t<1800;t++){let b=H.map((r,i)=>shift*a[i]-r.reduce((s,x,j)=>s+x*a[j],0)),n=Math.hypot(...b);a=b.map(x=>x/n);}
let E=H.reduce((s,r,i)=>s+a[i]*r.reduce((z,x,j)=>z+x*a[j],0),0),q=a.map((x,i)=>Math.round(x/Math.sqrt(M.W[i])*1e10));return {q,E:E/19-2.8372974795/(2*L),res:Math.hypot(...H.map((r,i)=>r.reduce((s,x,j)=>s+x*a[j],0)-E*a[i]))};
}