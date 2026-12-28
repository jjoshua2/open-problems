function census(rows){
if(rows.length!==61||new Set(rows.map(r=>r.id)).size!==61)throw Error("cohort");
const m={},g={};
for(const r of rows){const n=r.N,l=Math.sqrt(n),b=r.boundary;if(!Number.isInteger(l)||l%2||r.p!==n/2||r.U===0||!["P","PA","O"].includes(b)||r.sha!==r.live||r.params.Nf!==r.p||r.params.U!==r.U||r.id!==`Hubbard/square_${n}_${b}_${r.p}_${r.U}`)throw Error(r.id);
const key=l+b;if(!g[key]){const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const x=i%l,y=Math.floor(i/l),u=j%l,v=Math.floor(j/l),dx=Math.abs(x-u),dy=Math.abs(y-v);if((dy===0&&(dx===1||(b!=="O"&&dx===l-1)))||(dx===0&&(dy===1||(b!=="O"&&dy===l-1)))){if((x+y+u+v)%2!==1)throw Error("not bipartite");edges.push([i,j,b==="PA"&&dy===l-1?-1:1]);}}const seen=new Set([0]);for(let t=0;t<n;t++)for(const [i,j] of edges){if(seen.has(i))seen.add(j);if(seen.has(j))seen.add(i);}if(seen.size!==n||edges.length!==(b==="O"?2*l*(l-1):2*n)||edges.filter(e=>e[2]<0).length!==(b==="PA"?l:0))throw Error("geometry");g[key]={L:l,boundary:b,edges:edges.length,negative:edges.filter(e=>e[2]<0).length,connected:seen.size}}
m[n]??={N:n,L:l,bits:n/2,count:0,P:0,PA:0,O:0,attractive:0};m[n].count++;m[n][b]++;m[n].attractive+=+(r.U<0);}
for(const r of Object.values(m)){const p=1n<<BigInt(r.bits);r.pair=((4n*p+4n)/5n).toString();r.triple=((17n*p+19n)/20n).toString();if(BigInt(r.triple)*20n<17n*p||(BigInt(r.triple)-1n)*20n>=17n*p)throw Error("ceil");}
const control=[364,19162,85946,101316].map((p,i)=>({U:2+2*i,priorPair:p,priorTriple:[401,47140,97228,108755][i],pairGainFloor:(BigInt(m[64].pair)/BigInt(p)).toString(),tripleGainFloor:(BigInt(m[64].triple)/BigInt([401,47140,97228,108755][i])).toString()}));
return {table:m,geometries:g,control};
}
if(typeof module!=="undefined")module.exports=census;