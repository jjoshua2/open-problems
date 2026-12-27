
function shellCensus(specs){
 const modes=Array.from({length:5},()=>[]);for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){let k=x*x+y*y+z*z;if(k<=4)modes[k].push([x,y,z])}
 function choose(a,n){let out=[],r=(i,x)=>{if(x.length===n){out.push(x);return}for(let j=i;j<=a.length-(n-x.length);j++)r(j+1,x.concat([a[j]]))};r(0,[]);return out}
 function shell(N,max){let out=new Map,patterns=[];function rec(k,c,n,E){if(k===5){if(n===N&&E<=max){patterns.push({c,E});let rows=[[]];for(let i=0;i<5;i++){let opts=choose(modes[i],c[i]),next=[];for(let a of rows)for(let b of opts)next.push(a.concat(b));rows=next}if(!out.has(E))out.set(E,[]);out.get(E).push(...rows.map(v=>({v,P:[0,1,2].map(i=>v.reduce((s,p)=>s+p[i],0)),hi:v.some(p=>Math.max(...p.map(Math.abs))>1)})))}return}for(let m=0;m<=Math.min(modes[k].length,N-n);m++)if(E+k*m<=max)rec(k+1,c.concat(m),n+m,E+k*m)}rec(0,[],0,0);return{out,patterns}}
 let u=shell(11,16),d=shell(3,4),out={},parents={},type=p=>p.map(Math.abs).sort((a,b)=>b-a).join(","),want=new Set(specs.map(a=>a.K+":"+a.sh));for(let K=16;K<=18;K++){let map=new Map,count=0;for(let [k,U]of u.out){let D=d.out.get(K-k);if(!D)continue;for(let a of U)for(let b of D){let P=a.P.map((x,i)=>x+b.P[i]),ky=P.join(","),r=map.get(ky)||[0,0];r[0]++;r[1]+=a.hi||b.hi?1:0;map.set(ky,r);count++;if(want.has(K+":"+ky)){let id=K+":"+ky;(parents[id]??=[]).push([a.v,b.v])}}}
 let types={};for(let [p,v]of map){let t=type(p.split(",").map(Number)),a=types[t]??[0,v[0],v[1]];if(a[1]!==v[0]||a[2]!==v[1])throw Error("orbit dims");a[0]++;types[t]=a}
 // all literal 48 signed coordinate permutations, check every representative orbit multiplicity.
 let perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],maps=0;for(let[t,a]of Object.entries(types)){let p=t.split(",").map(Number),seen=new Set;for(let r of perm)for(let m=0;m<8;m++){let y=r.map((j,i)=>p[j]*(m>>i&1?-1:1)).join(",");let b=map.get(y);if(!b||b[0]!==a[1]||b[1]!==a[2])throw Error("signed orbit");seen.add(y);maps++}if(seen.size!==a[0])throw Error("orbit size")}
 out[K]={count,sectors:map.size,types,maps}
 }return{shells:{up:[...u.out].map(([k,v])=>[k,v.length]).sort((a,b)=>a[0]-b[0]),dn:[...d.out].map(([k,v])=>[k,v.length]).sort((a,b)=>a[0]-b[0])},patterns:{up:u.patterns,dn:d.patterns},out,parents}
}
