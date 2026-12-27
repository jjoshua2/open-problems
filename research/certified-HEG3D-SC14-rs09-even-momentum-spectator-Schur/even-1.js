const norm=v=>v.reduce((s,x)=>s+x*x,0),add=(a,b)=>a.map((x,i)=>x+b[i]),key=v=>v.join(","),zero=[0,0,0];let hf=[],n2=[],n3=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++){let p=[x,y,z],n=norm(p);if(n<=1)hf.push(p);else if(n===2)n2.push(p);else n3.push(p)}const axes=hf.filter(x=>norm(x)===1),k7=[],k8=[],mom=o=>o.reduce(add,zero);function make(holes,parts){let h=new Set(holes.map(key));return hf.filter(v=>!h.has(key(v))).concat(parts)}
for(let p of axes)for(let q of n2)k7.push(make([p],[q]));
for(let p of axes)for(let q of n3)k8.push(make([p],[q]));
for(let q of n2)k8.push(make([zero],[q]));
for(let i=0;i<axes.length;i++)for(let j=i+1;j<axes.length;j++)for(let u=0;u<n2.length;u++)for(let v=u+1;v<n2.length;v++)k8.push(make([axes[i],axes[j]],[n2[u],n2[v]]));
let sectors=new Map;function push(a,b){let k=key(add(mom(a),mom(b))),t=sectors.get(k)||[];t.push([a,b]);sectors.set(k,t)}
for(let a of k8){push(a,hf);push(hf,a)}for(let a of k7)for(let b of k7)push(a,b);
const reps=[...sectors.keys()].filter(sh=>sh===sh.split(",").map(Number).map(Math.abs).sort((a,b)=>b-a).join(","));
const detkey=o=>o.map(v=>v.map(key).sort().join(";")).join("|"),sets=new Map([...sectors].map(([k,v])=>[k,new Set(v.map(detkey))])),perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];let maps=0;for(let perm of perms)for(let e=0;e<8;e++){const f=v=>perm.map((i,k)=>((e>>k)&1?-1:1)*v[i]);for(let [k,ds] of sectors){let target=sets.get(key(f(k.split(",").map(Number))));for(let o of ds){if(!target.has(detkey(o.map(s=>s.map(f)))))throw Error("cubic orbit mismatch");maps++}}}
if(maps!==349632||sectors.size!==201||[...sets.values()].reduce((a,b)=>a+b.size,0)!==7284)throw Error("census");