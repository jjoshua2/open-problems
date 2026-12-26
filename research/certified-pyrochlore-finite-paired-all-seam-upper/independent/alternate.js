function alternate(W,sel,expected){
const assert=(x,s)=>{if(!x)throw Error(s)},pop=x=>{let n=0;while(x){x&=x-1;n++}return n},gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},R=(a,b=1n)=>{let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},add=([a,b],[c,d])=>R(a*d+b*c,b*d),sub=(a,[c,d])=>add(a,[-c,d]),cmp=([a,b],[c,d])=>a*d-b*c,str=x=>x.map(String).join('/'),ceil=([a,b])=>String(a<0n?a*10n**12n/b:(a*10n**12n+b-1n)/b)+'/1000000000000';
function geometry(L){
 const b=[[0,0,0],[1,1,0],[0,1,1],[1,0,1]],id=(x,y,z,s)=>(((z%L+L)%L*2+(y%2+2)%2)*2+(x%2+2)%2)*4+s;
 let offsets=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){
 let dx=2*(x+z)+b[j][0]-b[i][0],dy=2*(x+y)+b[j][1]-b[i][1],dz=2*(y+z)+b[j][2]-b[i][2];if(dx*dx+dy*dy+dz*dz===2)offsets.push([i,j,x,y,z])}
 assert(offsets.length===24,'offsets');
 let E=new Map;for(let z=0;z<L;z++)for(let y=0;y<2;y++)for(let x=0;x<2;x++)for(let [a,b,dx,dy,dz] of offsets){let i=id(x,y,z,a),j=id(x+dx,y+dy,z+dz,b);assert(i!==j,'self');let k=[Math.min(i,j),Math.max(i,j)].join(',');E.set(k,(E.get(k)||0)+1)}
 assert(E.size===48*L&&[...E.values()].every(x=>x===2),'bonds');return [...E.keys()].map(x=>x.split(',').map(Number))
}
function local(t,ed){
 let q=t.q.map(x=>{assert(Number.isSafeInteger(x),'integer');return BigInt(x)}),idx=new Int32Array(1<<t.n).fill(-1),states=t.states;assert(states.length===q.length&&states.every((s,i)=>pop(s)===t.n/2&&(i===0||states[i-1]<s)),'rank');
 let bin=1n;for(let i=1;i<=t.n/2;i++)bin=bin*BigInt(t.n-i+1)/BigInt(i);assert(bin===BigInt(states.length),'sector complete');
 states.forEach((s,i)=>idx[s]=i);let norm=q.reduce((s,a)=>s+a*a,0n),raw=0n,parity=(t.n/2)%2?-1n:1n;
 for(let i=0;i<states.length;i++){let m=states[i],v=q[i];assert(q[idx[((1<<t.n)-1)^m]]===v*parity,'complement');for(let [a,b]of ed){let d=((m>>a)^(m>>b))&1;raw+=d?-v*v:v*v;if(d){let j=idx[m^(1<<a)^(1<<b)];if(i<j)raw+=4n*v*q[j]}}}
 assert(norm===BigInt(t.norm)&&raw===BigInt(t.rawH),'tile exact');
 let cache=new Map;function ex(x,z){let y=pop(x&z);if(y%2)return 0n;let key=x+','+z;if(cache.has(key))return cache.get(key);let s=0n;for(let i=0;i<states.length;i++){let m=states[i],j=idx[m^x];if(j>=0)s+=(pop(m&z)%2?-1n:1n)*q[i]*q[j]}if(y%4===2)s=-s;cache.set(key,s);return s}
 return{norm,raw,ex}
}
// Hermitian Pauli representation P(x,z)=i^|x&z| X^x Z^z, additional phase i^p from product.
const mul=(a,b)=>{let x=a[0]^b[0],z=a[1]^b[1],phase=(a[2]+b[2]+pop(a[0]&a[1])+pop(b[0]&b[1])+2*pop(a[1]&b[0])-pop(x&z)+100)%4;return[x,z,phase]},words=(a,b)=>{let x=(1<<a)|(1<<b);return[[x,0,0],[x,x,0],[0,x,0]]},id=[0,0,0];
let out=[];
for(let c of W.cases){let N=c.N,E=geometry(N/16),tiles=c.tiles,loc=new Map,old=expected.find(x=>x.N===N);
 tiles.forEach((t,i)=>t.sites.forEach((s,j)=>{assert(!loc.has(s),'tile overlap');loc.set(s,[i,j])}));assert(loc.size===N,'tile cover');
 let intra=tiles.map(()=>[]),links=new Map;
 for(let [u,v] of E){let [a,i]=loc.get(u),[b,j]=loc.get(v);if(a===b)intra[a].push([i,j]);else{if(a>b){[a,b]=[b,a];[u,v]=[v,u];[i,j]=[j,i]}let k=a+','+b;if(!links.has(k))links.set(k,[]);links.get(k).push({u,v,i,j})}}
 assert(links.size===old.records.length,'pairs');
 const key=([a,b])=>[Math.min(a,b),Math.max(a,b)].join(',');for(let i=0;i<tiles.length;i++)assert(intra[i].map(key).sort().join(';')===tiles[i].edges.map(key).sort().join(';'),'intra');
 let L=tiles.map((t,i)=>local(t,intra[i])),baseline=L.reduce((s,a)=>add(s,R(a.raw,a.norm)),R(0n)),records=[],counts={one:[0,0],two:[0,0],all:[0,0]};
 for(let [key,seams] of links){let [a,b]=key.split(',').map(Number);seams.sort((x,y)=>x.u-y.u||x.v-y.v);let rec=old.records.find(r=>r.a===a&&r.b===b);assert(JSON.stringify(seams)===JSON.stringify(rec.seams),'seams');
 let o=tiles[a].n,mask=(1<<o)-1,H=[...intra[a].flatMap(x=>words(...x)),...intra[b].flatMap(([i,j])=>words(i+o,j+o)),...seams.flatMap(({i,j})=>words(i,j+o))];
 const exCache=new Map;function ex(w){if(w[2]%2)return 0n;let k=w.join(',');if(exCache.has(k))return exCache.get(k);let val=L[a].ex(w[0]&mask,w[1]&mask)*L[b].ex(w[0]>>>o,w[1]>>>o)*(w[2]===2?-1n:1n);exCache.set(k,val);return val}
 let n0=L[a].norm*L[b].norm,e0=H.reduce((s,w)=>s+ex(w),0n),p0=add(R(L[a].raw,L[a].norm),R(L[b].raw,L[b].norm));assert(str(R(e0,n0))===str(p0),'base');let choices={};
 for(let m of sel.modes){let K=seams.slice(0,m==='one'?1:m==='two'?2:seams.length).flatMap(({i,j})=>words(i,j+o)),nk=0n,ek=0n,e2=0n;
 for(let u of K){for(let v of K)nk+=ex(mul(u,v));for(let h of H){ek+=ex(mul(u,h))+ex(mul(h,u));for(let v of K)e2+=ex(mul(u,mul(h,v)))}}
 let pn=[n0,0n,nk],pe=[e0,ek,e2];assert(pn.map(String).join()===rec.choices[m].polyNorm.join()&&pe.map(String).join()===rec.choices[m].polyEnergy.join(),'polynomial');
 let values=[];for(let dd of sel.den){let d=BigInt(dd),n=d*d*n0+nk,e=d*d*e0-d*ek+e2,g=sub(p0,R(e,n)),orig=rec.choices[m].values.find(v=>v.den===dd);assert(n>0n&&String(n)===orig.norm&&String(e)===orig.energyNum&&g.map(String).join()===orig.gain.join(),'trial');counts[m][cmp(g,R(0n))>0n?0:1]++;values.push({den:dd,g})}choices[m]=values.reduce((x,y)=>cmp(x.g,y.g)>=0n?x:y);
 }records.push({a,b,choices})}
 function match(mode){let memo=new Map;function dp(rem){if(!rem.length)return R(0n);let k=rem.join(',');if(memo.has(k))return memo.get(k);let a=rem.at(-1),rest=rem.slice(0,-1),best=dp(rest);for(let r of records){if(r.b!==a||!rest.includes(r.a))continue;let g=mode==='any'?Object.values(r.choices).map(x=>x.g).reduce((x,y)=>cmp(x,y)>=0n?x:y):r.choices[mode].g;let v=add(g,dp(rest.filter(x=>x!==r.a)));if(cmp(v,best)>0n)best=v}memo.set(k,best);return best}
 let v=dp(tiles.map((_,i)=>i)),res=old.modes.find(x=>x.mode===mode),raw=sub(baseline,v),site=R(raw[0],raw[1]*BigInt(4*N));assert(v.map(String).join()===res.gain.join()&&str(site)===res.site&&ceil(site)===res.siteUpper&&ceil(raw)===res.rawTotal,'matching');
 let used=new Set,check=R(0n),inner=intra.reduce((s,x)=>s+x.length,0);for(let p of res.pairs){assert(!used.has(p.a)&&!used.has(p.b),'matching disjoint');used.add(p.a);used.add(p.b);let rr=records.find(x=>x.a===p.a&&x.b===p.b);assert(rr&&rr.choices[p.mode].den===p.den,'chosen rule');check=add(check,rr.choices[p.mode].g);inner+=links.get(p.a+','+p.b).length}
 assert(cmp(check,v)===0n&&inner===res.inside&&E.length-inner===res.outside,'matching full cover');
 return {mode,gain:v.map(String),site:str(site),upper:ceil(site),raw:ceil(raw),inner,outer:E.length-inner,selected:res.pairs.map(p=>[p.a,p.b,p.mode,p.den])}
 }
 out.push({N,edges:E.length,pairs:records.length,counts,modes:[...sel.modes,'any'].map(match)})
}
return out
}