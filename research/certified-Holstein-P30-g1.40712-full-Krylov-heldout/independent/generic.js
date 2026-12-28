function buildGeneric(base){
const K=800000000000n,G=140712472795n,D=2n*K*K,L=30,shift=D*4239n/1000n,K2=K*K,enc=a=>a.slice().sort((x,y)=>x-y).reduce((k,x)=>k*32+x+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]),z=p=>p.map((x,i)=>BigInt(x-(i===0?16:0))),add=(m,k,c)=>{if(c)m.set(k,(m.get(k)||0n)+c)};
function action(state){let out=new Map;function term(p,k,c){if(!c)return;let key=p.join(",");if(!out.has(key))out.set(key,{p,poly:new Map});add(out.get(key).poly,k,c)}
for(let a of state){let p=a.p,h=z(p),E=G*G*BigInt(p.reduce((v,x)=>v+x*x,0)-32*p[0])+shift;for(let[k,c]of a.poly){let v=dec(k);term(p,k,(E+K2*BigInt(v.length))*c);for(let i=0;i<L;i++)if(h[i])term(p,enc(v.concat(i)),G*h[i]*c);for(let j=0;j<v.length;j++)if(h[v[j]])term(p,enc(v.filter((_,i)=>i!==j)),K2*G*h[v[j]]*c);for(let d of [-1,1])term(rot(p,d),enc(v.map(i=>(i-d+L)%L)),-D*c)}}
return [...out.values()].map(a=>({p:a.p,poly:new Map([...a.poly].filter(x=>x[1]))})).filter(a=>a.poly.size)}
let st=[base.p.map((p,i)=>({p:p.map(x=>2*x),poly:new Map([[0,BigInt(base.q[i])]])}))];for(let i=0;i<3;i++)st.push(action(st.at(-1)));return{st,K,G,D,enc,dec}
}
function overlaps(b,i,j){
let {st,K,G,D,enc,dec}=b,F=[1n,K*K,K**4n,K**6n],prep=a=>({p:a.p,terms:[...a.poly].map(([k,c])=>({v:dec(k),k,c}))}),A=st[i].map(prep),B=st[j].map(prep),m=new Map,add=(m,k,c)=>{if(c)m.set(k,(m.get(k)||0n)+c)},deg=Math.min(i,j),fac=new Map([[0,1n]]);
function factor(k){let f=fac.get(k);if(f!==undefined)return f;let v=dec(k),n=1n,r=1n;for(let h=0;h<v.length;h++){r=h&&v[h]===v[h-1]?r+1n:1n;n*=r}f=n*F[v.length];fac.set(k,f);return f}
function jet(a,mu){let out=new Map;for(let z of a.terms){let n=z.v.length;for(let mask=0;mask<1<<n;mask++){let c=z.c,key=0,order=0;for(let k=0;k<n;k++)if(mask>>k&1){key=key*32+z.v[k]+1;order++}else c*=mu[z.v[k]];if(order<=deg)add(out,key,c)}}return out}
let pairs=0;for(let x=0;x<A.length;x++)for(let y=0;y<(i===j?x+1:B.length);y++){let a=A[x],b=B[y],d=0,ma=[],mb=[];for(let k=0;k<30;k++){let v=b.p[k]-a.p[k];d+=v*v;let u=G*BigInt(v);ma.push(u);mb.push(-u)}let J=jet(a,ma),L=jet(b,mb),s=0n;for(let[k,c]of J){let u=L.get(k);if(u)s+=c*u*factor(k)}add(m,d,s*(i===j&&x!==y?2n:1n));pairs++}return {index:[i,j],pairs,group:[...m].sort((a,b)=>a[0]-b[0]).map(([k,v])=>[k,String(v)])}}
