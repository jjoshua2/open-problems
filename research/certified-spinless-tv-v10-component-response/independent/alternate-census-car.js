function audit(W,Summary,Phys){
const C=(x,m)=>{if(!x)throw Error(m)},pw=Array.from({length:36},(_,i)=>2**i),bit=(s,i)=>Math.floor(s/pw[i])%2,klein=2**18,pop=Array.from({length:klein},(_,i)=>i?0:0);for(let i=1;i<klein;i++)pop[i]=pop[i>>1]+(i&1);const parity=s=>(pop[s%klein]+pop[Math.floor(s/klein)])&1,ann=(s,i)=>bit(s,i)?[s-pw[i],parity(s%pw[i])?-1:1]:null,cre=(s,i)=>bit(s,i)?null:[s+pw[i],parity(s%pw[i])?-1:1],hop=(s,i,j)=>{let a=ann(s,i);if(!a)return null;let b=cre(a[0],j);return b?[b[0],-a[1]*b[1]]:null};
let masks=[];for(let m=0;m<64;m++){let ok=true;for(let i=0;i<6;i++)if((m>>i&1)&&(m>>((i+1)%6)&1))ok=false;if(ok)masks.push(m)}
// Build by columns, independent of author row search; exact independent set and count.
let states=[],cols=[];function rec(depth,count,s){if(count>13||count+3*(6-depth)<13)return;if(depth===6){if(count===13&&!(cols[0]&cols[5]))states.push(s);return}for(let m of masks){if(depth&&m&cols[depth-1])continue;cols[depth]=m;let add=0;for(let y=0;y<6;y++)if(m>>y&1)add+=pw[y*6+depth];rec(depth+1,count+pop[m],s+add)}}rec(0,0,0);C(states.length===21600&&new Set(states).size===21600,"P complete");
const adj=Array.from({length:36},()=>[]),bonds=[];for(let y=0;y<6;y++)for(let x=0;x<6;x++){let i=6*y+x;for(let j of [6*y+(x+1)%6,6*((y+1)%6)+x]){bonds.push([i,j]);adj[i].push(j);adj[j].push(i)}}C(bonds.length===72&&adj.every(x=>new Set(x).size===4),"graph");
function occupied(s){return bonds.reduce((a,[i,j])=>a+bit(s,i)*bit(s,j),0)}
function hops(s){let out=[];for(let[i,j]of bonds){if(bit(s,i)===bit(s,j))continue;let t=bit(s,i)?hop(s,i,j):hop(s,j,i);C(t,"CAR");out.push(t)}return out}
let idx=new Map(states.map((s,i)=>[s,i])),A=[],B=new Map,deg={},crossCount=0,maxout=0;for(let [i,s]of states.entries()){C(occupied(s)===0&&pop[s%klein]+pop[Math.floor(s/klein)]===13,"P state");let row=[],out=0;for(let [t,sg]of hops(s)){if(idx.has(t))row.push(idx.get(t));else{let v=B.get(t);if(!v){v=[];B.set(t,v)}v.push((i+1)*sg);crossCount++;out++}}A.push(row);maxout=Math.max(maxout,out);deg[row.length]=(deg[row.length]||0)+1}
let comp={},seen=new Uint8Array(A.length);for(let i=0;i<A.length;i++){if(seen[i])continue;let b=[i];seen[i]=1;for(let j=0;j<b.length;j++)for(let k of A[b[j]])if(!seen[k]){b.push(k);seen[k]=1}comp[b.length]=(comp[b.length]||0)+1}
C(JSON.stringify(comp)===JSON.stringify(Summary.sizeHist)&&JSON.stringify(deg)===JSON.stringify(Summary.degHist),"hist");
let v=Array(A.length).fill(1n),margins=[];for(let k=1;k<=64;k++){v=A.map((r,i)=>8n*v[i]+r.reduce((s,j)=>s+v[j],0n));if(k===32||k===64){let m=A.map((r,i)=>5n*v[i]-r.reduce((s,j)=>s+v[j],0n));margins.push({step:k,negative:m.filter(x=>x<0n).length,zero:m.filter(x=>x===0n).length,min:String(m.reduce((a,b)=>a<b?a:b))})}}C(JSON.stringify(margins)===JSON.stringify(Summary.row.fail),"row margins");
let maxdeg=0,unsigned=new Int32Array(A.length);for(let r of B.values()){maxdeg=Math.max(maxdeg,r.length);for(let s of r)unsigned[Math.abs(s)-1]+=r.length}
let umax=unsigned.reduce((a,b)=>Math.max(a,b)),smax=0,hist={};for(let [i,s]of states.entries()){let row=new Map;for(let[t,sg]of hops(s)){let r=B.get(t);if(!r)continue;for(let j of r){let k=Math.abs(j)-1;row.set(k,(row.get(k)||0)+sg*Math.sign(j))}}let g=[...row.values()].reduce((a,v)=>a+Math.abs(v),0);smax=Math.max(smax,g);hist[g]=(hist[g]||0)+1}
C(B.size===Summary.cross.Q&&crossCount===Summary.cross.edgeCount&&maxdeg===Summary.cross.maxdeg&&maxout===Summary.cross.maxout&&umax===108&&smax===108&&JSON.stringify(hist)===JSON.stringify(Summary.cross.gramHistogram),"cross Gram");
// Direct independent CAR exact Hamiltonian contractions on fixed integer witness
let p=new Map(W.p.map(([s,a])=>[Number(s),BigInt(a)])),q=new Map(W.q.map(([s,a])=>[Number(s),BigInt(a)]));
C(p.size===128&&q.size===5792&&[...p].every(([s,a])=>idx.has(s)&&a!==0n)&&[...q].every(([s,a])=>!idx.has(s)&&a!==0n&&pop[s%klein]+pop[Math.floor(s/klein)]===13),"witness support");
let component=[Number(W.comp[0])],saw=new Set(component);for(let k=0;k<component.length;k++)for(let j of A[idx.get(component[k])])if(!saw.has(states[j])){saw.add(states[j]);component.push(states[j])}C(component.length===128&&component.every(s=>p.has(s)),"full component");
for(let [s,a]of p)for(let [t,sg]of hops(s))if(p.has(t))C((a>0n?1:-1)*(p.get(t)>0n?1:-1)===-sg,"signed gauge");
function action(a){let m=new Map;for(let[s,z]of a){m.set(s,(m.get(s)||0n)+10n*BigInt(occupied(s))*z);for(let[t,h]of hops(s))m.set(t,(m.get(t)||0n)+BigInt(h)*z)}return m}
function dot(a,b){let s=0n;for(let[k,v]of a)s+=v*(b.get(k)||0n);return s}
let Hp=action(p),Hq=action(q),Gpp=dot(p,p),Gqq=dot(q,q),Hpp=dot(p,Hp),Hpq=dot(p,Hq),Hqq=dot(q,Hq);C(Hpq===dot(q,Hp),"Hermitian");
for(let [s,z]of Hp){let c=occupied(s);if(z&&c)C(q.has(s)&&q.get(s)===-z*BigInt(60/c),"response all")}
for(let[s,z]of q){let c=occupied(s);C(c>0&&c<=3&&Hp.has(s)&&z===-Hp.get(s)*BigInt(60/c),"response no extra")}
for(let [k,x]of Object.entries({Gpp,Gqq,Hpp,Hpq,Hqq}))C(String(x)===W[k],"exact "+k);
let a=1372n,b=1000000n,num=b*b*Hpp+2n*a*b*Hpq+a*a*Hqq,den=b*b*Gpp+a*a*Gqq;C(String(num)===Phys.num&&String(den)===Phys.den,"Rayleigh");
return{states:states.length,components:Object.values(comp).reduce((a,b)=>a+b),sizeHist:comp,degHist:deg,row:margins,cross:{Q:B.size,edges:crossCount,predecessor:maxdeg,maxout,unsigned:umax,signed:smax,hist},trial:{Gpp:String(Gpp),Gqq:String(Gqq),Hpp:String(Hpp),Hpq:String(Hpq),Hqq:String(Hqq),num:String(num),den:String(den)}}
}