function alt(w,sel){
const A=(x,m)=>{if(!x)throw Error(m)},pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},mod=(x,n)=>(x%n+n)%n;
function geometry(N){let L=N/16,e=[[0,0,0],[1,1,0],[0,1,1],[1,0,1]],E=new Map;const id=(x,y,z,i)=>4*(mod(x,2)+2*mod(y,2)+4*mod(z,L))+i;
for(let z=0;z<L;z++)for(let y=0;y<2;y++)for(let x=0;x<2;x++)for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++){let v=e[j].map((u,k)=>u-e[i][k]+2*(a*e[1][k]+b*e[2][k]+c*e[3][k]));if(v.reduce((s,u)=>s+u*u,0)!==2)continue;let u=id(x,y,z,i),t=id(x+a,y+b,z+c,j),k=[u,t].sort((a,b)=>a-b).join();A(u!==t);E.set(k,[u,t].sort((a,b)=>a-b))}
A(E.size===3*N);return [...E.values()]}
let out=[];
for(let N of [96,64]){
let cc=w.cases.find(c=>c.N===N),loc=new Map,tiles=cc.tiles.map((t,i)=>{let q=t.q.map(BigInt),s=t.states,map=new Map(s.map((m,j)=>[m,q[j]])),cache=new Map;A(s.length===Array.from({length:1<<t.n},(_,m)=>m).filter(m=>pop(m)===t.n/2).length);A(s.every(m=>pop(m)===t.n/2));A(s.every(m=>map.get(((1<<t.n)-1)^m)===BigInt(t.parity)*map.get(m)));A(q.reduce((a,b)=>a+b*b,0n)===BigInt(t.norm));t.sites.forEach((u,j)=>{A(!loc.has(u));loc.set(u,[i,j])});
return {...t,ex(mask,input,output){let key=[mask,input,output].join();if(cache.has(key))return cache.get(key);let v=0n;for(let j=0;j<s.length;j++){let m=s[j];if((m&mask)===input)v+=q[j]*(map.get((m&~mask)|output)||0n)}cache.set(key,v);return v}}});
A(loc.size===N);let E=geometry(N),trip=N===96?sel.N96:sel.N64.flat(),groups=[];
for(let ts of trip){let H=[],K=[],t=ts.slice().sort((a,b)=>a-b),n0=t.reduce((s,i)=>s*BigInt(tiles[i].norm),1n);for(let [u,v] of E){let [i,j]=loc.get(u),[a,b]=loc.get(v),x=t.indexOf(i),y=t.indexOf(a);if(x<0||y<0)continue;let edge=[x,j,y,b];H.push(edge);if(i!==a)K.push(edge)}
let connected=new Set([0]);for(let z=0;z<3;z++)for(let [x,j,y,b] of K)if(connected.has(x)||connected.has(y)){connected.add(x);connected.add(y)}if(connected.size!==3){groups.push({t,connected:false,h:H.length,k:K.length});continue}
let memo=new Map();
function expectation(seq){let key=seq.map(e=>e.join()).join(';'),rev=seq.slice().reverse().map(e=>e.join()).join(';');if(rev<key)key=rev;if(memo.has(key))return memo.get(key);let sum=0n;
function visit(i,m,n,o){if(i===seq.length){let a=1n;for(let z=0;z<3;z++){a*=tiles[t[z]].ex(m[z],n[z],o[z]);if(!a)break}sum+=a;return}
let [x,j,y,b]=seq[i];for(let r=0;r<2;r++)for(let s=0;s<2;s++){let mm=m.slice(),nn=n.slice(),oo=o.slice(),good=true;for(let [z,v,I,O] of [[x,j,s,r],[y,b,r,s]]){let bit=1<<v;if(mm[z]&bit){if(((oo[z]&bit)?1:0)!==I){good=false;break}oo[z]=(oo[z]&~bit)|(O?bit:0)}else{mm[z]|=bit;if(I)nn[z]|=bit;if(O)oo[z]|=bit}}if(good)visit(i+1,mm,nn,oo)}}
visit(0,[0,0,0],[0,0,0],[0,0,0]);memo.set(key,sum);return sum}
let R=0n,S=0n,R2=0n,RS=0n,RSR=0n,k=BigInt(K.length),h=BigInt(H.length);for(let a of H)S+=expectation([a]);for(let a of K){R+=expectation([a]);for(let b of H){RS+=expectation([a,b]);for(let c of K)RSR+=expectation([a,b,c])}for(let c of K)R2+=expectation([a,c])}
let pn=[n0,2n*(2n*R-k*n0),4n*R2-4n*k*R+k*k*n0],pe=[2n*S-h*n0,2n*(4n*RS-2n*h*R-2n*k*S+k*h*n0),8n*RSR-4n*h*R2-8n*k*RS+4n*k*h*R+2n*k*k*S-k*k*h*n0];groups.push({t,connected:true,h:H.length,k:K.length,pn:pn.map(String),pe:pe.map(String),R:String(R),S:String(S),R2:String(R2),RS:String(RS),RSR:String(RSR)})}
out.push({N,groups})}return out}

function comparison(alt,primary,pair,analytic){
const A=(x,m)=>{if(!x)throw Error(m||'check')},gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},R=(a,b)=>{A(b>0n);let g=gcd(a,b);return[a/g,b/g]},add=([a,b],[c,d])=>R(a*d+b*c,b*d),cmp=([a,b],[c,d])=>a*d-c*b,div=(a,n)=>R(a[0],a[1]*BigInt(n)),ceil=([a,b])=>{let n=a*10n**12n;return (n>=0n?(n+b-1n)/b:n/b).toString()+'/1000000000000'},eq=(a,b)=>A(a.join()===b.join()),parse=x=>x.split('/').map(BigInt),out=[];
for(let Z of alt){let p=primary.rows.find(x=>x.N===Z.N),an=analytic.refinements.find(x=>x.N===Z.N),P=pair.rows.find(x=>x.N===Z.N).modes.find(x=>x.mode==='any'),ga=new Map;
for(let G of Z.groups){let q=p.records.find(x=>x.t.join()===G.t.join());A(G.h===q.hcount&&G.k===q.kcount&&G.connected===q.connected);if(!G.connected)continue;eq(G.pn,q.pn);eq(G.pe,q.pe);let [n0,n1,n2]=G.pn.map(BigInt),[e0,e1,e2]=G.pe.map(BigInt);A(n0>0n&&n2>0n&&n1===0n&&e1===2n*n2);let root=analytic.tr.find(x=>x.N===Z.N&&x.t.join()===G.t.join()),[lo,hi]=root.optimalDen.map(parse),Q=([a,b])=>n2*n0*a*a-(e2*n0-e0*n2)*a*b-n2*n2*b*b;
A(lo[0]+1n===hi[0]&&lo[1]===hi[1]&&Q(lo)<0n&&Q(hi)>=0n);
let vals=[8,16,32,64,13].map(d=>{let D=BigInt(d),n=n0*D*D+n2,e=e0*D*D-e1*D+e2;return{d,n,e,E:R(e,n)}});for(let v of vals.slice(0,4)){let qv=q.values.find(x=>x.den===v.d);eq(v.E,qv.energy);A(String(v.n)===qv.norm&&String(v.e)===qv.energyNum&&cmp(v.E,vals[1].E)>=0n)}
let a13=an.triple.find(x=>x.t===G.t.join());eq(vals[4].E,a13.energy);A(String(vals[4].n)===a13.norm&&String(vals[4].e)===a13.energyNum);ga.set(G.t.join(),[vals[1].E,vals[4].E]);}
let groups=p.parts.filter(x=>x.eligible),outp=[];for(let q of groups){let ids=q.groups.concat(q.remaining||[]).flat();A(ids.length===(Z.N===96?9:6)&&new Set(ids).size===ids.length&&ids.every(i=>i>=0&&i<ids.length));let vals=[0,1].map(i=>{let E=q.groups.reduce((s,t)=>add(s,ga.get(t.slice().sort((a,b)=>a-b).join())[i]),[0n,1n]);for(let [a,b] of q.remaining||[])E=add(E,P.pairs.find(x=>x.a===a&&x.b===b).energy.map(BigInt));return E});let t=an.parts.find(x=>JSON.stringify(x.groups)===JSON.stringify(q.groups));eq(vals[0],q.energy);eq(vals[1],t.raw);A(ceil(div(vals[0],4*Z.N))===q.upper&&ceil(vals[0])===q.raw&&ceil(div(vals[1],4*Z.N))===t.upper&&ceil(vals[1])===t.rawUpper);A(cmp(div(vals[0],4*Z.N),parse(P.site))<0n&&cmp(vals[1],vals[0])<0n);outp.push({groups:q.groups,den16:q.upper,den13:t.upper,raw13:t.rawUpper,energy13:vals[1].map(String)})}out.push({N:Z.N,parts:outp})}
let pairChecks=0;for(let x of analytic.pair){let p=pair.rows.find(y=>y.N===x.N).records.find(y=>y.a===x.a&&y.b===x.b).choices.all,[n0,n1,n2]=p.polyNorm.map(BigInt),[e0,e1,e2]=p.polyEnergy.map(BigInt),[lo,hi]=x.optimalDen.map(parse),Q=([a,b])=>n2*n0*a*a-(e2*n0-e0*n2)*a*b-n2*n2*b*b;A(n0>0n&&n2>0n&&n1===0n&&e1===2n*n2&&lo[0]+1n===hi[0]&&lo[1]===hi[1]&&Q(lo)<0n&&Q(hi)>=0n);pairChecks++}
return{out,pairChecks}}
