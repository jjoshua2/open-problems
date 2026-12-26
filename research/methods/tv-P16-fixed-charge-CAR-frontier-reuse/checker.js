
const assert=(x,m)=>{if(!x)throw Error(m)};
function graph(R,C){
 assert(R>=4&&C>=4,"periodic aliases excluded");
 let E=[],N=R*C,seen=new Set,pt=(x,y)=>((x+R)%R)*C+(y+C)%C;
 // actual oriented right/down nearest plus down±diag. Guard duplicate pair.
 for(let r=0;r<R;r++)for(let c=0;c<C;c++)for(let [dr,dc,k] of [[0,1,0],[1,0,0],[1,1,1],[1,-1,1]]){
 let i=pt(r,c),j=pt(r+dr,c+dc);if(i>j)[i,j]=[j,i];let key=i+","+j;
 assert(i!==j&&!seen.has(key),"pair geometry");seen.add(key);E.push({i,j,k})}
 return {N,R,C,E,physical:E.filter(e=>e.k===0)};
}
const weight=(e,u,v,signed)=>{let a=e.k===0?(u&&v?2n:3n):(u&&v?3n:2n);if(signed&&e.i===0&&e.j===5&&u&&v)a=-a;return a};
function plan(g,charge,signed){
 let ends=Array.from({length:g.N},()=>[]),last=Array.from({length:g.N},(_,i)=>i),incident=Array.from({length:g.N},()=>[]);
 for(let e of g.E){ends[e.j].push(e);last[e.i]=Math.max(last[e.i],e.j);incident[e.i].push(e);incident[e.j].push(e)}
 let F=[],steps=[],peak=0,count=0;
 for(let t=0;t<g.N;t++){
  let ext=F.concat(t),out=ext.filter(i=>last[i]>t),pos=new Map(ext.map((x,j)=>[x,j])),size=2**ext.length,inSize=size/2,outSize=2**out.length;
  let terms=ends[t].map(e=>({e,a:pos.get(e.i),b:pos.get(e.j)})),pr=new Int32Array(size),W=[],V=new Uint8Array(size);
  for(let v=0;v<size;v++){let w=1n,z=0,y=0;for(let j=0;j<out.length;j++)y|=((v>>pos.get(out[j]))&1)<<j;pr[v]=y;
  for(let {e,a,b} of terms){let a0=(v>>a)&1,b0=(v>>b)&1,q=weight(e,a0,b0,signed);w*=q*q;if(e.k===0)z+=a0*b0}W.push(w);V[v]=z}
  steps.push({t,size,inSize,outSize,pr,W,V,terms,pos});peak=Math.max(peak,ext.length);count+=size;F=out;
 }
 assert(F.length===0,"dangling");return {...g,charge,signed,steps,incident,peak,count};
}
const coeff=(w,n)=>Array(w*(n+1)).fill(0n);
function push(p,s,f,W=s.W,observer=null){
 let n=p.charge,k=n+1,out=coeff(s.outSize,n),obs=observer?coeff(s.outSize,n):null;
 for(let x=0;x<s.size;x++){let u=x>=s.inSize?1:0,a=(x&(s.inSize-1))*k,b=s.pr[x]*k,w=W[x];if(w===0n)continue;
 for(let c=0;c+u<=n;c++){let q=f[a+c]*w;out[b+c+u]+=q;if(obs)obs[b+c+u]+=observer[a+c]*w+q*BigInt(s.V[x])}}
 return [out,obs];
}
function pull(p,s,b,W=s.W){
 let n=p.charge,k=n+1,out=coeff(s.inSize,n);
 for(let x=0;x<s.size;x++){let u=x>=s.inSize?1:0,i=(x&(s.inSize-1))*k,j=s.pr[x]*k,w=W[x];if(w===0n)continue;for(let c=0;c+u<=n;c++)out[i+c+u]+=w*b[j+c]}
 return out
}
function messages(p){let n=p.charge,F=[coeff(1,n)],B=Array(p.N+1),obs=coeff(1,n);F[0][0]=1n;
 for(let s of p.steps){let [a,b]=push(p,s,F.at(-1),s.W,obs);F.push(a);obs=b}B[p.N]=coeff(1,n);B[p.N][0]=1n;
 for(let t=p.N-1;t>=0;t--)B[t]=pull(p,p.steps[t],B[t+1]);assert(F[p.N][n]===B[0][n],"coefficient adjoint");
 return {F,B,diagonal:obs[n]}
}
function join(p,f,b){let n=p.charge,k=n+1;assert(f.length===b.length,"join");let v=0n;for(let q=0;q<f.length/k;q++)for(let c=0;c<=n;c++)v+=f[q*k+c]*b[q*k+n-c];return v}
function hop(p,M,e,control="good"){
 let {i,j}=e;let affected=new Set(p.incident[i].concat(p.incident[j])),steps=[...affected].map(e=>e.j);
 // All changed factors, endpoint filter at introduction j and CAR sign field at each interior vertex.
 let outside=control==="complement-CAR";let signs=Array.from({length:p.N},(_,t)=>t).filter(t=>outside?t<i||t>j:t>i&&t<j);let lo=Math.min(j,...steps,...signs),hi=Math.max(j,...steps,...signs),F=M.F[lo],work=0;
 for(let t=lo;t<=hi;t++){
 let s=p.steps[t],W=Array(s.size);for(let x=0;x<s.size;x++){
 let w=1n,bit=x>=s.inSize?1:0;if(t===j&&control!=="omit-endpoint"){let a=(x>>s.pos.get(i))&1;if(a===bit){W[x]=0n;continue}}
 for(let {e,a,b} of s.terms){let x0=(x>>a)&1,y0=(x>>b)&1,h=weight(e,x0,y0,p.signed);
 if(affected.has(e)){let z0=x0^Number(e.i===i||e.i===j),z1=y0^Number(e.j===i||e.j===j);w*=h*weight(e,z0,z1,p.signed)}else w*=h*h;
 }
 if(control!=="omit-CAR"&&signs.includes(t)&&bit)w=-w;
 W[x]=w;
 }
 [F]=push(p,s,F,W);work+=s.size;
 }
 let v=join(p,F,M.B[hi+1]);if(outside&&p.charge%2===0)v=-v;return {i,j,lo,hi,value:String(v),work,joins:F.length}; // coefficient products in join
}
function exact(g,n,signed){let p=plan(g,n,signed),M=messages(p),rows=p.physical.map(e=>hop(p,M,e)),D=M.F.at(-1)[n],V=M.diagonal,K=-rows.reduce((z,r)=>z+BigInt(r.value),0n);
 let assignment=p.count,windows=rows.reduce((z,r)=>z+r.work,0),joinSlots=rows.reduce((z,r)=>z+r.joins,0),control={};
 for(let label of ["omit-CAR","omit-endpoint"]){let q=p.physical.map(e=>hop(p,M,e,label));control[label]=q.filter((r,i)=>r.value!==rows[i].value).length}
 let comp=p.physical.map(e=>hop(p,M,e,"complement-CAR"));assert(comp.every((r,i)=>r.value===rows[i].value),"complement CAR");control["complement-CAR-equal"]=comp.length;control["complement-shorter"]=comp.filter((r,i)=>r.work<rows[i].work).length;
 return {D:String(D),V:String(V),K:String(K),H:String(V+K),rows,control,peak:p.peak,work:{full:assignment,naive:(1+rows.length)*assignment,prefixSuffix:2*assignment+windows,windows,joinSlots,countCoefficientSlotUpper:(2*assignment+windows)*(n+1)}};
}
function literal(g,n,signed){
 assert(g.N<=20,"literal guard");
 let pop=x=>{let z=0;while(x){x&=x-1;z++}return z},amp=new Map,D=0n,V=0n;
 for(let x=0;x<2**g.N;x++)if(pop(x)===n){let a=1n,v=0;for(let e of g.E){let i=x>>>e.i&1,j=x>>>e.j&1;a*=weight(e,i,j,signed);if(e.k===0)v+=i*j}amp.set(x,a);D+=a*a;V+=a*a*BigInt(v)}
 let rows=[];for(let {i,j} of g.physical){let z=0n,ordered=0,seam=0;for(let [x,a] of amp)for(let [from,to] of [[i,j],[j,i]]){
 if(!(x&(1<<from))||x&(1<<to))continue;
 let y=x^(1<<from),parity=(pop(x&((1<<from)-1))+pop(y&((1<<to)-1)))%2;y|=1<<to;
 assert(amp.has(y),"particle conservation");z+=BigInt(parity?-1:1)*a*amp.get(y);ordered++;seam+=parity;
 }rows.push({i,j,value:String(z),ordered,negativeCAR:seam})}
 let K=-rows.reduce((z,r)=>z+BigInt(r.value),0n);return {D:String(D),V:String(V),K:String(K),H:String(V+K),states:amp.size,rows};
}
function run(){
 let g=graph(4,4);assert(g.physical.length===32&&g.E.length===64,"literal geometry");
 let out=[];for(let sig of [false,true]){let a=exact(g,5,sig),b=literal(g,5,sig);for(let k of ["D","V","K","H"])assert(a[k]===b[k],k);for(let i=0;i<32;i++){assert(a.rows[i].value===b.rows[i].value&&a.rows[i].i===b.rows[i].i&&a.rows[i].j===b.rows[i].j,"hopping row")};assert(b.states===4368&&a.control["omit-CAR"]>0&&a.control["omit-endpoint"]>0,"negative control");out.push({signed:sig,exact:a,literal:b})}
 let wrong=exact(g,4,false),literalWrong=literal(g,4,false);assert(wrong.D===literalWrong.D&&wrong.D!==out[0].exact.D&&literalWrong.states===1820,"charge control");
 return {geometry:{N:16,physical:g.physical.length,trialPairs:g.E.length,n:5,V:1},out,wrongCharge4:{D:wrong.D,H:wrong.H,literalStates:literalWrong.states,control:wrong.control}};
}
function census(R,C,n){const N=R*C,edges=[],pos=(r,c)=>((r+R)%R)*C+(c+C)%C;for(let r=0;r<R;r++)for(let c=0;c<C;c++)for(let [dr,dc,k] of [[0,1,0],[1,0,0],[1,1,1],[1,-1,1]]){let i=pos(r,c),j=pos(r+dr,c+dc);if(i>j)[i,j]=[j,i];edges.push({i,j,k})}let last=Array.from({length:N},(_,i)=>i),inc=Array.from({length:N},()=>[]);for(let e of edges){last[e.i]=Math.max(last[e.i],e.j);inc[e.i].push(e);inc[e.j].push(e)}let live=[],sizes=[],out=[],peak=0;for(let t=0;t<N;t++){live.push(t);peak=Math.max(peak,live.length);sizes.push(2**live.length);live=live.filter(i=>last[i]>t);out.push(2**live.length)}let full=sizes.reduce((s,x)=>s+x,0),windows=0,join=0,physical=edges.filter(e=>!e.k);for(let {i,j} of physical){let e=inc[i].concat(inc[j]).map(r=>r.j),a=Math.min(j,...e,...Array.from({length:j-i-1},(_,t)=>i+t+1)),b=Math.max(j,...e);windows+=sizes.slice(a,b+1).reduce((s,x)=>s+x,0);join+=out[b]*(n+1)}return {R,C,n,peak,full,naive:full*(1+physical.length),window:windows,prefixSuffix:2*full+windows,joinSlots:join,upperCoefficientSlots:(2*full+windows)*(n+1)}}
console.log(JSON.stringify({results:run(),structuralOnly:[census(4,4,5),census(6,6,13),census(8,8,32)]},null,2));
