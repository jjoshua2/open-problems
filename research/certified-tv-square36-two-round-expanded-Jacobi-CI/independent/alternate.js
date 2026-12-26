function expand(tr,next,cap,expectedSelection,expectedRows){
const check=(c,m)=>{if(!c)throw Error(m)},C=[2,1,-1,-2,-1,1],mod=x=>(x+6)%6,xy=i=>[i%6,Math.floor(i/6)],pt=(x,y)=>6*mod(y)+mod(x),add=(i,j,sg=1)=>pt(i%6+sg*(j%6),Math.floor(i/6)+sg*Math.floor(j/6)),F=i=>C[i%6]+C[Math.floor(i/6)],powers=Array.from({length:36},(_,i)=>2**i),bb=powers.map(BigInt),pairs=[];
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs.push([i,j]);
let P=new Map,pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x>>1]+(x&1);
const parity=x=>((pc[x%65536]+pc[Math.floor(x/65536)%65536]+pc[Math.floor(x/4294967296)])&1)?-1:1;
let nn=0,diagok=0;
for(let [i,j]of pairs){let m=new Map;
for(let d=0;d<36;d++){let a=add(i,d),b=add(j,d,-1);if(a===b)continue;let k=a<b?36*a+b:36*b+a;m.set(k,(m.get(k)||0)+(a<b?1:-1)*F(d));}
let list=[];for(let [a,b]of pairs){let w=m.get(36*a+b)||0,exact=add(a,b)===add(i,j)?F(add(a,i,-1))-F(add(a,j,-1)):0;check(w===exact,'literal CAR pair');if(w){nn++;if(a===i&&b===j){check(w===4-F(add(i,j,-1)),'diag');diagok++;}else list.push({a,b,w,bits:bb[a]|bb[b]})}}
P.set(i*36+j,list);}
const B=36,vd=B/36;
function occ(m){let n=BigInt(m),a=[];for(let i=0;i<36;i++)if(n&bb[i])a.push(i);check(a.length===13,'rank');return a;}
const FI=Array.from({length:36},(_,i)=>Array.from({length:36},(_,j)=>4-F(add(i,j,-1)))),FK=powers.map((_,i)=>-F(i));function diag(a){let K=0,I=0;for(let i=0;i<a.length;i++){K+=FK[a[i]];for(let j=0;j<i;j++)I+=FI[a[i]][a[j]];}return {K,I,H:B*K+I}}
let base=new Map(tr.basis.map((m,i)=>[m,tr.q[i]]));check(base.size===tr.basis.length&&tr.q.every(Number.isSafeInteger),'base unique');let moment=new Set([...base.keys()].map(m=>occ(m).reduce((s,j)=>add(s,j),0)));check(moment.size===1,'momentum');
function edges(m,fn,need=null){let a=occ(m),d=diag(a);if(!need||need.has(m))fn(m,d.H);let bmask=BigInt(m);for(let x=0;x<13;x++)for(let y=x+1;y<13;y++){let i=a[x],j=a[y],r=bmask^bb[i]^bb[j],rn=Number(r),sp=parity(m%powers[i])*parity((m-powers[i])%powers[j]);for(let {a:c,b:d,w,bits}of P.get(i*36+j)){if(r&bits)continue;let u=rn+powers[c]+powers[d];if(need&&!need.has(u))continue; // literal c†_c c†_d c_j c_i, rightmost applied first
let s=sp*parity(rn%powers[d])*parity((rn+powers[d])%powers[c]);fn(u,w*s);}}}
function safe(x){check(Number.isSafeInteger(x),'nonexact Number');return x;}
let action=new Map;for(let [m,c]of base)edges(m,(u,h)=>action.set(u,safe((action.get(u)||0)+safe(h*c))));
let N=0n,H=0n;for(let [m,c]of base){N+=BigInt(c)**2n;H+=BigInt(c)*BigInt(action.get(m)||0)}
let M=36n*N,DA=1250n*M,DJ=M,heap=[],outside=0,better=(a,b)=>{let x=a.x*b.J,y=b.x*a.J;return x>y||(x===y&&a.m<b.m)},swap=(i,j)=>{[heap[i],heap[j]]=[heap[j],heap[i]]};
for(let [m,r]of action)if(!base.has(m)&&r){outside++;let {K,H:h}=diag(occ(m)),A=(1125n*BigInt(K)-1854n)*M-1250n*H,J=BigInt(h)*N-H,a={m,r,x:BigInt(r)**2n,A:A>DA?A:DA,J:J>DJ?J:DJ};if(heap.length<cap){let j=heap.push(a)-1;while(j>0){let i=(j-1)>>1;if(!better(heap[i],heap[j]))break;swap(i,j);j=i;}}else if(better(a,heap[0])){heap[0]=a;let i=0;while(i*2+1<heap.length){let j=i*2+1;if(j+1<heap.length&&better(heap[j],heap[j+1]))j++;if(!better(heap[i],heap[j]))break;swap(i,j);i=j;}}}
heap.sort((a,b)=>better(a,b)?-1:better(b,a)?1:0);let selected=heap.map(a=>[String(a.m),a.r]);check(JSON.stringify(selected)===JSON.stringify(expectedSelection),'exact ranking list');
function round(a,b){let aa=a<0n?-a:a,quo=aa/b,rem=aa%b;if(2n*rem>=b)quo++;return a<0n?-quo:quo;}
function direction(k){let vals=heap.map(x=>[x.m,BigInt(x.r)*(k==='G'?1n:k==='J'?DJ:DA),k==='G'?1n:x[k]]),big=vals.reduce((a,b)=>{let l=(a[1]<0n?-a[1]:a[1])*b[2],r=(b[1]<0n?-b[1]:b[1])*a[2];return l>r?a:b}),num=big[1]<0n?-big[1]:big[1];return new Map(vals.map(([m,n,d])=>[m,safe(Number(round(n*big[2]*1000000000n,d*num)))]));}
let vs=[base,direction('G'),direction('J'),direction('A')],union=new Set([...base.keys(),...heap.map(a=>a.m)]);
check(next.basis.length===union.size&&next.basis.every(m=>union.has(m))&&new Set(next.basis).size===union.size&&next.q.every(v=>v!==0&&Number.isSafeInteger(v)),'next union');
let newq=new Map(next.basis.map((m,i)=>[m,next.q[i]])),G=Array.from({length:4},()=>Array(4).fill(0n)),HH=G.map(r=>r.slice()),newN=0n,newH=0n,links=0;
let newBaseInside=0;
for(let [m,c]of base)check(newq.has(m),'base kept');
for(let m of union){let x=vs.map(v=>BigInt(v.get(m)||0)),q=BigInt(newq.get(m)),hv=[0,0,0,0],hq=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)G[i][j]+=x[i]*x[j];edges(m,(u,h)=>{links++;for(let j=0;j<4;j++)hv[j]=safe(hv[j]+safe(h*(vs[j].get(u)||0)));hq=safe(hq+safe(h*newq.get(u)));},union);for(let i=0;i<4;i++)for(let j=0;j<4;j++)HH[i][j]+=x[i]*BigInt(hv[j]);newN+=q*q;newH+=q*BigInt(hq);}
check(G[0][0]===N&&HH[0][0]===H,'base dir');for(let i=0;i<4;i++)for(let j=0;j<4;j++)check(HH[i][j]===HH[j][i],'symmetry');
const S=10n**11n;let det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>s+BigInt(j%2?-1:1)*x*det(A.slice(1).map(row=>row.filter((_,i)=>i!==j))),0n);
function pd(A){return A.every((_,i)=>det(A.slice(0,i+1).map(row=>row.slice(0,i+1)))>0n)}
check(pd(G),'G PD');
let controls=expectedRows.controls.map(({ix,range})=>{let test=e=>pd(ix.map(i=>ix.map(j=>S*HH[i][j]-BigInt(e)*36n*G[i][j])));let l=BigInt(range[0]),u=BigInt(range[1]);check(u-l===1n&&test(l)&&!test(u),'strict bracket');return {ix,range,lowPD:true,highPD:false}});
let den=36n*newN,num=newH*S,up=num/den+(num%den>0n?1n:0n);
return {cap,outside,baseN:String(N),baseH:String(H),allPairs:pairs.length**2,nonzeroPairs:nn,diagok,momentum:[...moment],G:G.map(r=>r.map(String)),H:HH.map(r=>r.map(String)),controls,links,selectionExact:true,union:union.size,integerized:{N:String(newN),H:String(newH),up:String(up)}};
}
function confirmQuantization(original,preJ,preRows,inputs,rows){
const check=(v,m)=>{if(!v)throw Error(m)},C=[2,1,-1,-2,-1,1],pow=Array.from({length:36},(_,i)=>2**i),F=i=>C[i%6]+C[Math.floor(i/6)],mod=x=>(x+6)%6,I=Array.from({length:36},(_,i)=>Array.from({length:36},(_,j)=>4-C[mod(i%6-j%6)]-C[mod(Math.floor(i/6)-Math.floor(j/6))]));
function diag(m){let a=[];for(let i=0;i<36;i++)if(Math.floor(m/pow[i])%2)a.push(i);check(a.length===13,'rank');let K=0,u=0;for(let i=0;i<a.length;i++){K-=F(a[i]);for(let j=0;j<i;j++)u+=I[a[i]][a[j]];}return {K,H:36*K+u};}
function round(n,d){let a=n<0n?-n:n,q=a/d;if(2n*(a%d)>=d)q++;return n<0n?-q:q}
let pr=preRows.results.find(x=>x.selection==='J'&&x.weight==='J'),N=BigInt(preRows.baseN),H=BigInt(preRows.baseH),D=36n*N,Cij=BigInt(pr.C);
let w=preJ.map(([m,r])=>{let j=BigInt(diag(+m).H)*N-H;if(j<D)j=D;return Number(round(BigInt(r)*1000n*D,j));}),E=-22.02895991025,t=-(Number(H)-E*36*Number(N))/Number(Cij),q=[...original.q,...w.map(v=>t*v)],mx=q.reduce((s,x)=>Math.max(s,Math.abs(x)),0);
check(JSON.stringify([...original.basis,...preJ.map(([m])=>+m)])===JSON.stringify(inputs.base.basis),'base order');check(q.every((v,i)=>Math.round(v/mx*1e9)===inputs.base.q[i]),'base quantization');
let results=[];
for(let [i,b] of [inputs.base,inputs.round1].entries()){let sel=inputs['selected'+(i+1)],a=rows['round'+(i+1)],N=BigInt(a.G[0][0]),H=BigInt(a.H[0][0]),M=36n*N,DA=1250n*M,DJ=M,tr=sel.map(([m,r])=>{let x=diag(+m),A=(1125n*BigInt(x.K)-1854n)*M-1250n*H,J=BigInt(x.H)*N-H;return {m:+m,r:BigInt(r),A:A>DA?A:DA,J:J>DJ?J:DJ};});
let vs=['G','J','A'].map(k=>{let z=tr.map(x=>[x.r*(k==='G'?1n:k==='J'?DJ:DA),k==='G'?1n:x[k]]),mx=z.reduce((a,b)=>(a[0]<0n?-a[0]:a[0])*b[1]>(b[0]<0n?-b[0]:b[0])*a[1]?a:b),M=mx[0]<0n?-mx[0]:mx[0];return z.map(([n,d])=>Number(round(n*mx[1]*1000000000n,d*M)))});
let nvec=[...b.q,...sel.map((_,j)=>vs.reduce((s,v,k)=>s+a.coeff[k+1]*v[j],0))],max=nvec.reduce((s,v)=>Math.max(s,Math.abs(v)),0),next=inputs['round'+(i+1)];check(JSON.stringify([...b.basis,...sel.map(([m])=>+m)])===JSON.stringify(next.basis),'next ordered union');let diff=nvec.filter((v,j)=>Math.round(v/max*1e9)!==next.q[j]).length;check(diff===0,'next quantization '+diff);results.push({round:i+1,coefficients:nvec.length,roundedExact:true});}
return {base:{n:q.length,roundedExact:true,t,mx},rounds:results};
}