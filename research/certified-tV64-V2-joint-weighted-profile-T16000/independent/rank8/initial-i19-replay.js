function independentSetup(w){
const M=65536,pc=new Uint8Array(M);for(let x=1;x<M;x++)pc[x]=pc[x>>1]+(x&1);let masks=a=>a.reduce((m,v)=>m|(1<<v),0),terms=w.coeff.map(([k,h,z,c])=>({k,h,z:masks(z),c})),words=[];for(let x=0;x<M;x++)if(pc[x]===8)words.push(x);
const rows=new Map,sg=(x,k)=>pc[x&((1<<k)-1)]%2?-1:1;for(let x of words){let row=new Map;for(let t of terms){let v=(pc[x&t.z]%2?-1:1)*t.c,y=x;if(t.k==='K'){let[a,b]=t.h;if(((x>>a)&1)===((x>>b)&1))continue;let from=x&(1<<a)?a:b,to=from===a?b:a,inter=x^(1<<from);v*=-sg(x,from)*sg(inter,to);y=inter|(1<<to)}else if(t.k!=='Z')throw Error('term');row.set(y,(row.get(y)||0)+v)}for(let [y,v]of row)if(!v)row.delete(y);rows.set(x,row)}
const transform=(x,fx)=>{let list=[];for(let i=0;i<16;i++)if(x&(1<<i))list.push(fx(i));let s=1,y=0;for(let i=0;i<list.length;i++){y|=1<<list[i];for(let j=0;j<i;j++)if(list[j]>list[i])s=-s}return[y,s]};
const act={x:x=>transform(x,i=>i^3),y:x=>transform(x,i=>i^12),s:x=>transform(x,i=>(i>>2)+4*(i&3)),p:x=>{let y=65535,s=1;for(let i=15;i>=0;i--)if(x&(1<<i)){s*=sg(y,i)*(((i&3)+(i>>2))%2?-1:1);y^=1<<i}return[y,s]}};
let actions={};for(let k in act){let d=new Uint16Array(M),p=new Int8Array(M);for(let x of words){let a=act[k](x);d[x]=a[0];p[x]=a[1]}for(let x of words)if(d[d[x]]!==x||p[x]*p[d[x]]!==1)throw Error('involution');actions[k]={d,p}}
let symChecks=0;for(let x of words){for(let [y,v] of rows.get(x)){if(rows.get(y).get(x)!==v)throw Error('HERMITIAN');for(let k in actions){let{d,p}=actions[k];if(rows.get(d[x]).get(d[y])!==p[x]*p[y]*v)throw Error('SYMMETRY '+k);symChecks++}}}
function block(chars){let seen=new Set,rep=[],sizes=[],ix=new Map,phase=new Map,members=[];for(let x of words){if(seen.has(x))continue;let orbit=new Map,bad=false;for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<(chars.s?2:1);c++)for(let d=0;d<2;d++){let y=x,s=1;for(let [k,j]of [['x',a],['y',b],['s',c],['p',d]])if(j){let z=actions[k];s*=z.p[y]*chars[k];y=z.d[y]}if(orbit.has(y)&&orbit.get(y)!==s)bad=true;orbit.set(y,s)}for(let y of orbit.keys())seen.add(y);if(bad)continue;let j=rep.length;rep.push(x);sizes.push(orbit.size);members.push([...orbit.keys()]);for(let[y,s]of orbit){ix.set(y,j);phase.set(y,s)}}let n=rep.length,R=Array.from({length:n},()=>new Map),links=0;for(let i=0;i<n;i++)for(let x of members[i])for(let[y,v]of rows.get(x)){let j=ix.get(y);if(j===undefined)continue;R[i].set(j,(R[i].get(j)||0)+v*phase.get(x)*phase.get(y));links++}for(let i=0;i<n;i++)for(let[j,v]of R[i])if(v!==(R[j].get(i)||0))throw Error('projected symmetry');
return{rep,sizes,R,links,orbitCount:seen.size,symChecks}}
return{block,words:words.length,symChecks}}
const RSC=2**18, R2=BigInt(RSC)**2n;
function exactLocalPSD(b,cut,vec,reserve=1){
 let n=b.rep.length,g=b.sizes,gv=vec.map(q=>q.map((z,i)=>z*g[i]));if(vec.some(q=>q.length!==n))throw Error('size');
 let A=Array.from({length:n},()=>new Float64Array(n)),D=BigInt(cut),gn=gv.map(q=>q.map(BigInt)),gs=g.map(BigInt);
 for(let i=0;i<n;i++){for(let [j,v]of b.R[i])if(j<=i)A[i][j]=v;A[i][i]-=cut*g[i]+reserve;for(let j=0;j<=i;j++){let z=0;for(let h=0;h<gv.length;h++)z+=gv[h][i]*gv[h][j];A[i][j]+=z/Number(R2)}}
 // In-place ordinary Cholesky; proposal only.
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j];for(let k=0;k<j;k++)v-=a[k]*c[k];if(i===j){if(v<=0)return {pass:false,reason:'proposal not PD',row:i,pivot:v,n};a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 const F=2**19,FS=BigInt(F)**2n,base=2**16,BB=BigInt(base),hi=Array.from({length:n},()=>new Int32Array(n)),lo=Array.from({length:n},()=>new Int32Array(n));let H=0,Q=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(F*A[i][j]);if(!Number.isSafeInteger(z))throw Error('factor integer');let u=Math.floor(z/base),v=z-u*base;hi[i][j]=u;lo[i][j]=v;H=Math.max(H,Math.abs(u));Q=Math.max(Q,v)}
 if(n*H*H>=2**52||2*n*H*Q>=2**52||n*Q*Q>=2**52)return {pass:false,reason:'limb guard',maxH:H,maxL:Q,n};
 let diag=Array(n).fill(0n),off=Array(n).fill(0n),abs=x=>x<0n?-x:x,entries=0;
 for(let i=0;i<n;i++){let hiI=hi[i],loI=lo[i],ri=b.R[i];for(let j=0;j<=i;j++){let hiJ=hi[j],loJ=lo[j],hh=0,hl=0,ll=0;for(let k=0;k<=j;k++){hh+=hiI[k]*hiJ[k];hl+=hiI[k]*loJ[k]+loI[k]*hiJ[k];ll+=loI[k]*loJ[k]}if(![hh,hl,ll].every(Number.isSafeInteger))throw Error('dot');
 let target=(BigInt(ri.get(j)??0)-(i===j?D*gs[i]:0n))*R2;for(let q of gn)target+=q[i]*q[j];let v=target*FS-R2*(BigInt(hh)*BB*BB+BigInt(hl)*BB+BigInt(ll));if(i===j)diag[i]=v;else{off[i]+=abs(v);off[j]+=abs(v)}entries++}}
 let min=diag[0]-off[0];for(let i=1;i<n;i++)if(diag[i]-off[i]<min)min=diag[i]-off[i];return {pass:min>0n,n,entries,maxH:H,maxL:Q,marginNum:String(min),marginDen:String(R2*FS),marginApprox:Number(min)/Number(R2*FS)}
}

function audit8(s,x){let b=s.block(x.chars);if(JSON.stringify(b.rep)!==JSON.stringify(x.rep)||JSON.stringify(b.sizes)!==JSON.stringify(x.sizes)||x.cut!==-5868912||x.scale!==262144||x.n!==8)throw Error('witness geometry');let p=exactLocalPSD(b,x.cut,x.vec,100);return{i:x.i,chars:x.chars,p,dim:b.rep.length,rank:x.vec.length,orbitWords:b.orbitCount,symChecks:b.symChecks,links:b.links,method:'literal sequential CAR, explicit signed symmetry group, full orbit pair contraction, exact split limbs'}}