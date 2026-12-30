/* SPDX-License-Identifier: Apache-2.0
 * Optional fixed1800-step proposal; node proposal.cjs OLD_Q_DIR OUTPUT_DIR
 */
function exactBuild(M,AP=true){const masks=[3,5,6,9,10,12],bits=x=>Array.from({length:4},(_,i)=>i).filter(i=>(x>>i)&1),pc=x=>bits(x).length,sign=(m,i)=>pc(m&((1<<i)-1))%2?-1:1,hop=[];for(let m of masks){let s=[];for(let i=0;i<4;i++){let j=(i+1)%4;for(let[a,b]of [[i,j],[j,i]])if((m>>a&1)&&!(m>>b&1)){let u=m^(1<<a),v=u|(1<<b),t=-(i===3&&AP?-1:1)*sign(m,a)*sign(u,b);if(t!==-1)throw Error("CAR seam");s.push(masks.indexOf(v))}}hop.push(s)}let tuples=[],keys=new Map,B=M+1,base=[1,B,B*B,B**3],rank=[];for(let r=0;r<=M;r++)for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++)for(let c=0;c<=r-a-b;c++){let d=r-a-b-c,t=[a,b,c,d],k=t.reduce((s,x,i)=>s+x*base[i],0);keys.set(k,tuples.length);tuples.push(t);rank.push(r)}return {N:6*tuples.length,M,masks,hop,tuples,rank}}

const S=10n**12n,Etop=-5825950135565n,oldL=-5825950263766n,target=-5825950250819n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
function tail(M){let d=new Map([[40,36n*S]]),lhs=(S-Etop)*2n*37n,rhs=9n*41n*S;if(lhs<rhs)throw Error('tail');let rows=[];for(let r=39;r>=M+1;r--){let next=d.get(r+1),charge=ce(9n*BigInt(r+1)*S*S,2n*next),v=BigInt(r-3)*S-Etop-charge;if(v<=0n)throw Error('tail positive');let margin=(BigInt(r-3)*S-Etop-v)*2n*next-9n*BigInt(r+1)*S*S;if(margin<0n)throw Error('tail inequality');d.set(r,v);rows.push({r,d:String(v),next:String(next),margin:String(margin)})}return {D:d.get(M+1),rows,linear:{r:40,d:String(36n*S),lhs:String(lhs),rhs:String(rhs)}}}
function graph(b){let B=b.M+1,base=[1,B,B*B,B**3],keys=new Map(b.tuples.map((t,j)=>[t.reduce((s,x,i)=>s+x*base[i],0),j]));return{base,keys}}
function exactFloor(b,q,D,mode){let {N,M,masks,hop,tuples,rank}=b,Q=q.map(BigInt),F=[1n],{keys,base}=graph(b);if(Q.length!==N||Q.some(x=>x<=0n)||hop.some((r,i)=>r.reduce((s,j)=>s+([1,4].includes(j)?3:2),0)>3*([1,4].includes(i)?3:2)))throw Error('positive/CAR');for(let i=1;i<=M;i++)F.push(F[i-1]*BigInt(i));let min=null,mi=-1,failOld=0,failTarget=0,topRows=0,transferDirected=0,norm=0n,energy=0n,hopEdges=0,upEdges=0,downEdges=0;
for(let j=0;j<tuples.length;j++){let t=tuples[j],r=rank[j],k=t.reduce((s,v,i)=>s+v*base[i],0),f=t.reduce((s,v)=>s*F[v],1n);if(F[M]%f)throw Error('factorial');let metric=F[M]/f;for(let i=0;i<6;i++){let a=6*j+i,x=Q[a],m=masks[i],off=2n*hop[i].reduce((s,h)=>s+Q[6*j+h],0n);hopEdges+=hop[i].length;for(let h=0;h<4;h++)if(m>>h&1){if(t[h]){off+=3n*BigInt(t[h])*Q[6*keys.get(k-base[h])+i];downEdges++}if(r<M){off+=3n*Q[6*keys.get(k+base[h])+i];upEdges++}}let hv=2n*BigInt(r)*x-off,sum=0n;if(r===M){topRows++;if(mode==='scalar')sum=2n*BigInt(M+1)*x;else for(let b=0;b<4;b++)if(m>>b&1){for(let h=0;h<4;h++)if(m>>h&1){let w=t[h]+(h===b?1:0);if(!w)continue;let idx=keys.get(k+base[b]-base[h]);if(idx===undefined)throw Error('transfer');sum+=BigInt(w)*Q[6*idx+i];if(h!==b)transferDirected++}}}let num=2n*D*hv-9n*S*sum,den=4n*D*x;if(min===null||num*Q[mi]<min*x){min=num;mi=a}if(num*S<oldL*den)failOld++;if(num*S<target*den)failTarget++;norm+=metric*x*x;energy+=metric*x*hv}}
if(upEdges!==downEdges)throw Error('adjoint edges');let den=4n*D*Q[mi],lo=fl(min*S,den);if(lo>Etop)throw Error('anchor');return{mode,D:String(D),M,N,lower12:String(lo),minIndex:mi,minNumerator:String(min),minDenominator:String(den),failOld,failTarget,topRows,transferDirected,hopEdges,phononUpEdges:upEdges,phononDownEdges:downEdges,physicalUpper12:String(ce(energy*S,2n*norm))}}
function proposalEffective(b,q,D,iters=1800){let {N,M,masks,hop,tuples,rank}=b,{base,keys}=graph(b),W=10,nb=new Int32Array(N*W).fill(-1),weights=new Float64Array(N*W),diag=new Float64Array(N),x0=new Float64Array(N),y0=new Float64Array(N),fac=[1],coef=2.25*1e12/Number(D),mx=0;for(let i=1;i<=M;i++)fac.push(fac[i-1]*i);for(let j=0;j<tuples.length;j++){let t=tuples[j],r=rank[j],k=t.reduce((s,v,i)=>s+v*base[i],0),ff=Math.sqrt(t.reduce((s,v)=>s*fac[v],1));for(let i=0;i<6;i++){let a=6*j+i,m=masks[i],l=0;diag[a]=r;for(let h of hop[i]){nb[a*W+l]=6*j+h;weights[a*W+l++]=1}for(let h=0;h<4;h++)if(m>>h&1){if(t[h]){nb[a*W+l]=6*keys.get(k-base[h])+i;weights[a*W+l++]=1.5*Math.sqrt(t[h])}if(r<M){nb[a*W+l]=6*keys.get(k+base[h])+i;weights[a*W+l++]=1.5*Math.sqrt(t[h]+1)}if(r===M){diag[a]-=coef*(t[h]+1);for(let b=0;b<4;b++)if(b!==h&&(m>>b&1)&&t[b]){nb[a*W+l]=6*keys.get(k+base[h]-base[b])+i;weights[a*W+l++]=coef*Math.sqrt((t[h]+1)*t[b])}}}if(l>W)throw Error('degree');x0[a]=Number(q[a])/ff;mx=Math.max(mx,x0[a])}}
for(let i=0;i<N;i++)x0[i]/=mx;let x=x0,y=y0,shift=23;for(let k=0;k<iters;k++){let m=0;for(let i=0;i<N;i++){let z=(shift-diag[i])*x[i],off=i*W;for(let j=0;j<W;j++){let h=nb[off+j];if(h<0)break;z+=weights[off+j]*x[h]}y[i]=z;if(z>m)m=z}for(let i=0;i<N;i++)y[i]/=m;[x,y]=[y,x]}let out=[];for(let j=0;j<tuples.length;j++){let ff=Math.sqrt(tuples[j].reduce((s,v)=>s*fac[v],1));for(let i=0;i<6;i++){let v=x[6*j+i]*ff*1e30;if(!(v>1&&Number.isFinite(v)))throw Error('round');out.push(BigInt(Math.round(v)).toString())}}return {q:out,iterations:iters,shift,coef}}
const fs=require('node:fs'),crypto=require('node:crypto'),path=require('node:path');
function readChunks(H,dir,M){let q=[];for(let h of H){let raw=fs.readFileSync(path.join(dir,h.sha+'.json'));if(crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!==h.sha)throw Error('Git SHA '+h.sha);let z=JSON.parse(raw);if(z.M!==M||z.start!==q.length||z.q.length!==h.count)throw Error('chunk layout');q.push(...z.q)}return q}


function extend(b,q18){
 let q=q18.slice(),{keys,base}=graph(b);
 for(let j=7315;j<b.tuples.length;j++){
  let t=b.tuples[j],r=b.rank[j],k=t.reduce((s,v,i)=>s+v*base[i],0);
  if(r!==19&&r!==20)throw Error('extension rank');
  for(let i=0;i<6;i++){
    let n=0n;for(let h=0;h<4;h++)if(t[h])n+=BigInt(t[h]*((b.masks[i]>>h&1)?3:1))*BigInt(q[6*keys.get(k-base[h])+i]);
    let v=(n+BigInt(r))/(2n*BigInt(r));
    if(v<1n)throw Error('extension positive');
    q.push(v.toString());
  }
 }
 if(q.length!==b.N)throw Error('extension size');
 return q;
}
function writeChunks(q,dir,M){
 let chunks=[];
 for(let start=0;start<q.length;start+=6000){
  let data={M,start,q:q.slice(start,start+6000)},raw=JSON.stringify(data),sha=crypto.createHash('sha1').update('blob '+Buffer.byteLength(raw)+'\0').update(raw).digest('hex');
  fs.writeFileSync(path.join(dir,sha+'.json'),raw);
  chunks.push({M,start,count:data.q.length,sha});
 }
 return chunks;
}
const task=process.argv[2];
if(task==='propose'){
 let q18=readChunks(JSON.parse(fs.readFileSync('q18_manifest.json')),'q18',18),b18=exactBuild(18),t18=tail(18);
 if(b18.N!==43890)throw Error('M18 census');
 const old=exactFloor(b18,q18,t18.D,'matrix');
 if(old.lower12!=='-5825950263766'||old.physicalUpper12!=='-5825950150819')throw Error('prior exact control');
 console.log(JSON.stringify({priorControl:old,priorTail:t18.rows}));
 let b=exactBuild(20),t=tail(20),q=extend(b,q18);
 if(b.N!==63756)throw Error('M20 census');
 console.log(JSON.stringify({M:20,N:b.N,tail:t.rows,linear:t.linear,D:String(t.D),extension:'positive factorial q round(sum n_i a_i qprev / 2r), a_i=3 occupied else1',iters:1800,shift:23,scale:'1e30'}));
 let z=proposalEffective(b,q,t.D,1800);
 let manifest=writeChunks(z.q,'q20',20);
 fs.writeFileSync('q20_manifest.json',JSON.stringify(manifest,null,2)+'\n');
 console.log(JSON.stringify({manifest,iterations:z.iterations,shift:z.shift,coef:z.coef}));
} else if(task==='verify'){
 let H=JSON.parse(fs.readFileSync('q20_manifest.json')),q=readChunks(H,'q20',20),b=exactBuild(20),t=tail(20),r=exactFloor(b,q,t.D,'matrix');
 let L=BigInt(r.lower12),U=BigInt(r.physicalUpper12),activeL=L>oldL?L:oldL,oldU=-5825950150819n,activeU=U<oldU?U:oldU,w=activeU-activeL;
 console.log(JSON.stringify({tail:{D:String(t.D),rows:t.rows,linear:t.linear},result:r,combined:{L:String(activeL),U:String(activeU),width12:String(w),gate1e7:w<=100000n,stretch1e8:w<=10000n}},null,2));
}else throw Error('propose or verify');
