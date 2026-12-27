// Independent exact warm/iter rank4 proof, Node.js. --projected adds numerical projected residual controls.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const read=n=>fs.readFileSync(path.join(__dirname,n)),json=n=>JSON.parse(read(n)),blobSha=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),sha=s=>crypto.createHash('sha256').update(s,'utf8').digest('hex');
const mf=json('inputs.json'),expected=json('peer-receipts.json'),src=read(mf.source.file);assert.equal(blobSha(src),mf.source.sha);let j=JSON.parse(src);assert.equal(j.model,'Holstein');assert.equal(j.lattice,'chain');assert.equal(j.n_sites,12);assert.equal(j.boundary,'P');assert.deepEqual(j.params,{t:1,w:1,g:1,spinless:false,N_up:2,N_dn:2});assert(j.rows.some(x=>x.method==='ED'&&x.energy===-10.77&&x.sigma===null&&x.bound_type==='variational'));

function p12Decode(s,count){
 const alpha="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",tab=new Int16Array(128).fill(-1);for(let i=0;i<64;i++)tab[alpha.charCodeAt(i)]=i;
 if(s.length%4)throw Error('base64 length');let pad=s.endsWith('==')?2:s.endsWith('=')?1:0,bytes=new Uint8Array(s.length*3/4-pad),at=0;
 for(let i=0;i<s.length;i+=4){let a=tab[s.charCodeAt(i)],b=tab[s.charCodeAt(i+1)],c=s[i+2]==='='?0:tab[s.charCodeAt(i+2)],d=s[i+3]==='='?0:tab[s.charCodeAt(i+3)];if(a<0||b<0||c<0||d<0||i+4<s.length&&(s[i+2]==='='||s[i+3]==='='))throw Error('base64');let x=a*262144+b*4096+c*64+d;bytes[at++]=(x>>16)&255;if(at<bytes.length)bytes[at++]=(x>>8)&255;if(at<bytes.length)bytes[at++]=x&255}
 let out=new Int32Array(count),pos=0,v=0,fac=1,run=false;
 for(let x of bytes){v+=(x&127)*fac;if(!Number.isSafeInteger(v))throw Error('varint');if(x&128){fac*=128;if(!Number.isSafeInteger(fac))throw Error('varint shift');continue}
 if(run){if(v<=0||pos+v>count)throw Error('run');pos+=v;run=false}else if(v===0)run=true;else{let q=v%2?-(v+1)/2:v/2;if(pos>=count||q<-2147483648||q>=2147483648)throw Error('integer q');out[pos++]=q}v=0;fac=1}
 if(run||fac!==1||pos!==count)throw Error('count '+pos);return {out,bytes:bytes.length}
}
function p12Base(R=4){
 const L=12,pc=new Uint8Array(4096);for(let m=1;m<4096;m++)pc[m]=pc[m&(m-1)]+1;
 let masks=[];for(let m=0;m<4096;m++)if(pc[m]===2)masks.push(m);let idx=new Map(masks.map((m,i)=>[m,i])),N=masks.length**2,occ=[],edges=[],tx=new Uint16Array(N),swap=new Uint16Array(N),ts=new Int8Array(N),rep=new Int16Array(N).fill(-1),weights=new Uint8Array(N);
 function shift(m){let a=[];for(let i=0;i<L;i++)if(m>>i&1)a.push((i+1)%L);let inv=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])inv++;return [a.reduce((s,i)=>s|(1<<i),0),inv%2?-1:1]}
 for(let x=0;x<N;x++){let a=masks[Math.floor(x/66)],b=masks[x%66],[ap,sa]=shift(a),[bp,sb]=shift(b);tx[x]=idx.get(ap)*66+idx.get(bp);ts[x]=sa*sb;swap[x]=idx.get(b)*66+idx.get(a);occ[x]=Array.from({length:L},(_,i)=>(a>>i&1)+(b>>i&1));let out=[];for(let [s,m]of [a,b].entries())for(let i=0;i<L;i++){let j=(i+1)%L;if(Boolean(m&(1<<i))===Boolean(m&(1<<j)))continue;let from=m&(1<<i)?i:j,to=from===i?j:i,rem=m^(1<<from),v=pc[m&((1<<from)-1)]+pc[rem&((1<<to)-1)],h=v%2?1:-1,mm=rem|(1<<to),y=s?idx.get(a)*66+idx.get(mm):idx.get(mm)*66+idx.get(b);out.push([y,h])}edges[x]=out}
 let count=0,seam=0;for(let x=0;x<N;x++)for(let [y,h]of edges[x]){if(!edges[y].some(([z,k])=>z===x&&h===k))throw Error('CAR reciprocity');count++;if(h===1)seam++}
 let reps=[];for(let x=0;x<N;x++)if(rep[x]<0){let q=[x];rep[x]=x;for(let i=0;i<q.length;i++)for(let y of [tx[q[i]],swap[q[i]]])if(rep[y]<0){rep[y]=x;q.push(y)}weights[x]=q.length;reps.push(x)}
 let pow=Array.from({length:L},(_,i)=>(R+1)**i),tuples=[],keys=[],rank=[],f=[],occM=[],smallFac=[1,1,2,6,24],keyMap=new Map;
 function rec(pos,left,A,r){if(pos===L-1){A[pos]=left;let a=Array.from(A),key=a.reduce((s,x,i)=>s+x*pow[i],0),fac=a.reduce((s,x)=>s*smallFac[x],1);keyMap.set(key,rank.length);keys.push(key);rank.push(r);f.push(fac);occM.push(a);tuples.push(a.flatMap((n,i)=>Array(n).fill(i)));return}for(let x=left;x>=0;x--){A[pos]=x;rec(pos+1,left-x,A,r)}}
 for(let r=0;r<=R;r++)rec(0,r,new Int8Array(L),r);let K=rank.length,mt=keys.map((_,i)=>keyMap.get(occM[i].reduce((s,x,j)=>s+x*pow[(j+1)%L],0)));
 let subs=[],lad=[];const comb=(n,k)=>smallFac[n]/(smallFac[k]*smallFac[n-k]);
 for(let n=0;n<K;n++){let s=[],t=[],A=occM[n];function sub(i,key,lost,c){if(i===L){let k=keyMap.get(key),m=keyMap.get(lost);s.push([k,m,BigInt(c)]);return}for(let x=0;x<=A[i];x++)sub(i+1,key+x*pow[i],lost+(A[i]-x)*pow[i],c*comb(A[i],x))}sub(0,0,0,1);subs.push(s);for(let i=0;i<L;i++)if(A[i])t.push([keyMap.get(keys[n]-pow[i]),i]);lad.push(t)}
 let alpha=occ.map(a=>a.map((v,i)=>538*v+169*(a[(i+1)%L]+a[(i+L-1)%L])+49*(a[(i+2)%L]+a[(i+L-2)%L])+13*(a[(i+3)%L]+a[(i+L-3)%L])));return {L,N,K,R,occ,edges,tx,swap,ts,rep,weights,reps,count,seam,keys,rank,f,occM,tuples,mt,subs,lad,alpha}
}
function p12Expand(B,canonical){
 let {N,K,tx,swap,ts,mt}=B,dim=N*K,phase=new Int8Array(dim),q=new Int32Array(dim),at=0,bad=0,nonzero=0,orbits=0;
 for(let z=0;z<dim;z++)if(!phase[z]){let queue=[z],conflict=false;phase[z]=1;for(let i=0;i<queue.length;i++){let t=queue[i],x=Math.floor(t/K),m=t%K,v=phase[t],u=tx[x]*K+mt[m],p=v*ts[x];if(phase[u]){if(phase[u]!==p)conflict=true}else{phase[u]=p;queue.push(u)}u=swap[x]*K+m;p=v;if(phase[u]){if(phase[u]!==p)conflict=true}else{phase[u]=p;queue.push(u)}}if(conflict){bad+=queue.length;continue}if(at>=canonical.length)throw Error('canonical underflow');let v=canonical[at++];if(v)nonzero++;for(let t of queue)q[t]=phase[t]*v;orbits++}
 if(at!==canonical.length)throw Error('canonical count '+at);let fullNonzero=0;for(let x=0;x<N;x++)for(let m=0;m<K;m++){let z=x*K+m,v=q[z];if(q[tx[x]*K+mt[m]]!==ts[x]*v||q[swap[x]*K+m]!==v)throw Error('signed covariance');if(v)fullNonzero++}
 return {q,summary:{dim,bad,canonical:at,nonzero,fullNonzero,orbits,generatorChecks:2*dim}}
}


function p12Exact(B,Q){
 let {N,K,R,rank,f,subs,lad,tuples,alpha,occ,edges,reps,weights}=B,q=Q.q,D=1000n,Dpow=Array.from({length:2*R+1},(_,i)=>D**BigInt(i)),F=f.map(BigInt),norm=0n,localH=0n,groups=new Map(),rows=0,dir=0;
 let norms=[],locals=[];for(let x=0;x<N;x++){let a=alpha[x],n=occ[x],base=BigInt(a.reduce((s,v,i)=>s+v*v-2000*n[i]*v,0)),z=a.map((v,i)=>BigInt(v-1000*n[i])),normX=0n,h=0n,off=x*K;for(let m=0;m<K;m++){let v=q[off+m];if(!v)continue;let t=BigInt(v),w=F[m]*t*t;normX+=w;h+=(base+D*D*BigInt(rank[m]))*w;for(let [l,i]of lad[m])if(q[off+l])h+=2n*D*z[i]*F[m]*t*BigInt(q[off+l])}norms.push(normX);locals.push(h);norm+=normX;localH+=h}
 for(let x=0;x<N;x++)if(norms[x]!==norms[B.rep[x]]||locals[x]!==locals[B.rep[x]])throw Error('row symmetry');
 function transfer(x,y){let d=alpha[y].map((v,i)=>BigInt(v-alpha[x][i])),powers=tuples.map(t=>t.reduce((s,i)=>s*d[i],1n)),lx=Array(K).fill(0n),ly=Array(K).fill(0n),a=x*K,b=y*K;
 for(let h=0;h<K;h++){let u=q[a+h],v=q[b+h];if(!u&&!v)continue;let uu=BigInt(u)*Dpow[R-rank[h]],vv=BigInt(v)*Dpow[R-rank[h]];for(let [l,m,c]of subs[h]){let t=c*powers[m];if(!t)continue;if(u)lx[l]+=t*uu;if(v)ly[l]+=(rank[m]%2?-t:t)*vv}}
 let z=0n;for(let i=0;i<K;i++)if(lx[i]&&ly[i])z+=F[i]*Dpow[2*rank[i]]*lx[i]*ly[i];return [d.reduce((s,x)=>s+x*x,0n),z]}
 for(let x of reps){rows++;for(let [y,h]of edges[x]){let [e,z]=transfer(x,y),v=BigInt(weights[x]*h)*z;groups.set(String(e),(groups.get(String(e))??0n)+v);dir+=weights[x]}}
 groups.set('0',(groups.get('0')??0n)+Dpow[2*R-2]*localH);
 const P=10n**35n,den=2n*D*D,floor=(x,y)=>x/y-(x<0n&&x%y?1n:0n),ceil=(x,y)=>-floor(-x,y);
 function exp(e,N){if(e<0n||e>=den)throw Error('alternating remainder');let a=1n,b=1n;for(let k=N;k>=1;k--){let d=den*BigInt(k);a=d*b-e*a;b*=d}return [floor(a*P,b),ceil(a*P,b)]}
 let lo=0n,hi=0n;for(let [e,v]of groups){let l=exp(BigInt(e),61)[0],h=exp(BigInt(e),60)[1];if(v>=0){lo+=v*l;hi+=v*h}else{lo+=v*h;hi+=v*l}}
 let d=Dpow[2*R]*P*norm,S=10n**12n;return {interval:[String(floor(lo*S,d)),String(ceil(hi*S,d))],R,K,norm:String(norm),hdiag:String(localH),ham:[String(lo),String(hi)],denom:String(d),groups:[...groups].map(([k,v])=>[k,String(v)]),electronicRows:rows,localRows:N,expandedDirectedEdges:dir}
}


function p12ProjectedResidual(B,Q){
 const {N,K,rank,f,subs,lad,occM,tuples,alpha,occ,edges,reps,weights}=B,q=Q.q;
 let norm=0,H=0,rows=[];
 for(let x of reps){
  let a=alpha[x],n=occ[x],off=x*K,z=a.map((v,i)=>v/1000-n[i]),E=a.reduce((s,v,i)=>s+v*v/1e6-2*n[i]*v/1000,0),y=new Float64Array(K),w=weights[x];
  for(let k=0;k<K;k++){y[k]=(E+rank[k])*q[off+k];norm+=w*f[k]*q[off+k]**2}
  for(let h=0;h<K;h++)for(let [l,i]of lad[h]){y[h]+=z[i]*q[off+l];y[l]+=z[i]*occM[h][i]*q[off+h]}
  for(let [j,h]of edges[x]){
   let d=alpha[j].map((v,i)=>(v-a[i])/1000),p=tuples.map(t=>t.reduce((s,i)=>s*d[i],1)),lower=new Float64Array(K),off2=j*K;
   for(let m=0;m<K;m++){let v=q[off2+m];if(!v)continue;for(let [l,k,c]of subs[m]){let h=(rank[k]%2?-1:1)*p[k]*Number(c);if(h)lower[l]+=v*h}}
   let fac=h*Math.exp(-d.reduce((s,v)=>s+v*v,0)/2);
   for(let m=0;m<K;m++){let v=0;for(let [l,k]of subs[m])v+=lower[l]*p[k]/f[k];y[m]+=fac*v}
  }
  for(let k=0;k<K;k++)H+=w*f[k]*q[off+k]*y[k];rows.push({x,y})
 }
 let E=H/norm,R=0,zero=0,r4=0,zero4=0;for(let {x,y}of rows){let w=weights[x],off=x*K;for(let k=0;k<K;k++){let r=w*f[k]*(y[k]-E*q[off+k])**2/norm;R+=r;if(!q[off+k])zero+=r;if(rank[k]===4){r4+=r;if(!q[off+k])zero4+=r}}}
 return {E,projectedResidual2:R,zeroCoefficientResidual2:zero,rank4Residual2:r4,zeroRank4Residual2:zero4,norm}
}
function p12Covariance(B){
 let {N,tx,ts,swap,edges,occ,alpha}=B,checks=0,local=0;
 for(let x=0;x<N;x++){
  for(let i=0;i<12;i++){if(occ[tx[x]][(i+1)%12]!==occ[x][i]||alpha[tx[x]][(i+1)%12]!==alpha[x][i]||occ[swap[x]][i]!==occ[x][i]||alpha[swap[x]][i]!==alpha[x][i])throw Error('profile covariance');local+=4}
  for(let [y,h]of edges[x]){if(!edges[tx[x]].some(([z,k])=>z===tx[y]&&k===h*ts[x]*ts[y])||!edges[swap[x]].some(([z,k])=>z===swap[y]&&k===h))throw Error('H covariance');checks+=2}
 }
 return {electronicDirectedGeneratorChecks:checks,localCoordinateChecks:local}
}
const B=p12Base(4);assert.deepEqual(p12Covariance(B),expected.projected.covariance);let old=null,rows=[];
for(let key of ['warm','iter']){let a=mf.trials[key],parts=a.chunks.map(x=>{let b=read(x.file);assert.equal(b.length,x.chars);assert.equal(blobSha(b),x.sha);return b.toString('ascii')});let s=parts.join('');assert.equal(sha(s),a.base64SHA256);let {out:q,bytes}=p12Decode(s,a.canonical);assert.equal(bytes,a.bytes);assert.equal(sha(JSON.stringify(Array.from(q,String))),a.canonicalJSONSHA256);let supp=null;if(old){let both=0,oldOnly=0,newOnly=0;for(let i=0;i<q.length;i++){if(old[i]&&q[i])both++;else if(old[i])oldOnly++;else if(q[i])newOnly++}supp={both,oldOnly,newOnly}}old=q;let Q=p12Expand(B,q),r=p12Exact(B,Q),row={key,hash:a.base64SHA256,qhash:a.canonicalJSONSHA256,bytes,summary:Q.summary,supp,receipt:r};assert.deepEqual(row,expected.trials.find(x=>x.key===key));rows.push(row);console.log(JSON.stringify(row));if(process.argv.includes('--projected'))console.log(JSON.stringify({key,projected:p12ProjectedResidual(B,Q)}))}
let [L0,U0]=mf.prior.trialInterval.map(BigInt),[L1,U1]=rows[0].receipt.interval.map(BigInt),[L2,U2]=rows[1].receipt.interval.map(BigInt),N=-10770000000000n,edge=-10775000000000n,gate=2000000000n,oldL=-12000000000000n,S2=-10440000000000n;
let x={warmTrueGain:[L0-U1,U0-L1],iterTrueGain:[L1-U2,U1-L2],totalTrueGain:[L0-U2,U0-L2],warmEndpointGain:U0-U1,iterEndpointGain:U1-U2,totalEndpointGain:U0-U2,optionalGateDeficit:[gate-(U1-L2),gate-(L1-U2)],optionalEndpointDeficit:gate-(U1-U2),warmVsNominal:N-U1,finalVsNominal:N-U2,warmVsRoundingEdge:edge-U1,finalVsRoundingEdge:edge-U2,width:U2-oldL,S2Separation:S2-U2};let rr=Object.fromEntries(Object.entries(x).map(([k,v])=>[k,Array.isArray(v)?v.map(String):String(v)]));assert.deepEqual(rr,expected.scalar);console.log(JSON.stringify(rr));
