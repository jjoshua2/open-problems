
function altGeometry(holeCount){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},edges=[];
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++){let x=a>>1,y=b>>1,u=a%2,v=b%2;if(x===y&&u!==v)edges.push([a,b,2,1]);else if(u===v&&(y-x===1||y-x===5))edges.push([a,b,u===0?2:1,y-x===5?-1:1]);}
const states=[],index=new Map(),full=4095;
for(let h=0;h<(holeCount?12:1);h++)for(let u=0;u<=full;u++)if(pc(u)===6&&(!holeCount||!(u>>h&1))){let d=full^u^(holeCount?1<<h:0),f=0;for(let j=0;j<12;j++){if(u>>j&1)f|=1<<(2*j);if(d>>j&1)f|=1<<(2*j+1)}index.set(f,states.length);states.push({h:holeCount?h:-1,u,d,f})}
function op(f,j,create){let bit=1<<j;if(Boolean(f&bit)===create)return null;return [f^bit,pc(f&(bit-1))%2?-1:1]}
function seq(f,ops){let s=1;for(let [j,c] of ops){let v=op(f,j,c);if(!v)return null;[f]=v;s*=v[1]}return [f,s]}
const columns=states.map(({h,f,u,d},k)=>{let z=new Map,add=(j,v)=>{if(j===undefined)throw Error("sector closure");z.set(j,(z.get(j)||0)+v)},diag=holeCount&&h%2===1?-5:0;
for(let [a,b,w,t] of edges){let aa=(u>>a&1)-(d>>a&1),bb=(u>>b&1)-(d>>b&1);if(aa&&bb&&aa===-bb){diag-=w;let c=aa>0?0:1,d1=1-c;let r=seq(f,[[2*b+d1,false],[2*b+c,true],[2*a+c,false],[2*a+d1,true]]);add(index.get(r[0]),w*r[1]);}else if((aa===0)!==(bb===0)){let src=aa?a:b,dst=aa?b:a,c=(aa||bb)>0?0:1,r=seq(f,[[2*src+c,false],[2*dst+c,true]]);add(index.get(r[0]),-4*w*t*r[1]);}}
add(k,diag);return z});
let N=states.length;for(let i=0;i<N;i++)for(let [j,v] of columns[i])if(columns[j].get(i)!==v)throw Error("Hermitian");
const trans=states.map(({f})=>{let j=[],sgn=1;for(let i=0;i<24;i++)if(f>>i&1){let v=(i+4)%24;if(i>=20)sgn*=-1;for(let a of j)if(a>v)sgn*=-1;j.push(v)}return [index.get(j.reduce((s,i)=>s|(1<<i),0)),sgn]});
return {states,index,columns,trans,edges};}
function orbit(){let {states,columns,trans,edges}=altGeometry(1),N=states.length,M=N/6,rep=new Int32Array(N).fill(-1),power=new Int8Array(N),phase=new Int8Array(N);for(let a=0;a<M;a++){let k=a,s=1;for(let r=0;r<6;r++){if(rep[k]>=0)throw Error("orbit overlap");rep[k]=a;power[k]=r;phase[k]=s;let t=trans[k];k=t[0];s*=t[1]}if(k!==a||s!==-1)throw Error("T6")}
let comm=0;for(let i=0;i<N;i++){let [k,s]=trans[i],a=columns[i],b=columns[k];if(a.size!==b.size)throw Error("nnz");for(let [j,v]of a){let [l,t]=trans[j];if(b.get(l)!==v*s*t)throw Error("comm")}comm++}
return {N,M,Q:N/12,rep,power,phase,columns,comm,edges};}

function certify(shift8quarter=195.5){let {N,M,Q,rep,power,phase,columns,comm}=orbit();const col=k=>columns[k];const phases=[[2,0,0,0],[0,1,1,0],[1,0,0,1],[0,0,2,0],[-1,0,0,1],[0,-1,1,0],[-2,0,0,0],[0,-1,-1,0],[-1,0,0,-1],[0,0,-2,0],[1,0,0,-1],[0,1,-1,0]];
// phase table 2exp(i*pi*r/6) columns r0, sqrt coeff, i0, i sqrt coeff.
const D=2**20,sd=1816186; // verified below and replaced by exact integer bracket if necessary
let sr=1816186;if(BigInt(sr)**2n>3n*BigInt(D)**2n||BigInt(sr+1)**2n<=3n*BigInt(D)**2n)throw Error('sqrt bracket');
let result=[];
for(let kk of [1,3,5]){
const ar=new Int16Array(M*M),br=new Int16Array(M*M),ai=new Int16Array(M*M),bi=new Int16Array(M*M);
for(let a=0;a<M;a++)for(let[j,v]of col(a)){let b=rep[j],r=power[j],p=phases[(kk*r)%12],i=b*M+a;ar[i]+=v*phase[j]*p[0];br[i]+=v*phase[j]*p[1];ai[i]+=v*phase[j]*p[2];bi[i]+=v*phase[j]*p[3]}
let nr=0,maxErr=0;for(let i=0;i<M;i++){let e=0;for(let j=0;j<M;j++){let p=i*M+j,q=j*M+i;if(ar[p]!==ar[q]||br[p]!==br[q]||ai[p]!==-ai[q]||bi[p]!==-bi[q])throw Error('Hermitian');if(ar[p]||br[p]||ai[p]||bi[p])nr++;e+=Math.abs(br[p])+Math.abs(bi[p])}maxErr=Math.max(maxErr,e)}
// Exact rational middle matrix H8 approx with sqrt3=sr/D, +shift8quarter/4, reduce factor by 1/32 for residual margin.
const xr=new Float64Array(M*M),xi=new Float64Array(M*M),scale=131072,gramD=scale*scale,phaseD=2*D;if(gramD%phaseD)throw Error('scale');
let min=Infinity;
for(let i=0;i<M;i++){let ii=i*M;
 for(let j=0;j<=i;j++){let jj=j*M,p=ii+j,r=(ar[p]*D+br[p]*sr)/phaseD+(i===j?shift8quarter/4-1/32:0),s=(ai[p]*D+bi[p]*sr)/phaseD;
 for(let k=0;k<j;k++){let a=xr[ii+k],b=xi[ii+k],c=xr[jj+k],d=xi[jj+k];r-=a*c+b*d;s-=b*c-a*d;}
 if(i===j){if(!(r>0)||!Number.isFinite(r))return {status:'nonpositive-proposal',kk,i,r,completed:result};min=Math.min(min,r);xr[p]=Math.sqrt(r);xi[p]=0;}else{xr[p]=r/xr[jj+j];xi[p]=s/xr[jj+j];}
 }}
// Quantized factor entirely explicit integer; exact Gram residual by symmetric triangle products, binary64 integer sums guarded.
const qr=new Int32Array(M*M),qi=new Int32Array(M*M);let max=0;for(let i=0;i<qr.length;i++){let a=Math.round(scale*xr[i]),b=Math.round(scale*xi[i]);if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||Math.abs(a)>2**31-1||Math.abs(b)>2**31-1)throw Error('factor');qr[i]=a;qi[i]=b;max=Math.max(max,Math.abs(a),Math.abs(b))}if(2*max*max*M>2**52)throw Error('gram integer safety');
let dd=new Float64Array(M),off=new Float64Array(M);for(let i=0;i<M;i++){let ii=i*M;for(let j=0;j<=i;j++){let jj=j*M,p=ii+j,r=0,s=0;for(let k=j;k>=0;k--){let a=qr[ii+k],b=qi[ii+k],c=qr[jj+k],d=qi[jj+k];r+=a*c+b*d;s+=b*c-a*d}
let rr=(ar[p]*D+br[p]*sr)*(gramD/phaseD)+(i===j?shift8quarter*(gramD/4):0)-r,ss=(ai[p]*D+bi[p]*sr)*(gramD/phaseD)-s;if(!Number.isSafeInteger(rr)||!Number.isSafeInteger(ss))throw Error('residual');if(i===j){if(ss)throw Error('diagonal imaginary');dd[i]=rr}else{let v=Math.abs(rr)+Math.abs(ss);off[i]+=v;off[j]+=v;}}}
let margin=Infinity,row=-1;for(let i=0;i<M;i++){if(!Number.isSafeInteger(off[i]))throw Error('sum');let z=dd[i]-off[i]-maxErr*(gramD/phaseD);if(z<margin){margin=z;row=i}}
if(margin<=0)return{status:'nonpositive-residual',kk,margin,row,min,max,maxErr,completed:result};
result.push({kk,M,nr,minProposalPivot:min,maxFactor:max,maxErr,minResidual:margin,row,denominator:gramD,shift8quarter});
}
return {status:'PASS',N,M,Q,orbits:M,translations:comm,conjugate:[1,3,5],sqrtFloor:sr,sqrtDen:D,blocks:result};
}

// Call certify(195.5). Independent literal CAR graph, reverse integer Gram loop.
