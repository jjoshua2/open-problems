function certify(shift8quarter=195){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},rank=new Int32Array(1<<11).fill(-1),spin=[];for(let x=0;x<1<<11;x++)if(pc(x)===6){rank[x]=spin.length;spin.push(x)}const Q=spin.length,N=12*Q,M=2*Q,edges=[];for(let x=0;x<6;x++)for(let y=0;y<2;y++)edges.push([2*x+y,2*((x+1)%6)+y,y?1:2,x===5?-1:1]);for(let x=0;x<6;x++)edges.push([2*x,2*x+1,2,1]);
const slot=(h,i)=>i-(h<i?1:0),ins=(x,a,b)=>(x&((1<<a)-1))|((x>>a)<<(a+1))|(b<<a),del=(x,a)=>(x&((1<<a)-1))|((x>>(a+1))<<a),full=(h,s)=>ins(s,h,0),compress=(h,u)=>del(u,h);
const trans=k=>{let h=Math.floor(k/Q),s=spin[k%Q],n=full(h,s),v=((n<<2)&4095)|(n>>10),j=(h+2)%12;return [j*Q+rank[compress(j,v)],h>=10?-1:1]};
function col(k){let h=Math.floor(k/Q),x=spin[k%Q],out=new Map,diag=-(h%2?5:0);
const add=(i,v)=>out.set(i,(out.get(i)||0)+v);for(let[a,b,w,t]of edges){if(h===a||h===b){let j=h===a?b:a,src=slot(h,j),dst=slot(j,h),z=ins(del(x,src),dst,x>>src&1),sgn=(Math.abs(j-h)-1)%2?-1:1;add(j*Q+rank[z],-4*w*t*sgn)}else{let s=(1<<slot(h,a))|(1<<slot(h,b));if((x&s)&&((x&s)!==s)){diag-=w;add(h*Q+rank[x^s],w)}}}add(k,diag);return out;}
let rep=new Int32Array(N).fill(-1),power=new Int8Array(N),phase=new Int8Array(N);for(let a=0;a<M;a++){let k=a,s=1;for(let r=0;r<6;r++){if(rep[k]>=0)throw Error('overlap');rep[k]=a;power[k]=r;phase[k]=s;let [t,g]=trans(k);s*=g;k=t}if(k!==a||s!==-1)throw Error('T^6')};if(rep.some(x=>x<0)||phase.some(s=>s!==1))throw Error('cover');
let comm=0;for(let k=0;k<N;k++){let [tk,sgn]=trans(k),a=col(k),b=col(tk),z=new Map;for(let[j,v]of a){let [tj,t]=trans(j);z.set(tj,v*t*sgn)}if(a.size!==b.size||[...z].some(([j,v])=>b.get(j)!==v))throw Error('commuting '+k);comm++;}
const phases=[[2,0,0,0],[0,1,1,0],[1,0,0,1],[0,0,2,0],[-1,0,0,1],[0,-1,1,0],[-2,0,0,0],[0,-1,-1,0],[-1,0,0,-1],[0,0,-2,0],[1,0,0,-1],[0,1,-1,0]];
// phase table 2exp(i*pi*r/6) columns r0, sqrt coeff, i0, i sqrt coeff.
const D=2**20,sd=1816186; // verified below and replaced by exact integer bracket if necessary
let sr=Math.floor(Math.sqrt(3)*D);if(BigInt(sr)**2n>3n*BigInt(D)**2n||BigInt(sr+1)**2n<=3n*BigInt(D)**2n)throw Error('sqrt bracket');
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
let dd=new Float64Array(M),off=new Float64Array(M);for(let i=0;i<M;i++){let ii=i*M;for(let j=0;j<=i;j++){let jj=j*M,p=ii+j,r=0,s=0;for(let k=0;k<=j;k++){let a=qr[ii+k],b=qi[ii+k],c=qr[jj+k],d=qi[jj+k];r+=a*c+b*d;s+=b*c-a*d}
let rr=(ar[p]*D+br[p]*sr)*(gramD/phaseD)+(i===j?shift8quarter*(gramD/4):0)-r,ss=(ai[p]*D+bi[p]*sr)*(gramD/phaseD)-s;if(!Number.isSafeInteger(rr)||!Number.isSafeInteger(ss))throw Error('residual');if(i===j){if(ss)throw Error('diagonal imaginary');dd[i]=rr}else{let v=Math.abs(rr)+Math.abs(ss);off[i]+=v;off[j]+=v;}}}
let margin=Infinity,row=-1;for(let i=0;i<M;i++){if(!Number.isSafeInteger(off[i]))throw Error('sum');let z=dd[i]-off[i]-maxErr*(gramD/phaseD);if(z<margin){margin=z;row=i}}
if(margin<=0)return{status:'nonpositive-residual',kk,margin,row,min,max,maxErr,completed:result};
result.push({kk,M,nr,minProposalPivot:min,maxFactor:max,maxErr,minResidual:margin,row,denominator:gramD,shift8quarter});
}
return {status:'PASS',N,M,Q,orbits:M,translations:comm,conjugate:[1,3,5],sqrtFloor:sr,sqrtDen:D,blocks:result};
}
module.exports=certify;