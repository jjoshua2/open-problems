function altSetup(){
 const C=[2,1,-1,-2,-1,1],B=2**18,bs=Array.from({length:36},(_,i)=>2**i),mod=x=>(x+12)%6,px=i=>i%6,py=i=>i/6|0,add=(i,j)=>mod(px(i)+px(j))+6*mod(py(i)+py(j)),F=(i,j=0)=>C[mod(px(i)-px(j))]+C[mod(py(i)-py(j))],pc=new Uint8Array(B);
 for(let i=1;i<B;i++)pc[i]=pc[i>>1]+(i&1);
 const has=(m,i)=>i<18?((m%B)&bs[i])!==0:((m/B|0)&bs[i-18])!==0, below=(m,i)=>i<=18?pc[(m%B)&(bs[i]-1)]:pc[m%B]+pc[(m/B|0)&(bs[i-18]-1)];
 let pairs=Array.from({length:36},()=>[]),channels=Array.from({length:1296},()=>[]);
 for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs[add(i,j)].push([i,j]);
 for(let group of pairs)for(let [i,j]of group)for(let [c,d]of group){if(i===c&&j===d)continue;let w=F(c,i)-F(d,i);if(w)channels[i*36+j].push([c,d,w,bs[c]+bs[d]])}
 function modes(m){let a=[];for(let i=0;i<36;i++)if(has(m,i))a.push(i);return a}
 function diag(m,a=modes(m)){let v=0,p=0;for(let i of a)v-=36*F(i);for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)p+=4-F(a[i],a[j]);return v+p}
 function check(a){if(a.length!==13||a.reduce(add,0)!==0)throw Error('sector')}
 function walk(m,a,fn,gate=()=>true){for(let x=0;x<a.length;x++)for(let y=x+1;y<a.length;y++){let i=a[x],j=a[y],r=m-bs[i]-bs[j];for(let [c,d,w,b]of channels[i*36+j]){let t=r+b;if(!gate(t)||has(r,c)||has(r,d))continue;
 // literal CAR annihilate i then j; create d then c
 let sign=below(m,i)+below(m-bs[i],j)+below(r,d)+below(r+bs[d],c);fn(t,sign&1?-w:w)}}}
 return{modes,diag,check,walk}}

function run(tr,sel,seed,fit){let s=altSetup(),N=BigInt(seed.N),H=BigInt(seed.H),T=10n**12n,E=BigInt(fit.U),c=fit.q.map(BigInt),map=new Map(tr),masks=[],q=[],rows=new Map,ab=x=>x<0n?-x:x,max=(a,b)=>a>b?a:b,round=(a,b)=>{let z=ab(a),v=(2n*z+b)/(2n*b);return a<0n?-v:v},seedN=0n,seedH=0n,seedK=0n,seedEdges=0,internal=[];for(let [m,v]of tr){let a=s.modes(m);s.check(a);let d=s.diag(m,a),h=d*v;s.walk(m,a,(t,w)=>{let x=map.get(t);if(x!==undefined){seedEdges++;h+=w*x;if(!Number.isSafeInteger(h))throw Error('seed safe')}});let z=BigInt(v),hh=BigInt(h),den=max(36n*N,BigInt(d)*N-H),r=round(H*z-N*hh,den);seedN+=z*z;seedH+=z*hh;seedK+=hh*hh;rows.set(m,masks.length);masks.push(m);q.push(c[0]*z+c[1]*r);internal.push(String(r))}
if(seedN!==N||seedH!==H||seedK!==BigInt(seed.K)||seedEdges!==5085982)throw Error('seed');
for(let [m,r,dn]of sel){if(rows.has(m))throw Error('overlap');let a=round(-BigInt(r),36n),b=round(-BigInt(r)*N,BigInt(dn));rows.set(m,masks.length);masks.push(m);q.push(c[2]*a+c[3]*b)}
if(masks.length!==101571||tr.length!==68803||sel.length!==32768)throw Error('scope');
let diag=[],kin=[],C=[2,1,-1,-2,-1,1],Fk=i=>C[i%6]+C[i/6|0],Kmin=Array.from({length:36},(_,i)=>-Fk(i)).sort((a,b)=>a-b).slice(0,13).reduce((a,b)=>a+b,0),hh=[],edge=0,NN=0n,HH=0n,rr=[];for(let [i,m]of masks.entries()){let a=s.modes(m);s.check(a);let d=s.diag(m,a),k=-a.reduce((z,j)=>z+Fk(j),0);if(k<Kmin)throw Error('kinetic min');diag.push(d);kin.push(k);let h=BigInt(d)*q[i];s.walk(m,a,(t,w)=>{let j=rows.get(t);if(j!==undefined){h+=BigInt(w)*q[j];edge++}});hh.push(h);NN+=q[i]*q[i];HH+=q[i]*h;rr.push(36n*E*q[i]-T*h)}
if(String(NN)!==fit.N||String(HH)!==fit.H||edge!==7973020)throw Error('current q '+NN+' '+HH+' '+edge);
let den=[masks.map(()=>1n),kin.map(k=>BigInt(1+k-Kmin)),diag.map(d=>max(36n*T,BigInt(d)*T-36n*E))],v=den.map(d=>{let im=0;for(let i=1;i<rr.length;i++)if(ab(rr[i])*d[im]>ab(rr[im])*d[i])im=i;let n=ab(rr[im]);if(n===0n)throw Error('zero residual');return rr.map((r,i)=>round(r*d[im]*T,d[i]*n))}),G=v.map(()=>[NN,0n,0n]),A=v.map(()=>[HH,0n,0n]),maxV=v.map(x=>x.map(ab).reduce(max)),nz=v.map(x=>x.filter(y=>y).length),edge2=0;
for(let [i,m]of masks.entries()){let d=BigInt(diag[i]);for(let k=0;k<3;k++){let z=v[k][i];G[k][1]+=q[i]*z;G[k][2]+=z*z;A[k][1]+=hh[i]*z;A[k][2]+=d*z*z}
let a=s.modes(m);s.walk(m,a,(t,w)=>{let j=rows.get(t);if(j===undefined)return;edge2++;if(j<=i)return;for(let k=0;k<3;k++)A[k][2]+=2n*BigInt(w)*v[k][i]*v[k][j]})}
if(edge2!==edge)throw Error('edge replay');
let F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),Cceil=(a,b)=>-F(-a,b);
function fit2(g,h){let [a,b,c]=g.map(Number),[d,e,f]=h.map(Number),s=b/a,u=c-b*b/a;if(!(u>0))throw Error('Gram');let E0=d/(36*a),beta=(e-s*d)/(36*Math.sqrt(a*u)),mu=(f-2*s*e+s*s*d)/(36*u),l=(E0+mu)/2-Math.hypot((E0-mu)/2,beta),y=-beta/(mu-l),x=[1/Math.sqrt(a)-y*s/Math.sqrt(u),y/Math.sqrt(u)],mx=Math.max(...x.map(Math.abs));let z=x.map(v=>BigInt(Math.round(v/mx*1e15)));let comb=M=>z[0]*z[0]*M[0]+2n*z[0]*z[1]*M[1]+z[1]*z[1]*M[2],N=comb(g),H=comb(h);if(N<=0n||g[0]*g[2]<=g[1]*g[1])throw Error('norm/Gram');return{q:z.map(String),N:String(N),H:String(H),ticks:[String(F(H*T,36n*N)),String(Cceil(H*T,36n*N))],numeric:l,matrixG:g.map(String),matrixH:h.map(String)}}
let out=G.map((g,k)=>({arm:['ordinary','kinetic','Jacobi'][k],...fit2(g,A[k]),max:String(maxV[k]),nonzero:nz[k]}));return{seedN:String(seedN),seedH:String(seedH),seedK:String(seedK),seedEdges,oldN:String(NN),oldH:String(HH),edges:[edge,edge2],rank:masks.length,Kmin,deltaMin:Math.min(...kin.map(x=>x-Kmin)),deltaMax:Math.max(...kin.map(x=>x-Kmin)),out,maxResidual:String(rr.map(ab).reduce(max)),residualZero:rr.filter(x=>!x).length}
}return run;