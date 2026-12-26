function check(){
const N=32,L=8,idx=(x,y)=>((x+8)%8)+8*((y+8)%8),A=i=>((i%8+Math.floor(i/8))%2===0),bonds=[];for(let y=0;y<8;y++)for(let x=0;x<8;x++)for(let [dx,dy] of [[1,0],[0,1]])bonds.push([idx(x,y),idx(x+dx,y+dy)]);
if(new Set(bonds.map(([a,b])=>[a,b].sort((x,y)=>x-y).join(','))).size!==128)throw Error("edges");
let configs=[];for(let n=12;n<=20;n++){let m=Array.from({length:64},(_,i)=>A(i)===(i%8<4)?1:0);
if(n>16){for(let k=0;k<n-16;k++){m[idx(4,2*k)]^=1;m[idx(4,2*k+1)]^=1}}else if(n<16){for(let k=0;k<16-n;k++){m[idx(3,2*k)]^=1;m[idx(3,2*k+1)]^=1}}
let particle=m.reduce((s,v)=>s+v,0),charge=m.reduce((s,v,i)=>s+v*Number(A(i)),0),pairs=bonds.reduce((s,[a,b])=>s+m[a]*m[b],0);if(particle!==32||charge!==n)throw Error("charge");
configs.push({n,mask:m.map(String).join(''),pairs,V:2*pairs})}
const choose=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r};
// Exact cos terms encoded a+b sqrt2 over denominator 2, epsilon=2(cos x+cos y).
let cs=[[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1],[0,0],[0,1]],absA=0,absB=0;
const sign=(a,b)=>a===0?Math.sign(b):b===0?Math.sign(a):Math.sign(a)===Math.sign(b)?Math.sign(a):a*a>2*b*b?Math.sign(a):Math.sign(b);
for(let j=0;j<8;j++)for(let k=0;k<8;k++){let a=cs[j][0]+cs[k][0],b=cs[j][1]+cs[k][1],s=sign(a,b);absA+=s*a;absB+=s*b}if(absA!==56||absB!==32)throw Error("spectrum");
// Sum singular values 28+16sqrt2 > 506274/10000.
const singNumer=506274n,singDen=10000n;if(!(singNumer-28n*singDen>0n&&(singNumer-28n*singDen)**2n<2n*(16n*singDen)**2n))throw Error("sqrt");
let tested=[];for(let lo=12;lo<=16;lo++)for(let hi=16;hi<=20;hi++){if(hi-lo<1)continue;let norm=0n,diag=0n,cross=0n;
for(let n=lo;n<=hi;n++){norm+=choose(32,n);diag+=BigInt(configs[n-12].V)*choose(32,n);if(n<hi)cross+=choose(32,n)*BigInt(32-n)}
let numer=diag*16n*singDen-cross*singNumer,den=16n*singDen*norm,pass=numer*300000n<den*(-91807n*64n);tested.push({lo,hi,numer:String(numer),den:String(den),value:Number(numer)/Number(den)/64,belowActive:pass})}
return {configs,singularSum:[28,16],singLower:[String(singNumer),String(singDen)],tested};
}
function compiler(){
 const assert=(x,m)=>{if(!x)throw Error(m)},N=64,M=32,xy=i=>[i%8,i>>3],id=(x,y)=>((x%8+8)%8)+8*((y%8+8)%8),add=(i,j)=>id(i%8+j%8,(i>>3)+(j>>3)),sub=(i,j)=>id(i%8-j%8,(i>>3)-(j>>3));
 const cs=[[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1],[0,0],[0,1]],sine=[[0,0],[0,1],[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1]];
 const gamma=k=>[cs[k%8][0]+cs[k>>3][0],cs[k%8][1]+cs[k>>3][1]]; // actual gamma=2(cos x + cos y)
 let D=Array.from({length:64},()=>[]),G=Array.from({length:64},()=>[]),pair=new Map();
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
 if(i<j){let K=add(i,j);pair.set(i*N+j,[K,D[K].length]);D[K].push([i,j])}G[sub(i,j)].push([i,j]);
 }
 const dvar=(i,j,k,l)=>{if(i===j||k===l)return null;let sign=(i<j?1:-1)*(k<l?1:-1),p=pair.get(Math.min(i,j)*N+Math.max(i,j)),q=pair.get(Math.min(k,l)*N+Math.max(k,l));if(p[0]!==q[0])return null;let [a,b]=[p[1],q[1]].sort((a,b)=>a-b);return [`D:${p[0]}:${a}:${b}`,sign]};
 // Key canonical real symmetric dual variable; normal order creators ascending, annihilators descending.
 const diag=i=>`g:${i}`;
 function norm(word){
 let out=new Map();
 function rec(w,m){
 for(let i=0;i<w.length-1;i++){let a=w[i],b=w[i+1];if(a<0&&b>0){let copy=w.slice();copy[i]=b;copy[i+1]=a;rec(copy,-m);if(-a===b)rec(w.slice(0,i).concat(w.slice(i+2)),m);return}}
 let pos=w.filter(x=>x>0),neg=w.filter(x=>x<0);if(new Set(pos).size!==pos.length||new Set(neg).size!==neg.length)return;
 for(let arr of [pos,neg])for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++)if(arr[i]>arr[j])m=-m;
 pos.sort((a,b)=>a-b);neg.sort((a,b)=>a-b);
 let k;if(pos.length===0)k="1";else if(pos.length===1){if(pos[0]!==-neg[0])return;k=diag(pos[0]-1)}
 else if(pos.length===2){let t=dvar(pos[0]-1,pos[1]-1,-neg[1]-1,-neg[0]-1);if(!t)return;k=t[0];m*=t[1]}
 else throw Error("degree");
 out.set(k,(out.get(k)||0)+m);
 }
 rec(word,1);return [...out.entries()].filter(x=>x[1]).sort((a,b)=>a[0].localeCompare(b[0]));
 }
 const c=i=>i+1,a=i=>-i-1;
 const canonical=arr=>{let out=new Map();for(let [k,v] of arr.filter(Boolean))out.set(k,(out.get(k)||0)+v);return [...out.entries()].filter(x=>x[1]).sort((a,b)=>a[0].localeCompare(b[0]))};
 const qentry=(i,j,k,l)=>canonical([dvar(i,j,k,l),...(i===k&&j===l?[["1",1],[diag(i),-1],[diag(j),-1]]:[])]);
 const gentry=(i,j,k,l)=>{let t=dvar(j,k,l,i);if(t)t[1]=-t[1];return canonical([t,i===k&&j===l?[diag(j),1]:null])};
 let qchecks=0,gchecks=0,dchecks=0,energyNonzero=0,energy=[],fourierChecks=0;
 const rr=(a,b)=>[a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],minus=(a,b)=>[a[0]-b[0],a[1]-b[1]];
 function wickPair(i,j,k,l){let re=[0,0],im=[0,0];for(let dir=0;dir<2;dir++){let label=x=>dir?x>>3:x%8;let A=minus(cs[label(j)],cs[label(i)]),B=minus(sine[label(j)],sine[label(i)]),C=minus(cs[label(l)],cs[label(k)]),D=minus(sine[label(l)],sine[label(k)]);re=plus(re,plus(rr(A,C),rr(B,D)));im=plus(im,minus(rr(A,D),rr(B,C)))}return {re,im}}
 for(let K=0;K<64;K++)for(let x=0;x<D[K].length;x++)for(let y=0;y<=x;y++){
 let [i,j]=D[K][x],[k,l]=D[K][y];let v=dvar(i,j,k,l),actual=norm([c(i),c(j),a(l),a(k)]);assert(JSON.stringify(actual)===JSON.stringify([v]),"D normal order");dchecks++;
 let q=qentry(i,j,k,l);assert(JSON.stringify(q)===JSON.stringify(norm([a(j),a(i),c(k),c(l)])),"Q normal order");qchecks++;
 let g1=gamma(sub(i,k)),g2=gamma(sub(i,l));let vv=wickPair(i,j,k,l);assert(vv.im.every(x=>x===0)&&vv.re.every((x,z)=>x===4*(g1[z]-g2[z])),"pair Fourier offdiag");fourierChecks++;let f=x===y?1:2,qcoef=[2*f*(g1[0]-g2[0]),2*f*(g1[1]-g2[1])];if(qcoef[0]||qcoef[1]){energy.push([v[0],qcoef]);energyNonzero++}
 }
 for(let K=0;K<64;K++)for(let x=0;x<G[K].length;x++)for(let y=0;y<=x;y++){
 let [i,j]=G[K][x],[k,l]=G[K][y];assert(JSON.stringify(gentry(i,j,k,l))===JSON.stringify(norm([c(j),a(i),c(k),a(l)])),"G normal order");gchecks++;
 }
 // Number-contraction constraints: sum_j D_ij,ij = (M−1)g_i. 
 const contractions=Array.from({length:N},(_,i)=>canonical([...[...Array(N).keys()].filter(j=>j!==i).map(j=>dvar(i,j,i,j)),[diag(i),-(M-1)]]));
 assert(contractions.every(x=>x.length===64),"contraction count");
 let checks=[];
 for(let trial=0;trial<6;trial++){
 let occ=new Set(Array.from({length:64},(_,i)=>i).sort((a,b)=>((a*17+trial*29)%67)-((b*17+trial*29)%67)).slice(0,32));
 if(trial===3)occ=new Set(Array.from({length:32},(_,i)=>i*2));
 if(trial===4)occ=new Set(Array.from({length:64},(_,i)=>i).sort((i,j)=>{let a=gamma(j)[0]-gamma(i)[0],b=gamma(j)[1]-gamma(i)[1];return a===0?Math.sign(b):b===0?Math.sign(a):Math.sign(a)===Math.sign(b)?Math.sign(a):a*a>2*b*b?Math.sign(a):Math.sign(b)}).slice(0,32));
 if(trial===5)occ=new Set(Array.from({length:64},(_,i)=>i).filter(i=>i%8<4));
 const val=k=>{if(k==="1")return 1;if(k.startsWith("g:"))return Number(occ.has(Number(k.split(":")[1])));let [,K,x,y]=k.split(":").map((v,i)=>i?Number(v):v);return Number(x===y&&D[K][x].every(i=>occ.has(i)))};
 const evalForm=v=>v.reduce((s,[k,c])=>s+val(k)*c,0);
 assert(contractions.every(x=>evalForm(x)===0),"contraction determinant");
 // D and Q must be diagonal 0/1; G at zero transfer is rank-one occupancy and other transfers diagonal.
 for(let K=0;K<64;K++){for(let x=0;x<D[K].length;x++)for(let y=0;y<=x;y++){let [i,j]=D[K][x],[k,l]=D[K][y];let expected=Number(x===y&&!occ.has(i)&&!occ.has(j));assert(evalForm(qentry(i,j,k,l))===expected,"Q det")};for(let x=0;x<64;x++)for(let y=0;y<=x;y++){let [i,j]=G[K][x],[k,l]=G[K][y];let expected=K===0?Number(occ.has(i)&&occ.has(k)):Number(x===y&&!occ.has(i)&&occ.has(j));assert(evalForm(gentry(i,j,k,l))===expected,"G det")}}
 let pot=[0,0];for(let [k,[a,b]] of energy){let v=val(k);pot[0]+=a*v;pot[1]+=b*v}
 // Independent Wick from real-space density: 128 bonds, 64 x and 64 y;
 // G displacement numerator over 128 is sum cos/sin table. V=2.
 // 64*(2*1/4)*2 -128*(|gx|²+|gy|²) =
 // [64*128 -(sum squares)]/128, compare to momentum potential numerator/64.
 let ss=[0,0];for(let shift of [0,1]){let r=[0,0],im=[0,0];for(let k of occ){let x=shift?k>>3:k%8;r[0]+=cs[x][0];r[1]+=cs[x][1];im[0]+=sine[x][0];im[1]+=sine[x][1]}for(let [a,b] of [r,im]){ss[0]+=a*a+2*b*b;ss[1]+=2*a*b}}
 assert(2*pot[0]===8192-ss[0]&&2*pot[1]===-ss[1],"Wick energy");
 checks.push({trial,particleCount:occ.size,potentialNumeratorQsqrt2Over64:pot});
 }
 return {geometry:{N,M},Ddimensions:D.map(x=>x.length),Gdimensions:G.map(x=>x.length),Dcount:pair.size,Dentries:dchecks,Qentries:qchecks,Gentries:gchecks,energyNonzero,fourierChecks,contractions:contractions.length,checkedDeterminants:checks,
 // Actual coefficients; emitted on requested solver export, not a solve.
 export:()=>({D,G,energy,kinetic:Array.from({length:64},(_,i)=>[diag(i),gamma(i).map(x=>-x)]),contractions,qentry,gentry,dvar})}
}

const fs=require('fs');
const obstruction=check(),compile=compiler(),emit=compile.export;
delete compile.export;
if(process.argv.length===3&&process.argv[2]==='--emit'){
 let e=emit();const write=x=>fs.writeSync(1,JSON.stringify(x)+'\n');
 write({type:'header',geometry:compile.geometry,summary:compile,energy:{interactionNumerator:e.energy,denominator:64,kinetic:e.kinetic,coefficients:'a+b*sqrt(2)'},contractions:e.contractions,number:{sum:32,gammaBounds:[0,1]}});
 for(let K=0;K<64;K++)for(let x=0;x<e.D[K].length;x++)for(let y=0;y<=x;y++){
 let [i,j]=e.D[K][x],[k,l]=e.D[K][y];write({type:'D/Q',K,x,y,D:[e.dvar(i,j,k,l)],Q:e.qentry(i,j,k,l)});
 }
 for(let K=0;K<64;K++)for(let x=0;x<64;x++)for(let y=0;y<=x;y++){
 let [i,j]=e.G[K][x],[k,l]=e.G[K][y];write({type:'G',K,x,y,G:e.gentry(i,j,k,l)});
 }
}else if(process.argv.length===2) console.log(JSON.stringify({obstruction,compiler:compile},null,2));else throw Error('usage node checker.js [--emit]');
