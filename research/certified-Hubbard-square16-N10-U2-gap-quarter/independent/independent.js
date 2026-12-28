
function independent(archive){
const E40=-825,add=(a,b)=>(((Math.floor(a/4)+Math.floor(b/4))%4)*4+(a%4+b%4)%4),inv=a=>((4-Math.floor(a/4))%4)*4+(4-a%4)%4;
const phase=[1,0,-1,0],eps=Array.from({length:16},(_,k)=>-2*(phase[Math.floor(k/4)]+phase[k%4]));
const t=Array(65536).fill(0),kx=t.slice(),ky=t.slice(),num=t.slice(),sets=Array.from({length:17},()=>[]);sets[0].push(0);for(let w=1;w<65536;w++){let i=31-Math.clz32(w&-w),v=w^(1<<i);t[w]=t[v]+eps[i];kx[w]=(kx[v]+Math.floor(i/4))%4;ky[w]=(ky[v]+i%4)%4;num[w]=num[v]+1;sets[num[w]].push(w)}
const k=w=>4*kx[w]+ky[w],key=(u,d)=>65536*u+d;
let counts=[];for(let M=0;M<=2;M++){let nu=5+M,nd=5-M,r=Array.from({length:16},()=>({count:0,min:100,qmin:100,P:[]}));for(let u of sets[nu])for(let d of sets[nd]){let v=r[4*((kx[u]+kx[d])%4)+(ky[u]+ky[d])%4],z=t[u]+t[d];v.count++;if(z<v.min)v.min=z;if(40*z<E40)v.P.push([u,d,z]);else{if(40*z===E40)throw Error('tie');if(z<v.qmin)v.qmin=z}}counts.push(r)}
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),lcm=(a,b)=>a/gcd(a,b)*b;
function moves(w){let out=Array.from({length:16},()=>[]);for(let i=0;i<16;i++)if(w&(1<<i))for(let j=0;j<16;j++)if(i===j||!(w&(1<<j))){let z=i===j?w:w^(1<<i)^(1<<j),sign=1;for(let p=Math.min(i,j)+1;p<Math.max(i,j);p++)if(w&(1<<p))sign=-sign;out[add(j,inv(i))].push([z,sign])}return out}
const memo=new Map,mv=w=>{if(!memo.has(w))memo.set(w,moves(w));return memo.get(w)};
function action(u,d){let a=mv(u),b=mv(d),m=new Map,acts=0;for(let i=0;i<16;i++)for(let [v,s]of a[i])for(let [w,h]of b[inv(i)]){let id=key(v,w);m.set(id,(m.get(id)||0)+s*h);acts++}return {m,acts}}
function det(A){if(!A.length)return 1n;let z=0n;for(let j=0;j<A.length;j++)z+=BigInt(j%2?-1:1)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)));return z}
function minors(A){let piv=[];for(let n=1;n<=A.length;n++){let d=det(A.slice(0,n).map(r=>r.slice(0,n)));piv.push(String(d));if(d<=0n)return{pass:false,piv}}return{pass:true,piv}}
let rows=[],actions=0,fieldMatches=0;
for(let spin=0;spin<=2;spin++)for(let K=0;K<16;K++){let r=counts[spin][K],ref=archive.rows[spin*16+K],n=r.P.length,rec={M:spin,K,count:r.count,min:r.min,qmin:r.qmin,n,free:n===0,scalar:n===0,weighted:n===0};if(n){let pset=new Set(r.P.map(p=>p.join(',')));if(ref.P.length!==n||!ref.P.every(p=>pset.delete(p.join(',')))||pset.size)throw Error('P support');let P=ref.P; // only permute independently enumerated full P to compare author matrix order
let ids=new Map(P.map((p,i)=>[key(p[0],p[1]),i])),V=Array.from({length:n},()=>Array(n).fill(0n)),Q=new Map,acts=0;
for(let [i,p]of P.entries()){let x=action(p[0],p[1]);acts+=x.acts;for(let [w,s]of x.m){if(!s)continue;let a=Math.floor(w/65536),b=w%65536;if(add(k(a),k(b))!==K||num[a]!==5+spin||num[b]!==5-spin)throw Error('momentum and number');if(ids.has(w)){V[ids.get(w)][i]=BigInt(s);continue}let d=BigInt(40*(t[a]+t[b])-E40);if(d<=0n)throw Error('Q positive');if(!Q.has(w))Q.set(w,{den:d,v:Array(n).fill(0n)});Q.get(w).v[i]=BigInt(s)}}actions+=acts;
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(V[i][j]!==V[j][i]||(i===j&&V[i][j]!==BigInt((5+spin)*(5-spin))))throw Error('V symmetry');
let gap=BigInt(40*r.qmin-E40),alpha=R(gap,gap+80n*BigInt(5-spin)),denSc=320n*(gap+80n*BigInt(5-spin));
let scalar=V.map((v,i)=>v.map((z,j)=>A(M(R(z,8),alpha),i===j?R(40*P[i][2]-E40,40):R(0))));
let weighted=V.map((v,i)=>v.map((z,j)=>A(R(z,8),i===j?R(40*P[i][2]-E40,40):R(0)))),den=40n,links=0;for(let {den:d,v}of Q.values()){den=lcm(den,8n*d);links+=v.filter(x=>x!==0n).length;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(v[i]&&v[j])weighted[i][j]=S(weighted[i][j],R(5n*v[i]*v[j],8n*d))}
let integer=(A,den)=>A.map(row=>row.map(([a,b])=>{if(a*den%b!==0n)throw Error('scaling');return a*den/b})),AS=integer(scalar,denSc),B=integer(weighted,den),sm=minors(AS),wm=minors(B);
rec={...rec,scalar:sm.pass,weighted:wm.pass,acts,children:Q.size,links,denSc:String(denSc),den:String(den),scalarPiv:sm.piv,weightedPiv:wm.piv,P,V:V.map(r=>r.map(String)),B:B.map(r=>r.map(String))}
}for(let f of Object.keys(ref)){if(JSON.stringify(rec[f])!==JSON.stringify(ref[f]))throw Error('author mismatch '+spin+' '+K+' '+f);fieldMatches++}rows.push(rec)}
// Independently verify exact Fourier orthogonality and physical torus graph eigenmodes using i phases.
let ortho=0,graph=0;for(let p=0;p<16;p++)for(let q=0;q<16;q++){let z=[0,0,0,0];for(let r=0;r<16;r++){let d=(Math.floor(r/4)*(Math.floor(p/4)-Math.floor(q/4))+r%4*(p%4-q%4));z[(d%4+4)%4]++}if(z[0]-z[2]!==+(p===q)*16||z[1]-z[3]!==0)throw Error('Fourier');ortho++;let z2=[0,0,0,0],ex=(a,b)=>(Math.floor(a/4)*Math.floor(b/4)+a%4*(b%4))%4;for(let s of [1,3,4,12])z2[ex(p,add(q,s))]--;let k0=ex(p,q),ref=[0,0,0,0];ref[k0]=eps[p];if(z2[0]-z2[2]!==ref[0]-ref[2]||z2[1]-z2[3]!==ref[1]-ref[3])throw Error('graph');graph++}
let shell=eps.map((x,i)=>[x,i]).filter(([e])=>e<0).map(x=>x[1]);if(shell.length!==5)throw Error('shell');let w=shell.reduce((s,i)=>s|(1<<i),0),T0=2*t[w],K0=add(k(w),k(w)),H8=8*T0+25;if(T0!==-24||K0!==0||H8!==-167)throw Error('donor'); // Pauli S± annihilation because paired identical masks
let a=rows[0];if(a.n!==1||a.qmin*40<=E40||a.P[0][0]!==w||a.P[0][1]!==w)throw Error('unique P rank');
return{eps,actions,rows,fieldMatches,checks:{ortho,graph,donorMask:w,T0,K0,donorEnergyNumerator:H8,den:8,thresholdNumerator:E40,thresholdDen:40,groundP:1,M1:rows.slice(16,32).every(x=>x.weighted),M2:rows.slice(32).every(x=>x.free)}}
}

if(typeof require==='function'){let fs=require('fs');console.log(JSON.stringify(independent(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
