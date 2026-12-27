function constantsAndDilation(){
const A=10n**48n,D=10n**12n,check=(a,m)=>{if(!a)throw Error(m)},abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),Q=(a,b)=>{let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b,a[1]);
function at(n,N){let v=[0n,1n];for(let i=0;i<N;i++)v=add(v,Q(i%2?-1n:1n,BigInt(2*i+1)*n**BigInt(2*i+1)));return v}
let plq=add(mul(at(5n,50),16n),mul(at(239n,51),-4n)),puq=add(mul(at(5n,51),16n),mul(at(239n,50),-4n)),pl=F(A*plq[0],plq[1]),pu=C(A*puq[0],puq[1]);
function cubeFloor(x){let l=0n,h=10n*A;while(h-l>1n){let m=(h+l)/2n;if(m**3n<=x)l=m;else h=m}return l}
let ll=cubeFloor(F(56n*pl*A*A,3n)),lu=cubeFloor(C(56n*pu*A*A,3n))+1n;
const k0=130773167904650n,v0l=819303063920n,v0u=819303063925n,self0=-51120767329625n;
check(k0*lu**2n<=200n*D*pl**2n,"k lower");
check(v0l*pu*lu<=10n*D*A**2n,"Fourier lower");
check(v0u*pl*ll>=10n*D*A**2n,"Fourier upper");
check((-self0)*ll*10n**9n>=70n*2837297480n*D*A,"neutral Ewald self lower");
let K=12643977891931902500362596n,N=1043177817425054333457294n,k6=3632587997352n,U6=31042483647566n;
check(k6*36n*lu**2n<=200n*D*pl**2n,"prior .6 kinetic lower (direct, not rounded k0 dilation)");
let T6=F(k6*K,N),U7=C(42n*U6-6n*T6,49n);
check(T6===44029274359369n&&U7===21216503409012n,"trial dilation");
let k=F(k0,49n),a=F(23n*k,30n),b=F(-30n*794801n*D,7n*500000n);
check(a===2046110790344n&&b===-6812580000000n,"same-cell lower donor dilation");
return {scale:String(A),pi:[pl,pu].map(String),L0:[ll,lu].map(String),k0:String(k0),v0l:String(v0l),v0u:String(v0u),self0:String(self0),N:String(N),K:String(K),k6:String(k6),T6:String(T6),U6:String(U6),U7:String(U7),k7:String(k),a:String(a),b:String(b)};
}

function moment(p,m,qstr){
const q=qstr.map(BigInt),check=(x,s)=>{if(!x)throw Error(s)},orb=p.orb,ns=orb.length,lookup=new Map(orb.map((v,i)=>[v.join(","),i])),perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const groups=[...p.groups,...m.groups],n2=v=>v.reduce((s,x)=>s+x*x,0),sz=[],ks=[],seen=new Set;let N=0n,K=0n,X=0n;check(groups.length===304&&q.length===304,"dimension");
for(let j=0;j<groups.length;j++){let g=groups[j],rep=BigInt(g.rep),ids=[];for(let i=0;i<2*ns;i++)if(rep>>BigInt(i)&1n)ids.push(i);check(ids.length===14&&ids.filter(i=>i<ns).length===7,"fixed populations");
let k=ids.reduce((s,i)=>s+n2(orb[i%ns]),0),P=[0,0,0];for(let i of ids)for(let d=0;d<3;d++)P[d]+=orb[i%ns][d];check(P.every(x=>x===0),"trial momentum");
let orbit=new Set;for(let pi of perms)for(let signs=0;signs<8;signs++)for(let swap=0;swap<2;swap++){let out=0n;for(let i of ids){let kk=pi.map((v,h)=>((signs>>h)&1?-1:1)*orb[i%ns][v]).join(",");check(lookup.has(kk),"cubic orbit closed");let jj=lookup.get(kk)+ns*((i>=ns?1:0)^swap);out|=1n<<BigInt(jj)}orbit.add(String(out))}
let size=orbit.size;check(size===m.sz[j]&&k===m.K[j],"group size and K");if(j>=p.groups.length)check(g.states.length===size&&g.states.every(([x,s])=>orbit.has(x)&&(s===1||s===-1)),"new group exact states");for(let z of orbit){check(!seen.has(z),"disjoint group");seen.add(z)}sz.push(size);ks.push(k);N+=BigInt(size)*q[j]**2n;K+=BigInt(size*k)*q[j]**2n;
}
for(let i=0;i<q.length;i++)for(let j=0;j<q.length;j++){let z=BigInt(m.A[i][j]);check(BigInt(sz[i])*z===BigInt(sz[j])*BigInt(m.A[j][i]),"weighted matrix Hermiticity");X+=BigInt(sz[i])*z*q[i]*q[j]}
check(seen.size===17213,"distinct determinant census");return {N:String(N),K:String(K),X:String(X),groups:groups.length,states:seen.size,sz,ks}
}
function trialEnergy(a,z,xiRaw,xiScale,matD){
const S=BigInt(a.scale),N=BigInt(z.N),K=BigInt(z.K),X=BigInt(z.X),md=BigInt(matD),xi=xiRaw.map(BigInt),XS=BigInt(xiScale),[pL,pU]=a.pi.map(BigInt),[lL,lU]=a.L0.map(BigInt),D=10n**12n;
const F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},Q=(n,d)=>{let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
if(X>=0n||xi[0]>=0n||xi[1]>=0n)throw Error("negative exchange and self");
let lo=add(add(Q(200n*pL**2n*K,36n*lU**2n*N),Q(10n*S**2n*X,6n*pL*lL*md*N)),Q(70n*xi[0]*S,6n*XS*lL)),hi=add(add(Q(200n*pU**2n*K,36n*lL**2n*N),Q(10n*S**2n*X,6n*pU*lU*md*N)),Q(70n*xi[1]*S,6n*XS*lU));
let elo=F(lo[0]*D,lo[1]),ehi=C(hi[0]*D,hi[1]);if(elo!==31042483647558n||ehi!==31042483647566n)throw Error("prior exact tight E");
return {E6:[String(elo),String(ehi)],xi:xi.map(String),xiScale:String(XS),matrixD:String(md),X:String(X)}
}

function audit(){
const D=10n**12n,S=10n**18n,scale=S/D;
const check=(x,m)=>{if(!x)throw Error(m)};
const f=(a,b)=>{check(b>0n,"positive denom");return a/b-(a<0n&&a%b?1n:0n)},c=(a,b)=>-f(-a,b), abs=x=>x<0n?-x:x;
const k0=130773167904650n,v0l=819303063920n,v0u=819303063925n,self0=-51120767329625n;
const k=f(k0,49n),vl=f(v0l,7n),vu=c(v0u,7n),self=f(self0,7n),a=f(23n*k,30n),b=-6812580000000n;
const Es=[21216504409012n,21221503409012n,21316503409012n],d=(K,E)=>a*BigInt(K)+b-E;
const n2=p=>p[0]**2+p[1]**2+p[2]**2,add=(x,y)=>x.map((v,i)=>v+y[i]),sub=(x,y)=>x.map((v,i)=>v-y[i]),key=p=>p.join(",");
let R=4,B=9,ns=B**3, pBy=[], enc=(p,s)=>s*ns+(p[0]+R)*B**2+(p[1]+R)*B+p[2]+R;for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++)pBy.push({p:[x,y,z],s});
let hf=[[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]], shell2=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(n2([x,y,z])===2)shell2.push([x,y,z]);
let excit=[];for(let i=1;i<hf.length;i++)for(let p of shell2)excit.push([...hf.slice(0,i),...hf.slice(i+1),p]);
let sectors=new Map;for(let s=0;s<2;s++)for(let f0 of excit){let z=s===0?[f0,hf]:[hf,f0],A=z.flatMap((p,s)=>p.map(v=>enc(v,s))).sort((a,b)=>a-b),m=z.flat().reduce(add,[0,0,0]),k=key(m);if(!sectors.has(k))sectors.set(k,[]);sectors.get(k).push(A)}
check(sectors.size===38&&[...sectors.values()].reduce((s,r)=>s+r.length,0)===144,"sector census");
const pack=A=>String.fromCharCode(...A), lex=(A,B)=>{for(let i=0;i<A.length;i++)if(A[i]!==B[i])return A[i]-B[i];return 0},shape=m=>m.map(Math.abs).sort((a,b)=>b-a).join(",");
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],repkeys=["2,1,0","1,1,1","1,0,0"],counts={};
for(let rep of repkeys){let seen=new Set();for(let pi of perms)for(let mask=0;mask<8;mask++){let tr=p=>pi.map((i,j)=>((mask>>j)&1?-1:1)*p[i]), m=key(tr(rep.split(",").map(Number))),actual=sectors.get(m),transformed=sectors.get(rep).map(A=>pack(A.map(i=>enc(tr(pBy[i].p),pBy[i].s)).sort((a,b)=>a-b)));check(actual&&actual.length===transformed.length&&actual.every(A=>transformed.includes(pack(A))),"literal orbit coverage");seen.add(m)}counts[rep]=seen.size}
check(counts["2,1,0"]===24&&counts["1,1,1"]===8&&counts["1,0,0"]===6,"orbit partition");
function card(A,i,j,u,w){let W=A.slice(),sign=1;function rm(x){let i=W.indexOf(x);check(i>=0,"ann");if(i&1)sign=-sign;W.splice(i,1)}function cr(x){if(W.includes(x))return false;let ix=W.findIndex(v=>v>x);if(ix<0)ix=W.length;if(ix&1)sign=-sign;W.splice(ix,0,x);return true}
rm(i);rm(j);if(!cr(w)||!cr(u))return null;return [pack(W),sign]}
const result=[];
for(const rep of repkeys){
let A=sectors.get(rep).sort(lex),dim=A.length, pmap=new Map(A.map((x,i)=>[pack(x),i])), diag=[],off=Array.from({length:dim},()=>Array(dim).fill(null)),all=new Map(),rawCon=0,inner=0,links=0;
for(let i=0;i<dim;i++){
 const occ=A[i], occupied=new Set(occ),local=new Map(),K=occ.reduce((s,o)=>s+n2(pBy[o].p),0);check(K===13,"parent K");
 let dl=(k*13n+self)*scale;
 for(let p0=0;p0<14;p0++)for(let q0=p0+1;q0<14;q0++){
   let p=occ[p0],q=occ[q0],P=pBy[p],Q=pBy[q],pq=add(P.p,Q.p);check(n2(sub(P.p,Q.p))<=8,'parent pair separation bound');if(P.s===Q.s)dl-=c(vu*scale,BigInt(n2(sub(P.p,Q.p))));
   // Independently enumerate each ordered created orbital of the particle from hole p, summing its direct transfer through the literal CAR sequence. Like-spin swapped assignments both appear with opposite signs, not a precomputed exchange numerator.
   for(let ou=P.s*ns;ou<(P.s+1)*ns;ou++){
     const U=pBy[ou].p,W=sub(pq,U);if(W.some(v=>v < -R || v > R))continue;
     let ow=enc(W,Q.s);if(occupied.has(ou)||occupied.has(ow)||ou===ow)continue;
     const d1=n2(sub(U,P.p));check(d1>0,"nonzero Fourier");const z=card(occ,p,q,ou,ow);check(z,"CAR live");
     const [kid,sgn]=z,ck=K-n2(P.p)-n2(Q.p)+n2(U)+n2(W);
     let v=local.get(kid);if(!v){v={K:ck,n:0,d:1,raw:0};local.set(kid,v)}check(v.K===ck,"child K consistency");v.n=v.n*d1+sgn*v.d;v.d*=d1;v.raw++;rawCon++;
   }
 }
 diag.push(dl);
 for(let [kid,v] of local){check(v.raw<=2,"max two oriented transfers per child");if(v.n===0)continue;
   const gcd=(a,b)=>{a=Math.abs(a);while(b)[a,b]=[b,a%b];return a};let g=gcd(v.n,v.d);v.n/=g;v.d/=g;
   const j=pmap.get(kid);if(j!==undefined){check(i!==j&&v.K===13,"internal");let n=BigInt(v.n),dn=BigInt(v.d),lo=f(n*(n>=0n?vl:vu)*scale,dn),hi=c(n*(n>=0n?vu:vl)*scale,dn);off[i][j]=[lo,hi];inner++;continue}
   check(v.K>=15&&v.K%2===1,"odd child complement");let z=all.get(kid);if(!z){z={K:v.K,ls:[]};all.set(kid,z)}check(z.K===v.K,"global child K");z.ls.push([i,BigInt(v.n),BigInt(v.d)]);links++;
 }
}
const zeroI=()=>Array.from({length:dim},()=>Array(dim).fill(0n)),runs=[];
for(let i=0;i<dim;i++)for(let j=0;j<dim;j++){if(!off[i][j])off[i][j]=[0n,0n]}
for(let i=0;i<dim;i++)for(let j=0;j<dim;j++)check(off[i][j].every((v,h)=>v===off[j][i][h]),"full Hermiticity");
for(let E of Es){check(d(14,E)>0&&d(15,E)>0,"Q floor");let gl=zeroI(),gh=zeroI();for(let z of all.values()){let den=d(z.K,E);check(den>0n,"Q denominator");for(let [i,n,d1] of z.ls)for(let [j,m,d2] of z.ls){let P=vu*vu*n*m*scale,Q=den*d1*d2;gl[i][j]+=f(P,Q);gh[i][j]+=c(P,Q)}}
 let tail=0n;for(let m=4n;m<=64n;m++){let K=13n+2n*m*m-6n*m,den=d(K,E);check(den>0n,"tail D");tail+=c(91n*vu*vu*(24n*m*m+2n)*scale,m**4n*den)}
 check(2n*d(13n+2n*65n**2n-6n*65n,E)>=a*65n**2n,"tail guard");
 tail+=c(91n*vu*vu*52n*scale,3n*a*64n**3n);let mat=zeroI(),rad=Array(dim).fill(0n),gersh=[];
 for(let i=0;i<dim;i++){let margin=diag[i]-E*scale-gh[i][i]-BigInt(dim)*tail;for(let j=0;j<dim;j++){if(i===j)continue;let l=off[i][j][0]-gh[i][j],h=off[i][j][1]-gl[i][j],absmax=abs(l)>abs(h)?abs(l):abs(h);margin-=absmax}gersh.push(margin)}
 check(gersh.every(v=>v>0n),"direct interval row-sum lower");
 // Alternate exact rational LDL of symmetric conservative integer matrix formed from lower diagonal and offdiag interval midpoint, plus row uncertainty penalty.
 for(let i=0;i<dim;i++)for(let j=0;j<dim;j++)if(i===j)mat[i][i]=diag[i]-E*scale-gh[i][i]-BigInt(dim)*tail;else{let lo=off[i][j][0]-gh[i][j],hi=off[i][j][1]-gl[i][j],mid=f(lo+hi,2n);mat[i][j]=mid;rad[i]+=hi-mid>mid-lo?hi-mid:mid-lo}for(let i=0;i<dim;i++)mat[i][i]-=rad[i];
 let M=mat.map(r=>r.slice()),piv=[],last=1n;
 for(let i=0;i<dim;i++){let p=M[i][i];check(p>0n,"positive leading minor");piv.push(p);for(let j=i+1;j<dim;j++)for(let l=i+1;l<dim;l++){let num=M[j][l]*p-M[j][i]*M[i][l];check(num%last===0n,"exact Bareiss");M[j][l]=num/last}last=p}
 runs.push({E:String(E),Q14:String(d(14,E)),Q15:String(d(15,E)),tailTrace:String(BigInt(dim)*tail),margin:gersh.map(String),pivots:piv.map(String),diag:diag.map(String),off:off.map(r=>r.map(z=>z.map(String))),gl:gl.map(r=>r.map(String)),gh:gh.map(r=>r.map(String)),mat:mat.map(r=>r.map(String))})
}
result.push({rep,orbitCount:counts[rep],dim,children:all.size,inner,links,rawCon,runs})
}
return {D:String(D),S:String(S),k:String(k),a:String(a),b:String(b),vl:String(vl),vu:String(vu),self:String(self),census:{sectors:38,states:144,counts},result}
}

const fs=require('fs'),read=p=>JSON.parse(fs.readFileSync(p,'utf8'));
const input=read(process.argv[2]),p=read(process.argv[3]),m=read(process.argv[4]),q=read(process.argv[5]).find(z=>z.r10===6).q;
const a=constantsAndDilation(),z=moment(p,m,q),e=trialEnergy(a,z,input.priorXi,input.xiScale,m.D);
if(z.N!==a.N||z.K!==a.K||e.E6[1]!==a.U6)throw Error('dilation anchors');
console.log(JSON.stringify({constants:a,moments:z,trial:e,schur:audit()},null,2));
