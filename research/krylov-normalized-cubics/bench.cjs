// Real double-precision vectors, tiny dense Rayleigh-Ritz solves, sparse H.
// Run with Node >=18. No external packages.
"use strict";
const {terms,evaluate}=require("./local.cjs");
function check(ok, why) { if (!ok) throw new Error(why); }
const vec = n => new Float64Array(n);
const seq = (n, f) => Array.from({length:n}, (_, i) => f(i));
const cols = (n, m) => seq(n, () => vec(m));
const median = a => {
  const b = [...a].sort((x,y) => x-y);
  return (b[(b.length-1)>>1] + b[b.length>>1])/2;
};
function rng(seed) {
  return () => {
    seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5;
    return (seed >>> 0) / 4294967296;
  };
}
function dot(x, y) {
  let a = 0;
  for (let i=0; i<x.length; ++i) a += x[i]*y[i];
  return a;
}
function add(x, a, y) {
  for (let i=0; i<x.length; ++i) x[i] += a*y[i];
  return x;
}
const norm = x => Math.sqrt(dot(x,x));
function unit(x) {
  const n = norm(x);
  check(n > 0 && Number.isFinite(n), 'invalid norm');
  for (let i=0; i<x.length; ++i) x[i] /= n;
  return x;
}
function combine(Q, c) {
  const r = vec(Q[0].length);
  for(let j=0; j<Q.length; ++j) add(r, c[j], Q[j]);
  return r;
}

// Cyclic Jacobi, symmetric matrices. Return the lowest eigenpair.
function lowest(A) {
  const n=A.length, M=A.map(x=>x.slice()), V=cols(n,n);
  for(let i=0;i<n;i++) V[i][i]=1;
  for(let it=0;it<60;it++) {
    let changed=false;
    for(let p=0;p<n;p++) for(let q=p+1;q<n;q++) {
      const b=M[p][q];
      if(Math.abs(b)<1e-14) continue;
      changed=true;
      const tau=(M[q][q]-M[p][p])/(2*b);
      const t=(tau>=0 ? 1 : -1)/(Math.abs(tau)+Math.sqrt(1+tau*tau));
      const c=1/Math.sqrt(1+t*t), s=t*c;
      M[p][p]-=t*b; M[q][q]+=t*b; M[p][q]=M[q][p]=0;
      for(let i=0;i<n;i++) {
        if(i!==p && i!==q) {
          const x=M[i][p], y=M[i][q];
          M[p][i]=M[i][p]=c*x-s*y;
          M[q][i]=M[i][q]=s*x+c*y;
        }
        const x=V[p][i], y=V[q][i];
        V[p][i]=c*x-s*y; V[q][i]=s*x+c*y;
      }
    }
    if(!changed) {
      let j=0;
      for(let i=1;i<n;i++) if(M[i][i]<M[j][j]) j=i;
      return {energy:M[j][j], coef:V[j]};
    }
  }
  throw Error("Jacobi failed to converge");
}
function measure(H, x) {
  const hx=H.apply(x), n=dot(x,x), energy=dot(x,hx)/n;
  add(hx,-energy,x);
  return {energy, variance:dot(hx,hx)/n};
}
// Sturm bisection followed by three shifted inverse iterations.
function bottom(d,b) {
  const n=d.length, f=vec(n), v=vec(n);
  let lo=Infinity, hi=Infinity;
  for(let i=0;i<n;i++) {
    lo=Math.min(lo,d[i]-(b[i]||0)-(b[i-1]||0));
    hi=Math.min(hi,d[i]);
  }
  for(let k=0;k<60;k++) {
    const x=(lo+hi)*.5;
    let p=d[0]-x;
    for(let i=1;i<n && p>0;i++) p=d[i]-x-b[i-1]*b[i-1]/p;
    if(p>0) lo=x; else hi=x;
  }
  const shift=lo-1e-10;
  f[0]=d[0]-shift;
  for(let i=1;i<n;i++) f[i]=d[i]-shift-b[i-1]*b[i-1]/f[i-1];
  v[0]=1;
  for(let j=0;j<3;j++) {
    for(let i=1;i<n;i++) v[i]-=b[i-1]*v[i-1]/f[i-1];
    v[n-1]/=f[n-1];
    for(let i=n-2;i>=0;i--) v[i]=(v[i]-b[i]*v[i+1])/f[i];
    unit(v);
  }
  return v;
}
function ground(H,seed) {
  const random=rng(seed);
  let start=unit(vec(H.n).map(()=>random()-.5)), steps=0;
  // Check the full residual explicitly. Two passes save storing the Krylov basis.
  for(let cycle=0;cycle<5;cycle++) {
    let prev=vec(H.n), x=start, c;
    const d=[], b=[];
    for(let i=0;i<160;i++) {
      const y=H.apply(x);
      if(i) add(y,-b[i-1],prev);
      d.push(dot(x,y));
      add(y,-d[i],x);
      const beta=norm(y);
      if(beta<1e-11 || i%12===11 || i===159) {
        c=bottom(d,b);
        if(beta*Math.abs(c[i])<2e-10 || beta<1e-11 || i===159) break;
      }
      b.push(beta); prev=x; x=unit(y);
    }
    steps+=c.length;
    const q=vec(H.n);
    x=start; prev=vec(H.n);
    for(let i=0;i<c.length;i++) {
      add(q,c[i],x);
      if(i+1===c.length) break;
      const y=H.apply(x);
      if(i) add(y,-b[i-1],prev);
      add(y,-d[i],x); prev=x; x=unit(y);
    }
    unit(q);
    const m=measure(H,q);
    if(m.variance<1e-18) return {...m,q,steps};
    start=q;
  }
  throw Error('reference residual too large '+JSON.stringify(measure(H,start)));
}
function basis(F, tol=1e-9) {
  const Q=[];
  for(const x of F) {
    const u=x.slice(), n=norm(u);
    if(n===0) continue;
    for(let rep=0;rep<2;rep++) for(const q of Q) add(u,-dot(u,q),q);
    if(norm(u)>tol*n) Q.push(unit(u));
  }
  return Q;
}
function project(Q, HQ) {
  return Q.map((q,i)=>Float64Array.from(Q, (v,j)=>dot(q,HQ[j])));
}
function fit(H, F) {
  const Q=basis(F), HQ=Q.map(q=>H.apply(q));
  const M=project(Q,HQ), {energy,coef}=lowest(M), v=unit(combine(Q,coef));
  const m=measure(H,v);
  check(Math.abs(m.energy-energy)<1e-9, 'inconsistent Ritz energy');
  return {...m, rank:Q.length, v};
}
function krylov(H, x, order) {
  const Q=[unit(x.slice())];
  for(let i=1;i<=order;i++) {
    const v=H.apply(Q[i-1]);
    for(let rep=0;rep<2;rep++) for(const q of Q) add(v,-dot(v,q),q);
    if(norm(v)<1e-9) break;
    Q.push(unit(v));
  }
  return Q;
}

function bits(x) {
  let n=0;
  for(;x;x&=x-1) n++;
  return n;
}
const sector = (N,k) => seq(1<<N,i=>i).filter(x=>bits(x)===k);
function edges(L,rows,wrapX,wrapY,steps) {
  const bonds=[];
  for(let y=0;y<rows;y++) for(let x=0;x<L;x++) {
    for(const [dx,dy,w] of steps) {
      const u=x+dx, v=y+dy;
      if(!wrapX && (u<0||u>=L) || !wrapY && (v<0||v>=rows)) continue;
      bonds.push([x+L*y, (u+L)%L+L*((v+rows)%rows), w]);
    }
  }
  return bonds;
}
function kagome() {
  const b=[];
  for(let i=0;i<4;i++) {
    const a=3*i;
    for(const [j,k] of [[a+1,a+2],[3*(i^1)+1,3*(i^2)+2]])
      b.push([a,j,1],[a,k,1],[j,k,1]);
  }
  return b;
}
function build(spec, g) {
  const [id,kind,, ,L=4,k]=spec;
  const isHub=kind==='hub', isTF=kind==='tf';
  const N=isHub?2*L:kind==='kag'?12:16;
  const periodic=kind==='j2'||(isHub && L!==5);
  const steps=[[1,0,1],[0,1,1]];
  if(kind==='tri') steps.push([1,1,1]);
  if(kind==='j2') steps.push([1,1,g],[1,-1,g]);
  const bonds=kind==='kag'?kagome():edges(L,N/L,periodic,!isHub&&periodic,steps);
  const masks=isHub?sector(N,k):null;
  const configs=isHub?masks.flatMap(d=>masks.map(u=>u|(d<<N))):
      isTF?seq(1<<N,i=>i):sector(N,N/2);
  const n=configs.length, index=new Map(configs.map((m,i)=>[m,i]));
  const diag=vec(n), ptr=new Int32Array(n+1);
  const max=n*(isTF?N:isHub?2*bonds.length:bonds.length);
  const col=new Int32Array(max), val=vec(max);
  let used=0;
  function push(state,h) {
    const j=index.get(state);
    check(j!==undefined && used<max,'bad transition');
    col[used]=j; val[used++]=h;
  }
  for(let i=0;i<n;i++) {
    const m=configs[i];
    if(isHub) {
      diag[i]=g*bits(m&(m>>>N)&((1<<N)-1));
      for(const [a,b] of bonds) for(const shift of [0,N]) {
        const u=1<<(Math.min(a,b)+shift), v=1<<(Math.max(a,b)+shift);
        if(!!(m&u)!==!!(m&v)) push(m^u^v, bits(m&(v-2*u))%2?1:-1);
      }
    } else {
      for(const [a,b,w] of bonds) {
        const opposite=!!(m&(1<<a))!==!!(m&(1<<b));
        if(isTF) diag[i]+=opposite?1:-1;
        else {
          const delta=kind==='j2'?1:g;
          diag[i]+=(opposite?-.25:.25)*w*delta;
          if(opposite) push(m^(1<<a)^(1<<b),w*.5);
        }
      }
      if(isTF) for(let a=0;a<N;a++) push(m^(1<<a),-g);
    }
    ptr[i+1]=used;
  }
  function apply(v) {
    const r=vec(n);
    for(let i=0;i<n;i++) {
      let t=diag[i]*v[i];
      for(let p=ptr[i];p<ptr[i+1];p++) t+=val[p]*v[col[p]];
      r[i]=t;
    }
    return r;
  }
  return {id,N,n,diag,ptr,col,val,apply,configs,nbonds:bonds.length};
}
// Stress controls. Marshall sign times nearest-neighbor Ising Jastrow,
// or real plane-wave determinants times an onsite Gutzwiller factor.
function simple(H, spec) {
  const [,kind,,,L]=spec;
  if(kind!=='hub') {
    const b=edges(4,4,kind==='j2',kind==='j2',[[1,0,1],[0,1,1]]);
    return unit(Float64Array.from(H.configs,m=>{
      const f=b.filter(([a,b])=>!!(m&(1<<a))!==!!(m&(1<<b))).length;
      return (bits(m&0xa5a5)%2?-1:1)*Math.exp(.3*f);
    }));
  }
  function det(m) {
    const a=[];
    for(let i=0;i<H.N;i++) if(m&(1<<i)) a.push(2*Math.PI*(i%L)/L);
    const [x,y,z]=a;
    const d=L===4?Math.cos(y)-Math.cos(x):
      (Math.cos(y)-Math.cos(x))*(Math.sin(z)-Math.sin(x))-
      (Math.cos(z)-Math.cos(x))*(Math.sin(y)-Math.sin(x));
    return Math.abs(d)<1e-12?0:d;
  }
  return unit(Float64Array.from(H.configs,m=>{
    const u=m&((1<<H.N)-1), d=m>>>H.N;
    return det(u)*det(d)*Math.pow(.4,bits(u&d));
  }));
}
const panel=[
  ['sq16','sq',2,1], ['tri16','tri',2,1],
  ['lad4','hub',2,8,4,2], ['lad6','hub',2,8,6,3],
  ['j50','j2',.4,.5], ['j65','j2',.55,.65], ['kag12','kag',1.5,1],
  ['lad5','hub',4,8,5,4], ['lad6near','hub',6,8,6,3], ['tf16','tf',2.5,3],
  ['sqTrial','sq',null,1], ['jTrial','j2',null,.5],
  ['lad4Trial','hub',null,8,4,2], ['lad6Trial','hub',null,8,6,3]
];


// A complete set of new cubic columns modulo the original linear span.
// Omit z0^2 zj because sum_i zi^2 zj / ||z||^2 = zj.
function cubics(Q, scale=.25) {
  const n=Q[0].length, m=Q.length;
  const triples=[];
  for(let i=0;i<m;i++) for(let j=Math.max(i,1);j<m;j++)
    for(let k=j;k<m;k++) triples.push([i,j,k]);
  const C=cols(triples.length,n), z=vec(m);
  for(let x=0;x<n;x++) {
    z[0]=Q[0][x];
    let a=Math.abs(z[0]);
    for(let i=1;i<m;i++) {
      z[i]=Q[i][x]*scale;
      a=Math.max(a,Math.abs(z[i]));
    }
    if(!a) continue;
    let s=0;
    for(let i=0;i<m;i++) { z[i]/=a; s+=z[i]*z[i]; }
    for(let t=0;t<triples.length;t++) {
      const [i,j,k]=triples[t];
      C[t][x]=a*z[i]*z[j]*z[k]/s;
    }
  }
  return C;
}
function features(H, Q, scale=.25) {
  const end=cubics(Q,scale), mid=cubics(Q.slice(0,2),scale);
  return [...Q,...end,...mid,...mid.map(v=>H.apply(v))];
}
function split(H, Q) {
  // All words through order two in H and its diagonal. Same as using T and D.
  const D=x=>x.map((v,i)=>v*H.diag[i]), d=D(Q[0]);
  return [...Q,d,D(d),D(Q[1]),H.apply(d)];
}
function switchFit(H, Q) {
  // E-219 direction jointly refitted with K2. Median R under the parent.
  const x=Q[0], r=H.apply(x);
  add(r,-dot(x,r),x);
  const R=vec(H.n), weight=vec(H.n);
  for(let i=0;i<H.n;i++) {
    weight[i]=x[i]*x[i];
    for(let k=H.ptr[i];k<H.ptr[i+1];k++) R[i]+=(H.val[k]*x[H.col[k]])**2;
    R[i]=weight[i]?R[i]/weight[i]:Infinity;
  }
  const ix=seq(H.n,i=>i).sort((i,j)=>R[i]-R[j]);
  let cum=0, cutoff=0;
  for(const i of ix) {
    cum+=weight[i];
    if(cum>=.5) {cutoff=1.5*R[i];break;}
  }
  check(cutoff>0 && Number.isFinite(cutoff),'invalid switch median');
  const f=R.map(z=>1/(1+(z/cutoff)**2));
  const e=f.map((a,i)=>x[i]?-a*r[i]/x[i]:0);
  const g=f.map((a,i)=>(a-1)*r[i]);
  const hq=Q.map(q=>H.apply(q)), M=project(Q,hq);
  function trial(t) {
    const v=vec(H.n);
    for(let i=0;i<H.n;i++) v[i]=Math.exp(t*e[i])*(x[i]+t*g[i]);
    const u=v.slice();
    for(let rep=0;rep<2;rep++) for(const q of Q) add(u,-dot(q,u),q);
    if(norm(u)<1e-9*norm(v)) return {energy:Infinity};
    unit(u);
    const a=cols(4,4);
    for(let i=0;i<3;i++) {
      a[i].set(M[i]); a[3][i]=a[i][3]=dot(u,hq[i]);
    }
    a[3][3]=dot(u,H.apply(u));
    return {energy:lowest(a).energy,v,t};
  }
  // Include weak and strong steps, then refine on the best log-grid interval.
  let best={energy:Infinity};
  function attempt(t) {
    const p=trial(t);
    if(p.energy<best.energy) best=p;
  }
  for(let j=-12;j<=4;j++) attempt(2**(j/2));
  check(best.v,'no finite switch');
  for(let j=2;j<=10;j++) {
    const t=best.t, f=2**(1/(2**j));
    attempt(t/f); attempt(t*f);
  }
  const F=[...Q,best.v], report=fit(H,F);
  check(Math.abs(best.energy-report.energy)<1e-8,'switch solve');
  function bank() {
    const times=seq(10,i=>2**(-5+7*i/9));
    return [...F,...times.map(t=>trial(t).v).filter(Boolean)];
  }
  return {F,report,t:best.t,cutoff,bank};
}


// Conditional test of coefficient estimation. The pilot Krylov basis, K2 anchor,
// switch shape and proposal use full sums. Only the last fit uses iid samples.
function conditionalFit(H,B,Y,ids,prob) {
  const m=B.length, S=cols(m,m), A=cols(m,m);
  const z=vec(m), y=vec(m);
  for(const x of ids) {
    const w=1/Math.sqrt(prob[x]*ids.length);
    for(let j=0;j<m;j++) { z[j]=w*B[j][x]; y[j]=w*Y[j][x]; }
    for(let i=0;i<m;i++) for(let j=0;j<=i;j++) {
      S[i][j]+=z[i]*z[j];
      // Use the action on the anchor for its cross terms. This suppresses
      // false gradients if the anchor is already an eigenvector.
      A[i][j]+=j===0?z[i]*y[0]:.5*(z[i]*y[j]+z[j]*y[i]);
    }
  }
  for(let i=0;i<m;i++) for(let j=0;j<i;j++) {
    S[j][i]=S[i][j]; A[j][i]=A[i][j];
  }
  // Transform to the empirical orthonormal basis. Fail on rank loss.
  const U=[];
  for(let i=0;i<m;i++) {
    const u=vec(m); u[i]=1;
    for(const v of U) add(u,-dot(v,S[i]),v);
    const n2=dot(u,combine(S,u));
    check(n2>1e-6,'empirical metric lost rank');
    U.push(u.map(a=>a/Math.sqrt(n2)));
  }
  const M=project(U,U.map(u=>combine(A,u)));
  const {coef,energy}=lowest(M);
  const v=unit(combine(B,combine(U,coef)));
  return {train:energy,...measure(H,v)};
}
function finiteDraws(H,X,F,index) {
  const anchor=fit(H,X.slice(0,3)).v;
  const arms=[X,F].map(f=>{
    const B=basis([anchor,...f]);
    return {B,Y:B.map(b=>H.apply(b))};
  });
  const prob=anchor.map(v=>.5*v*v);
  for(const {B} of arms) for(const b of B)
    for(let i=0;i<H.n;i++) prob[i]+=.25*b[i]*b[i]/B.length;
  const cdf=prob.slice();
  for(let i=1;i<H.n;i++) cdf[i]+=cdf[i-1];
  check(Math.abs(cdf[H.n-1]-1)<1e-9,'proposal');
  return seq(8,j=>{
    const seed=931123+100*index+j, random=rng(seed);
    const ids=seq(4096,()=>{
      const r=random();
      let a=0,b=H.n-1;
      while(a<b) {
        const k=(a+b)>>1;
        if(cdf[k]<=r) a=k+1;
        else b=k;
      }
      return a;
    });
    const [cubic,sw]=arms.map(({B,Y})=>conditionalFit(H,B,Y,ids,prob));
    return {seed,n:ids.length,cubic,sw,gainPerSite:(sw.energy-cubic.energy)/H.N};
  });
}
function sampleCase(index) {
  const spec=panel[index], H=build(spec,spec[3]);
  const p=spec[2]===null?simple(H,spec):ground(build(spec,spec[2]),102393+index).q;
  const Q=krylov(H,p,2);
  return finiteDraws(H,features(H,Q),switchFit(H,Q).F,index);
}

function diagonalColumns(H,Q) {
  // K2 times low-degree functions of the diagonal, and H acting on D^j psi.
  // Use a centered, scaled D. Independent of all reference energies.
  const lo=H.diag.reduce((a,b)=>Math.min(a,b),Infinity);
  const hi=H.diag.reduce((a,b)=>Math.max(a,b),-Infinity);
  const d=H.diag.map(a=>(2*a-lo-hi)/(hi-lo));
  const F=Q.slice();
  for(let k=1;k<=3;k++) {
    for(const q of Q) F.push(q.map((a,i)=>a*d[i]**k));
    if(k<=2) F.push(H.apply(F[F.length-3]));
  }
  return {F,bounds:[lo,hi]};
}

// Additional, exploratory controls chosen after the primary analysis.
function compareWidth(index,combined=false,draws=false) {
  const spec=panel[index], H=build(spec,spec[3]);
  const p=spec[2]===null?simple(H,spec):ground(build(spec,spec[2]),102393+index).q;
  const Q=krylov(H,p,2), sw=switchFit(H,Q);
  const {F}=diagonalColumns(H,Q);
  if(combined) {
    const X=features(H,Q);
    const B=[...F,...sw.bank().slice(3)], C=[...F,...X.slice(3)];
    if(draws) return finiteDraws(H,C,B,index+1000);
    const baseline=fit(H,B);
    const candidate=fit(H,C);
    return {id:H.id,baseline:diagnostic(H,baseline,p),candidate:diagnostic(H,candidate,p)};
  }
  return {id:H.id,sw:sw.report.energy,
    bank:diagnostic(H,fit(H,sw.bank()),p),
    diag14:diagnostic(H,fit(H,F),p)};
}


function diagnostic(H,r,base) {
  let changed=0, support=0;
  const sign=dot(r.v,base)<0?-1:1;
  for(let i=0;i<H.n;i++) {
    if(sign*r.v[i]*base[i]<0) changed+=r.v[i]**2;
    if(!base[i]) support+=r.v[i]**2;
  }
  return {energy:r.energy,variance:r.variance,rank:r.rank,changed,support};
}
function bench(index, sample=false) {
  const spec=panel[index], H=build(spec,spec[3]);
  const p=spec[2]===null?{q:simple(H,spec)}:ground(build(spec,spec[2]),102393+index);
  const ref=ground(H,20913+index);
  const K=krylov(H,p.q,13), Q=K.slice(0,3), X=features(H,Q), D=split(H,Q);
  check(Q.length===3,'K2 rank');
  const sw=switchFit(H,Q);
  const out={id:H.id,N:H.N,dim:H.n,bonds:H.nbonds,reference:ref.energy,
    referenceResid:Math.sqrt(ref.variance), donor:p.energy??null,
    donorResid:p.variance===undefined?null:Math.sqrt(p.variance),
    parentOverlap2:dot(p.q,ref.q)**2, t:sw.t, cutoff:sw.cutoff, rows:{}};
  const R=out.rows;
  function record(name, F, ready) {
    const r=ready||fit(H,F);
    check(r.energy>=ref.energy-1e-8, 'below reference');
    R[name]=diagnostic(H,r,p.q);
  }
  for(const i of [0,1,2,3,4,9,13]) record('K'+i,K.slice(0,i+1));
  record('switch',sw.F,sw.report);
  record('split',D);
  record('end',X.slice(0,10));
  record('through',[...Q,...X.slice(10)]);
  record('cubic',X);
  record('joint',[...X,...D.slice(3)]);
  check(R.cubic.energy<=Math.min(R.end.energy,R.through.energy,R.K2.energy)+1e-9,'nesting');
  check(R.joint.energy<=Math.min(R.split.energy,R.cubic.energy)+1e-9,'split nesting');
  const gain=R.switch.energy-R.cubic.energy;
  out.gainPerSite=gain/H.N;
  out.fraction=gain/(R.switch.energy-ref.energy);
  if(sample) out.draws=finiteDraws(H,X,sw.F,index);
  return out;
}

function ref(index, start=78113) {
  const spec=panel[index], H=build(spec,spec[3]);
  const p=spec[2]===null?{q:simple(H,spec)}:ground(build(spec,spec[2]),start+index);
  const a=ground(H,start+211+index);
  const m=measure(H,p.q);
  return {id:H.id,dim:H.n,nbonds:H.nbonds,initial:p.energy,initialResid:Math.sqrt(p.variance||0),
      reference:a.energy,referenceResid:Math.sqrt(a.variance),parent:m.energy,steps:[p.steps||0,a.steps],overlap2:dot(a.q,p.q)**2};
}

// Convert an exact fit into a portable evaluation example. Two-pass modified
// Gram-Schmidt, retaining the map from orthogonal vectors to raw columns.
function compileModel(H, Q, combined=false) {
  const [u,v,w]=Q, hu=H.apply(u), hv=H.apply(v);
  const model={a0:dot(u,hu),b1:dot(v,hu),a1:dot(v,hv),b2:dot(w,hv),scale:.25};
  let F=features(H,Q);
  if(combined) {
    const d=diagonalColumns(H,Q);
    model.bounds=d.bounds;
    F=[...d.F,...F.slice(3)];
  }
  const B=[], C=[];
  for(let k=0;k<F.length;k++) {
    const r=F[k].slice(), c=vec(F.length); c[k]=1;
    for(let it=0;it<2;it++) for(let j=0;j<B.length;j++) {
      const a=dot(B[j],r);
      add(r,-a,B[j]); add(c,-a,C[j]);
    }
    const n=norm(r);
    if(n>norm(F[k])*1e-9) {
      B.push(unit(r)); C.push(c.map(x=>x/n));
    }
  }
  const {coef}=lowest(project(B,B.map(b=>H.apply(b))));
  model.weights=Array.from(combine(C,coef));
  return {model,target:combine(B,coef)};
}
function localCheck(index, combined=false) {
  const spec=panel[index], H=build(spec,spec[3]);
  const p=spec[2]===null?simple(H,spec):ground(build(spec,spec[2]),102393+index).q;
  const Q=krylov(H,p,2), {model,target}=compileModel(H,Q,combined);
  function visit(i,emit) {
    emit(i,H.diag[i]);
    for(let k=H.ptr[i];k<H.ptr[i+1];k++) emit(H.col[k],H.val[k]);
  }
  const rows=H.n<=1000?seq(H.n,i=>i):seq(97,i=>Math.floor(i*H.n/97));
  let maxError=0, scaleError=0, nodes=0, filled=0;
  for(const i of rows) {
    const z=evaluate(i,j=>p[j],visit,model);
    const flipped=evaluate(i,j=>-7*p[j],visit,model);
    maxError=Math.max(maxError,Math.abs(z-target[i]));
    scaleError=Math.max(scaleError,Math.abs(flipped+7*z));
    if(p[i]===0) { nodes++; if(Math.abs(z)>1e-10) filled++; }
  }
  check(maxError<1e-8&&scaleError<1e-7,'local replay failed');
  return {id:H.id,rows:rows.length,maxError,scaleError,nodes,filled,energy:measure(H,target).energy,model};
}
function unitChecks() {
  for(const z of [[0,0,0],[0,1,-2],[1e-230,2e-230,1e-230],[1e185,-1e185,2e185]]) {
    const f=terms(z);
    check(f.length===7 && f.every(x=>Number.isFinite(x)&&Math.abs(x)<=Math.max(...z.map(Math.abs))),'node bound');
    const b=terms(z.map(x=>-x));
    check(f.every((x,i)=>x===-b[i]),'oddness');
  }
  // Two compact Hamiltonian controls. One bond singlet and a free ladder.
  const one={n:2,apply:x=>Float64Array.of(-.25*x[0]+.5*x[1],.5*x[0]-.25*x[1])};
  check(Math.abs(ground(one,1234).energy+.75)<1e-11,'singlet');
  const hub=build(['free','hub',null,0,4,2],0);
  check(Math.abs(ground(hub,1234).energy+8)<1e-10,'free ladder');
  for(const i of [0,1,2,4,6,7,9]) {
    const H=build(panel[i],panel[i][3]), next=rng(14357);
    const u=unit(vec(H.n).map(()=>next()-.5)),v=unit(vec(H.n).map(()=>next()-.5));
    check(Math.abs(dot(H.apply(u),v)-dot(u,H.apply(v)))<1e-10,'Hermiticity');
  }
  return [6,10,11,12,13].map(i=>localCheck(i)).concat([4,6,11,12].map(i=>localCheck(i,true)));
}

function runCase(i) {
  const row=bench(i), second=ref(i), width=compareWidth(i);
  check(Math.abs(row.reference-second.reference)<1e-8,'reference restart mismatch');
  check(Math.abs(row.rows.K0.energy-second.parent)<1e-8,'parent restart mismatch');
  check(Math.abs(row.rows.switch.energy-width.sw)<1e-9,'switch replay mismatch');
  const out={...row,second,width};
  if(i>=4 && i<=9) {
    out.draws=sampleCase(i);
    out.extraDraws=compareWidth(i,true,true);
  }
  out.combined=compareWidth(i,true);
  return out;
}
function summarize(all) {
  const held=all.slice(4,10);
  function vs(rows) {
    function wins(get) {
      return rows.filter(r=>(get(r)-r.rows.cubic.energy)/r.N>1e-8).length;
    }
    return {n:rows.length,medianFraction:median(rows.map(r=>r.fraction)),
      beatsSwitch:wins(r=>r.rows.switch.energy),beatsK2:wins(r=>r.rows.K2.energy),
      beatsK3:wins(r=>r.rows.K3.energy),beatsK4:wins(r=>r.rows.K4.energy),
      beatsBank:wins(r=>r.width.bank.energy),beatsDiagonal:wins(r=>r.width.diag14.energy),
      varianceUp:rows.filter(r=>r.rows.cubic.variance>r.rows.switch.variance).length};
  }
  const draws=held.flatMap(r=>r.draws);
  const transfer=vs(held);
  const extraDraws=held.flatMap(r=>r.extraDraws);
  function extra(rows) {
    const delta=rows.map(r=>(r.combined.baseline.energy-r.combined.candidate.energy)/r.N);
    return {wins:delta.filter(d=>d>1e-8).length, losses:delta.filter(d=>d< -1e-8).length,
      ties:delta.filter(d=>Math.abs(d)<=1e-8).length,
      beatsK3:rows.filter(r=>(r.rows.K3.energy-r.combined.candidate.energy)/r.N>1e-8).length};
  }
  return {transfer,pass:transfer.medianFraction>=.1&&transfer.beatsSwitch>=4,
    calibration:vs(all.slice(0,4)),stress:vs(all.slice(10)),overall:vs(all),
    fittedWins:draws.filter(r=>r.gainPerSite>1e-8).length,fits:draws.length,
    combined:{transfer:extra(held),overall:extra(all),fits:extraDraws.length,
      fittedWins:extraDraws.filter(r=>r.gainPerSite>1e-8).length}};
}
function main(args) {
  const mode=args[0]||'all';
  if(mode==='tests') return unitChecks();
  if(mode==='case') {
    const index=panel.findIndex(p=>p[0]===args[1]);
    check(index>=0,'choose '+panel.map(p=>p[0]).join(', '));
    return runCase(index);
  }
  check(mode==='all','usage: node bench.cjs [all|tests|case NAME]');
  const rows=panel.map((_,i)=>runCase(i));
  return {summary:summarize(rows),rows,checks:unitChecks()};
}
if(require.main===module) console.log(JSON.stringify(main(process.argv.slice(2)),null,2));
module.exports={main,build,panel,simple,features,fit,krylov,compileModel,summarize};
