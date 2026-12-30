// Deterministic high-density gas test, Hartree atomic units.
// Restricted Rayleigh quotient in a finite set of continuum determinants.
// The table fixes squared integer orbital radii and total triple gaps
// (units of 2*pi^2/L^2). No read of leaderboard or fitted data.
"use strict";
const cases=[
  [2,10,25,8,[.35]],
  [2,18,25,8,[.1,.5,1,2]],
  [2,26,29,6,[.1,.5]],
  [2,42,32,12,[.1,.5]],
  [3,14,32,6,[.1,.2,.3,.4,.6,.7,.15]],
  [3,38,10,4,[.5]]
];
const vec=n=>new Float64Array(n);
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
const indices=n=>Array.from({length:n},(_,i)=>i);
const pi=Math.PI;
function madelung(dim){
  // alpha L = sqrt(pi). 2D real and reciprocal sums equal.
  // erfc(z) = 2/sqrt(pi)*exp(-z*z) int_0^inf exp(-t*t-2zt) dt
  const erfc=z=>{
    let s=0,n=8192,h=8/n;
    for(let i=0;i<=n;i++)s+=(i===0||i===n?1:(i%2?4:2))*Math.exp(-i*h*(i*h+2*z));
    return 2*Math.exp(-z*z)*s*h/(3*Math.sqrt(pi));
  };
  let c=dim===2?-4:-3;
  for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let k=dim===3?-4:0;k<=(dim===3?4:0);k++){
    let z=a*a+b*b+k*k;
    if(z>0 && z<=16){
      let t=erfc(Math.sqrt(pi*z))/Math.sqrt(z);
      c+=t+(dim===2?t:Math.exp(-pi*z)/(pi*z));
    }
  }
  check(Math.abs(c-(dim===2?-3.900264920001956:-2.837297479480619))<1e-9,"Ewald");
  return c;
}
function build(dim,N,R,cut,symmetry=true){
  const L=(N*(dim===2?pi:4*pi/3))**(1/dim);
  const ek=2*pi*pi/(L*L);
  const sites=[],m=Math.floor(Math.sqrt(R)),z=dim===2?0:m;
  for(let i=-m;i<=m;i++)for(let j=-m;j<=m;j++)for(let k=-z;k<=z;k++)
    if(i*i+j*j+k*k<=R)sites.push([i,j,k,i*i+j*j+k*k]);
  sites.sort((a,b)=>a[3]-b[3]);
  let M=2*sites.length;
  check(sites[N/2][3]>sites[N/2-1][3],"closed shell");
  const modes=indices(M),sea=indices(N),vir=modes.slice(N);
  const E=modes.map(i=>sites[i>>1][3]);
  // Linear encoding preserves momentum sums with no digit carry.
  const code=(x,y,z,s)=>x*65536+y*1024+z*16+s;
  const key=modes.map(i=>code(...sites[i>>1].slice(0,3),i%2));
  const which=new Map(key.map((x,i)=>[x,i]));
  const vq=new Map();
  for(let a=-2*m;a<=2*m;a++)for(let b=-2*m;b<=2*m;b++)for(let c=-2*z;c<=2*z;c++){
    let w=a*a+b*b+c*c;
    if(w)vq.set(code(a,b,c,0),1/(L*(dim===2?Math.sqrt(w):pi*w)));
  }
  const V=(i,p)=>vq.get(key[i]-key[p])||0;
  let kin=0,pot=N*madelung(dim)/(2*L);
  for(let i of sea){kin+=ek*E[i];for(let j of sea)pot-=V(i,j)/2;}
  const transformations=[];
  for(let perm of (dim===2?[[0,1,2],[1,0,2]]:[[0,1,2],[1,0,2],[1,2,0],[2,1,0],[2,0,1],[0,2,1]]))
    for(let signs=0;signs<(1<<dim);signs++)for(let flip=0;flip<2;flip++){
      if(!symmetry&&transformations.length)continue;
      transformations.push(modes.map(i=>{
        let p=sites[i>>1],a=perm.map((j,k)=>p[j]*(signs&(1<<k)?-1:1));
        return which.get(code(...a,(i%2)^flip));
      }));
    }
  // Label Slater determinants by sorted holes and sorted particles.
  // Their order is the sea order with the particles substituted into holes.
  const sector=[new Map([[0,1]]),null,new Map(),new Map()];
  const states=[{h:[],p:[],gap:0,size:1}];
  function label(h,p){
    let k=0;
    for(let i of h) k=k*N+i;
    for(let i of p) k=k*M+i;
    return k;
  }
  function sortSign(a){
    let s=1;
    for(let i=1;i<a.length;i++)for(let j=i;j&&a[j]<a[j-1];j--){
      const t=a[j];a[j]=a[j-1];a[j-1]=t;s=-s;
    }
    return s;
  }
  function add(h,p,gap){
    let map=sector[h.length];
    if(map.has(label(h,p)))return;
    let o=new Map(),zero=false;
    for(let t of transformations){
      let a=h.map(i=>t[i]),b=p.map(i=>t[i]),s=sortSign(a)*sortSign(b),k=label(a,b);
      if(o.has(k)&&o.get(k)!==s)zero=true;
      o.set(k,s);
    }
    if(!zero)states.push({h,p,gap,size:o.size});
    for(let [k,s] of o)map.set(k,zero?0:s*states.length);
  }
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let a of vir){
    const b=which.get(key[i]+key[j]-key[a]);
    if(b>a)add([i,j],[a,b],E[a]+E[b]-E[i]-E[j]);
  }
  let nd=states.length;
  const low=vir.filter(i=>E[i]<=3*E[N-1]+cut-2*E[N]);
  check(Number.isSafeInteger((N*(low.at(-1)+1))**3),"triples key");
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){
    let max=E[i]+E[j]+E[k]+cut;
    for(let a of low){
      if(3*E[a]>max)break;
      for(let b=a+1;b<M&&2*E[b]+E[a]<=max;b++){
        let c=which.get(key[i]+key[j]+key[k]-key[a]-key[b]);
        if(c>b&&E[c]+E[b]+E[a]<=max)
          add([i,j,k],[a,b,c],E[c]+E[b]+E[a]-max+cut);
      }
    }
  }
  check(Number.isSafeInteger(N**3*M**3),"integer key");
  // Slater-Condon matrix. Row sums over orbit members get sqrt(size_i/size_j).
  // Entering and leaving canonical occupied order each require a parity.
  const orient=h=>{
    let s=h.length*(h.length-1)/2;
    for(let i of h)s+=N-1-i;
    return s%2?-1:1;
  };
  let size=states.length;
  const K=vec(size),A=[],diag=vec(size);
  let nnz=0;
  for(let r=0;r<size;r++){
    const {h,p,gap}=states[r], occ=sea.filter(i=>!h.includes(i)).concat(p);
    const phase=orient(h);
    K[r]=gap*ek;
    let row=new Map();
    for(let ii=0;ii<N;ii++)for(let jj=ii+1;jj<N;jj++){
      const i=occ[ii],j=occ[jj],total=key[i]+key[j];
      diag[r]+=V(ii,jj)-V(i,j);
      const oldP=p.length-Number(i>=N)-Number(j>=N);
      if(r===0)continue; // lower triangle only
      function link(a,b){
        if(!(b>a))return;
        if(b<N?!h.includes(b):p.includes(b))return;
        const d=oldP+Number(a>=N)+Number(b>=N);
        if(d===1||d>3||(r<nd&&d>2))return;
        const nextGap=gap+E[a]+E[b]-E[i]-E[j];
        if(d===3 && nextGap>cut)return;
        const amp=V(i,a)-V(i,b);
        if(!amp)return;
        const hh=[],pp=[];
        for(let t of h)if(t!==a&&t!==b)hh.push(t);
        for(let t of p)if(t!==i&&t!==j)pp.push(t);
        if(i<N)hh.push(i);
        if(j<N)hh.push(j);
        if(a>=N)pp.push(a);
        if(b>=N)pp.push(b);
        sortSign(hh);sortSign(pp);
        const idx=sector[d].get(label(hh,pp));
        if(!idx)return;
        let c=Math.abs(idx)-1;
        if(c>r)return;
        const rank=t=>{
          if(t>=N)return N-d+pp.indexOf(t);
          let q=t;for(let x of hh)if(x<t)q--;
          return q;
        };
        const sign=((ii+jj+rank(a)+rank(b))%2?-1:1)*phase*orient(hh)*Math.sign(idx);
        row.set(c,(row.get(c)||0)+amp*sign);
      }
      for(let a of h)link(a,which.get(total-key[a]));
      if(oldP+2<=(r<nd?2:3)){
        // Two virtual final particles. For triples restrict the total gap.
        let max=(oldP===1?cut-gap+E[i]+E[j]:2*R);
        for(let a=N;a<M&&2*E[a]<=max;a++){
          if(!p.includes(a))link(a,which.get(total-key[a]));
        }
      }
    }
    let col=[],val=[];
    for(let [c,f] of row){
      if(c===r){diag[r]+=f;continue;}
      if(Math.abs(f)<1e-15)continue;
      col.push(c);val.push(f*Math.sqrt(states[r].size/states[c].size));
    }
    nnz+=col.length;
    A.push([Int32Array.from(col),Float64Array.from(val)]);
  }
  function action(x,rs){
    let w=vec(x.length);
    for(let r=0;r<x.length;r++){
      let [j,a]=A[r],s=(K[r]+rs*diag[r])*x[r];
      for(let k=0;k<j.length;k++){
        let f=rs*a[k];s+=f*x[j[k]];w[j[k]]+=f*x[r];
      }
      w[r]+=s;
    }
    return w;
  }
  function dot(a,b){
    let s=0;
    for(let i=0;i<a.length;i++)s+=a[i]*b[i];
    return s;
  }
  // Preconditioned residual descent using an exact two-vector Ritz step.
  function parent(rs){
    let x=vec(nd);x[0]=1;
    for(let l=0;l<80;l++){
      let u=action(x,rs),e=dot(x,u),z=vec(nd),res=0;
      for(let i=0;i<nd;i++){
        let r=u[i]-e*x[i];
        res+=r*r;z[i]=-r/Math.max(ek*.5,K[i]+rs*diag[i]-e);
      }
      if(res<1e-22||l===79)return {x,l,res:Math.sqrt(res)};
      const b=dot(x,z);
      for(let i=0;i<nd;i++)z[i]-=x[i]*b;
      let norm=Math.sqrt(dot(z,z));
      for(let i=0;i<nd;i++)z[i]/=norm;
      let half=(dot(z,action(z,rs))-e)/2,off=dot(u,z);
      let t=-off/(half+Math.hypot(half,off));
      for(let i=0;i<nd;i++)x[i]=(x[i]+t*z[i])/Math.hypot(1,t);
    }
  }
  function evaluate(rs){
    let {x,l,res}=parent(rs);
    let base=vec(size);base.set(x);
    let f=action(base,rs),d=dot(f,base),t=vec(size);
    // The leading (unscreened) triples approximation T3 = -V32*T2/D3.
    // Both particle and hole paths enter via the determinant Hamiltonian.
    for(let i=nd;i<size;i++)t[i]=-f[i]/K[i];
    const hf=(kin+pot*rs)/(rs*rs*N);
    const u=dot(t,t),a=dot(t,f),b=dot(t,action(t,rs));
    const energy=c=>hf+(d+2*c*a+c*c*b)/((1+c*c*u)*rs*rs*N);
    check(Math.abs(dot(x,x)-1)<1e-8 && Number.isFinite(energy(1)) && u>0,"normalization or triples");
    return {rs,hf,parent:energy(0),unit:energy(1),opposite:energy(-1),
            gain:energy(0)-energy(1),norm2:u,steps:l,residual:res,referenceWeight:x[0]**2};
  }
  return {dim,N,R,cut,M,nd,size,nnz,doubles:sector[2].size,triples:sector[3].size,kin,pot,evaluate};
}
function scan(c){
  const {evaluate,...spec}=build(...c.slice(0,4));
  return {...spec,rows:c[4].map(evaluate)};
}
function test(){
  // Suppress all spatial and spin grouping on two small volumes.
  let errors=[];
  for(let dim of [2,3]){
    let args=[dim,dim===2?10:14,dim===2?4:3,dim===2?6:4];
    let a=build(...args,true).evaluate(.35),b=build(...args,false).evaluate(.35);
    for(let k of ["parent","unit","opposite","norm2"])errors.push(Math.abs(a[k]-b[k]));
  }
  check(Math.max(...errors)<1e-9,"symmetry check");
  return errors;
}
if(typeof module!=="undefined"){
  module.exports={build,cases,scan,test};
  if(require.main===module)console.log(JSON.stringify({checks:test(),cases:cases.map(scan)},null,2));
}
