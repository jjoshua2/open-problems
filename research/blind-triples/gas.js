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
// Inserted into gas.js to share its determinant conventions and action.
// The disconnected product and the connected correction are never fitted.
  function screened(rs,resolveHoles=false,bare=false){
    let {x,l,res}=parent(rs);
    if(bare){
      x=vec(nd);x[0]=1;
      const col=action(x,rs);
      for(let i=1;i<nd;i++)x[i]=-col[i]/K[i];
    }
    const amplitudes=new Map(), means=new Map(), shifts=new Map();
    const spin0=i=>i-i%2;
    // Direct matrix element from an up-down pair. Index i maps to a and
    // j to b in the replacement determinant. Two sort signs undo label order.
    for(let i=0;i<N;i+=2) for(let j=1;j<N;j+=2) for(let a=N;a<M;a+=2){
      const b=which.get(key[i]+key[j]-key[a]);
      if(!(b>=N))continue;
      const h=[i,j],p=[a,b],s=sortSign(h)*sortSign(p);
      const id=sector[2].get(label(h,p));
      const u=id? s*Math.sign(id)*x[Math.abs(id)-1]/(x[0]*Math.sqrt(states[Math.abs(id)-1].size)):0;
      amplitudes.set((i*N+j)*M+a,u);
      const d=key[a]-key[i],pair=means.get(d)||[0,0];
      pair[0]+=u;pair[1]++;means.set(d,pair);
    }
    // Shift in rs^2 Ha, e = q^2/(2 S0). 2D plasma frequency squared
    // is 2 rs |q| in scaled coordinates. 3D is 3 rs.
    function shift(i,a){
      let d=key[i]-key[a];
      if(shifts.has(d))return shifts.get(d);
      let s=0;
      for(let j=0;j<N;j+=2)if(!(which.get(key[j]+d)<N))s+=2/N;
      const q=2*pi/L*Math.hypot(...sites[i>>1].slice(0,3).map((v,k)=>v-sites[a>>1][k]));
      let e=q*q/(2*s),v=Math.sqrt(e*e+(dim===3?3:2*q)*rs)-e;
      shifts.set(d,v);
      return v;
    }
    // The spin-independent direct coefficient is antisymmetrized below.
    // For a blocked or missing intermediate use the transfer mean.
    function F(i,j,b){
      i=spin0(i);j=spin0(j)+1;b=spin0(b)+1;
      const d=key[j]-key[b],a=which.get(key[i]+d);
      if(a>=N)return amplitudes.get((i*N+j)*M+a);
      const pair=means.get(d);
      return pair?pair[0]/pair[1]:0;
    }
    const base=vec(size),conn=vec(size);
    base.set(x);
    const orders=[[0,1,2,1],[1,0,2,-1],[0,2,1,-1],[2,1,0,-1],[1,2,0,1],[2,0,1,1]];
    for(let r=nd;r<size;r++){
      const {p,h,gap,size:weight}=states[r];
      for(let order of orders){
        const f=order.slice(0,3).map(t=>p[t]);
        if(f.some((a,i)=>a%2!==h[i]%2))continue;
        let E3=ek*gap;
        for(let i=0;i<3&&!bare;i++)E3+=shift(h[i],f[i]);
        for(let i=0;i<3;i++){
          let j=(i+1)%3,k=(i+2)%3;
          const prod=order[3]*Math.sqrt(weight)*x[0]*F(h[i],h[j],f[j])*F(h[i],h[k],f[k]);
          let gh=0;
          for(let t=0;t<dim;t++)gh+=(sites[h[j]>>1][t]-sites[f[j]>>1][t])*(sites[h[k]>>1][t]-sites[f[k]>>1][t]);
          if(!resolveHoles){
            base[r]+=prod;
            conn[r]-=prod*(2*ek*gh)/E3;
            continue;
          }
          const a=h[i],b=h[j],c=h[k],B=f[j],C=f[k];
          const m=which.get(key[a]+key[b]-key[B]),n=which.get(key[a]+key[c]-key[C]);
          const vg=V(b,B)*rs,vh=V(c,C)*rs;
          const factor=order[3]*Math.sqrt(weight)*x[0];
          let u=0,v=0;
          if(m===undefined||n===undefined){
            // A path outside the orbital cutoff has exactly zero amplitude.
            // For the surviving path retain its unsplit numerator.
            if(m!==undefined)v+=m<N?vg*F(m,c,C):-vh*F(a,b,B);
            if(n!==undefined)v+=n<N?vh*F(n,b,B):-vg*F(a,c,C);
          }else if(m>=N&&n>=N){
            u=F(a,b,B)*F(a,c,C);v=-2*ek*gh*u;
          }else if(m<N&&n<N){
            u=-F(m,c,C)*F(n,b,B);v=2*ek*gh*u;
          }else if(m<N){
            v=2*ek*gh*vg/vh*F(a,c,C)*F(m,c,C);
          }else{
            v=2*ek*gh*vh/vg*F(a,b,B)*F(n,b,B);
          }
          base[r]+=factor*u;
          conn[r]+=factor*v/E3;
        }
      }
    }
    const hf=(kin+pot*rs)/(rs*rs*N);
    if(bare){
      // Compare all orbit components with the bare second-order Hamiltonian action.
      const inVec=vec(size);inVec.set(x);
      const source=action(inVec,rs);
      let error=0;
      for(let k=nd;k<size;k++)error=Math.max(error,Math.abs(base[k]+conn[k]+source[k]/K[k]));
      check(error<1e-9,"path identity "+error);
      return error;
    }
    const energy=v=>hf+dot(v,action(v,rs))/(dot(v,v)*rs*rs*N);
    const doubles=energy(x),product=energy(base);
    const trial=s=>energy(base.map((u,i)=>u+s*conn[i]));
    const unit=trial(1),opposite=trial(-1);
    check(Number.isFinite(unit+product+opposite)&&dot(conn,conn)>0,"connected correction");
    return {rs,hf,doubles,product,unit,opposite,increment:product-unit,gain:doubles-unit,
            connNorm2:dot(conn,conn),steps:l,residual:res};
  }
  return {screened,dim,N,R,cut,M,nd,size,nnz,doubles:sector[2].size,triples:sector[3].size,kin,pot,evaluate};
}
function scan(c){
  const {evaluate,screened,...spec}=build(...c.slice(0,4));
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
