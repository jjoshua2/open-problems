// Full configuration sums in the translation, reflection and spin-swap
// invariant sector. No external dependencies, files or exact-state input.
// Conventions follow PR21 theory/lattice, plus geometric grouping only.
"use strict";
const vec = n => new Float64Array(n);
const seq = (n,f) => Array.from({length:n},(_,i)=>f(i));
const assert = (x,msg) => { if (!x) throw Error(msg); };
function dot(x,y) {
  let s=0;
  for(let i=0;i<x.length;i++) s+=x[i]*y[i];
  return s;
}
function axpy(x,a,y) {
  for(let i=0;i<x.length;i++) x[i]+=a*y[i];
  return x;
}
function mul(x,y) {
  const v=vec(x.length);
  for(let i=0;i<x.length;i++) v[i]=x[i]*y[i];
  return v;
}
function sum(c,V) {
  const v=vec(V[0].length);
  for(let k=0;k<c.length;k++) axpy(v,c[k],V[k]);
  return v;
}
function eig(A) { // cyclic Jacobi, columns in Q
  let n=A.length, Q=seq(n,i=>seq(n,j=>+(i===j)));
  for(let r=0;r<80;r++){
    let max=0;
    for(let j=1;j<n;j++) for(let i=0;i<j;i++){
      const x=A[i][j];
      max=Math.max(max,Math.abs(x));
      if(Math.abs(x)<1e-14) continue;
      const d=(A[j][j]-A[i][i])/(2*x);
      const t=(d>=0?1:-1)/(Math.abs(d)+Math.hypot(1,d));
      const c=1/Math.hypot(1,t),s=t*c;
      A[i][i]-=t*x; A[j][j]+=t*x; A[i][j]=A[j][i]=0;
      for(let k=0;k<n;k++){
        if(k!==i && k!==j){
          let u=A[k][i],v=A[k][j];
          A[i][k]=A[k][i]=c*u-s*v; A[j][k]=A[k][j]=s*u+c*v;
        }
        let u=Q[k][i],v=Q[k][j];
        Q[k][i]=c*u-s*v; Q[k][j]=s*u+c*v;
      }
    }
    if(max<1e-13) return seq(n,i=>({e:A[i][i],v:Q.map(q=>q[i])})).sort((x,y)=>x.e-y.e);
  }
  throw Error("Jacobi convergence");
}
function ritz(V,H) {
  let S=V.map(x=>V.map(y=>dot(x,y))), h=V.map(x=>{let w=H(x);return V.map(y=>dot(w,y));});
  let b=eig(S).filter(x=>x.e>1e-10).map(x=>x.v.map(y=>y/Math.sqrt(x.e)));
  let z=eig(b.map(x=>{let hx=h.map(y=>dot(x,y));return b.map(y=>dot(hx,y));}))[0];
  return {e:z.e,c:sum(z.v,b)};
}
function bits(m) {
  let a=[];
  while(m){ let l=m&-m; a.push(31-Math.clz32(l)); m-=l; }
  return a;
}
function basis(L,Y,n){
  const N=L*Y, site=(x,y)=>(x%L+L)%L+L*((y%Y+Y)%Y),
    x=i=>i%L, y=i=>Math.floor(i/L), all=seq(N,i=>i);
  const diff=(i,j)=>site(x(i)-x(j),y(i)-y(j));
  const mid=(i,j,a)=>site(x(i)+x(j)-x(a),y(i)+y(j)-y(a));
  const band=i=>-2*(Math.cos(2*Math.PI*x(i)/L)+Math.cos(2*Math.PI*y(i)/Y));
  const K=all.slice().sort((i,j)=>Math.round((band(i)-band(j))*1e10)||i-j);
  const occ=K.slice(0,n), vir=K.slice(n);
  assert(band(K[n])-band(K[n-1])>1e-6,"open shell");
  const R=[];
  for(let a of [1,-1]) for(let b of [1,-1]){
    R.push(all.map(i=>site(a*x(i),b*y(i))));
    if(L===Y) R.push(all.map(i=>site(a*y(i),b*x(i))));
  }
  const C=[],ix=new Int32Array(1<<N),pc=new Int8Array(1<<N);
  for(let m=1;m<1<<N;m++){
    pc[m]=pc[m>>1]+(m&1);
    if(pc[m]===n){ ix[m]=C.length; C.push(m); }
  }
  const count=C.length, rows=C.map(bits);
  const trans=[];
  for(let r of R) for(let t of all){
    let p=r.map(i=>site(x(i)+x(t),y(i)+y(t)));
    trans.push(Int32Array.from(rows,row=>{
      let m=0,par=0;
      for(let i of row){let j=p[i];par+=pc[m>>(j+1)];m|=1<<j;}
      return (ix[m]+1)*(par%2?-1:1);
    }));
  }
  // +/-(index+1), zero-weight orbits have odd stabilizer.
  const image=new Int32Array(count*count), A=[],B=[],w=[];
  for(let a=0;a<count;a++) for(let b=0;b<=a;b++){
    if(image[a*count+b]) continue;
    let l=A.length+1, size=0,zero=false;
    for(let p of trans){
      let f=Math.abs(p[a])-1,g=Math.abs(p[b])-1;
      let j=f*count+g,k=g*count+f,z=(p[a]*p[b]>0?l:-l);
      if(!image[j]){image[j]=image[k]=z;size+=j===k?1:2;}
      else if(image[j]!==z) zero=true;
    }
    A.push(a);B.push(b);w.push(zero?0:Math.sqrt(size));
  }
  const M=A.length, stride=8*n, start=new Int32Array(M+1),
    col=new Int32Array(stride*M),val=vec(stride*M),d=vec(M);
  let pos=0;
  function hops(a,b,r){
    for(let i of rows[a]) for(let j of [site(x(i)+1,y(i)),site(x(i)-1,y(i)),site(x(i),y(i)+1),site(x(i),y(i)-1)]){
      if(C[a]&(1<<j))continue;
      let m=C[a]^(1<<i), dest=image[ix[m|(1<<j)]*count+b];
      let s=Math.abs(dest)-1;
      if(!w[s])continue;
      let odd=pc[m & Math.abs((1<<i)-(1<<j))]%2;
      col[pos]=s;val[pos++]=(odd?1:-1)*Math.sign(dest)*w[r]/w[s];
    }
  }
  for(let r=0;r<M;r++){
    let a=A[r],b=B[r]; d[r]=pc[C[a]&C[b]];
    if(w[r]){hops(a,b,r);hops(b,a,r);}
    start[r+1]=pos;
  }
  function apply(v,U){
    let out=vec(M);
    for(let i=0;i<M;i++){
      let s=U*d[i]*v[i];
      for(let k=start[i];k<start[i+1];k++) s+=val[k]*v[col[k]];
      out[i]=s;
    }
    return out;
  }
  const dist=all.map(i=>Math.min(x(i),L-x(i))+Math.min(y(i),Y-y(i)));
  let m=Math.max(...dist), O=seq(2*m-1,()=>vec(M));
  for(let r=0;r<M;r++){
    const a=rows[A[r]],b=rows[B[r]];
    for(let i of a)for(let j of b){let h=dist[diff(i,j)];if(h<m) O[h][r]++;}
    for(let row of [a,b]) for(let i of row)for(let j of row)if(i<j){
      let h=dist[diff(i,j)];if(h<m)O[m+h-1][r]++;
    }
  }
  // Fourier minors by exterior multiplication on site subsets.
  const cache=new Map(), subsets=seq(n+1,()=>[]);
  for(let i=0;i<pc.length;i++) if(pc[i]<=n)subsets[pc[i]].push(i);
  let u=vec(1<<N),v=vec(1<<N);
  function det(args){
    const key=args.join(",");
    if(cache.has(key))return cache.get(key);
    const cols=occ.slice();
    for(let i=0;i<args.length;i+=2)cols[occ.indexOf(args[i])]=args[i+1];
    u[0]=1;v[0]=0;
    for(let l=1;l<=n;l++){
      const k=cols[l-1],ang=all.map(i=>2*Math.PI*(x(i)*x(k)/L+y(i)*y(k)/Y));
      const re=ang.map(t=>Math.cos(t)/Math.sqrt(N)),im=ang.map(t=>Math.sin(t)/Math.sqrt(N));
      for(let s of subsets[l]){
        let f=0,g=0,jump=s,fac=l%2?1:-1;
        while(jump){
          let bit=jump&-jump,i=31-Math.clz32(bit),q=s-bit;
          f+=fac*(u[q]*re[i]-v[q]*im[i]);g+=fac*(u[q]*im[i]+v[q]*re[i]);
          jump-=bit;fac=-fac;
        }
        u[s]=f;v[s]=g;
      }
    }
    const z=[Float64Array.from(C,i=>u[i]),Float64Array.from(C,i=>v[i])];cache.set(key,z);return z;
  }
  function wave(terms){ // normalized sum over distinct signed determinants
    let z=vec(M);
    for(let [s,a,b] of terms){
      const [ar,ai]=det(a),[br,bi]=det(b);
      for(let r=0;r<M;r++)z[r]+=s*(ar[A[r]]*br[B[r]]-ai[A[r]]*bi[B[r]]);
    }
    for(let r=0;r<M;r++) z[r]*=w[r]/Math.sqrt(terms.length);
    assert(Math.abs(dot(z,z)-1)<1e-9,"basis norm");
    return z;
  }
  const sea=wave([[1,[],[]]]), eHF=2*occ.reduce((s,i)=>s+band(i),0);
  const err=asNorm(axpy(apply(sea,0),-eHF,sea));
  assert(err<1e-9 && Math.abs(dot(sea,apply(sea,1))-eHF-n*n/N)<1e-9,"free sea");
  let test=Float64Array.from(w,(z,i)=>z*Math.sin(i+31)),test2=Float64Array.from(w,(z,i)=>z*Math.cos(i*7));
  const sym=Math.abs(dot(test,apply(test2,0))-dot(test2,apply(test,0)))/dot(test,test);
  assert(sym<1e-10,"hopping symmetry");
  const seen=new Map(), pairs=[], triples=[];
  function orbit(a,b,out){
    const name=(a,b)=>a.join(",")+"|"+b.join(",");
    if(seen.has(name(a,b)))return;
    let orb=new Map(),zero=false;
    for(let r of R){
      let p=a.map(i=>r[i]),q=b.map(i=>r[i]),s=1;
      if(q.length===4){
        if(q[0]>q[2]){[q[0],q[2]]=[q[2],q[0]];s=-s;}
        if(q[1]>q[3]){[q[1],q[3]]=[q[3],q[1]];s=-s;}
      }
      for(let [x,y] of [[p,q],[q,p]]){
        let key=name(x,y);
        if(orb.has(key)&&orb.get(key)[0]!==s)zero=true;
        orb.set(key,[s,x,y]);seen.set(key,true);
      }
    }
    if(!zero)out.push({a,b,terms:[...orb.values()],D:cost(a)+cost(b)});
  }
  function cost(a){return a.reduce((s,i,j)=>s+(j%2?1:-1)*band(i),0);}
  for(let i of occ)for(let a of vir)for(let j of occ){
    let b=mid(i,j,a);
    if(vir.includes(b))orbit([i,a],[j,b],pairs);
    for(let k of occ)if(j<k)for(let p of vir){
      let q=mid(b,k,p);
      if(vir.includes(q)&&p<q)orbit([i,a],[j,p,k,q],triples);
    }
  }
  function formula(T,tr){
    const [i,a]=tr.a,[p1,b1,p2,b2]=tr.b;
    let s=0;
    for(let [sign,q1,q2] of [[1,b1,b2],[-1,b2,b1]]){
      for(let [j,p,k,q] of [[p1,q1,p2,q2],[p2,q2,p1,q1]]){
        let h=mid(i,j,p);
        s+=sign*(vir.includes(h)?-T.get([i,h,j,p].join()):T.get([h,a,k,q].join()));
      }
    }
    return s/tr.D;
  }
  return {N,M,count,eHF,err,sym,apply,sea,O,pairs,triples,wave,formula};
}
function asNorm(x){return Math.sqrt(dot(x,x));}
function predict(L,Y,n,us){
  const {N,M,count,eHF,err,sym,apply,sea,O,pairs,triples,wave,formula}=basis(L,Y,n);
  let F=pairs.map(p=>wave(p.terms));
  const trials=[];
  for(let U of us){
    const H=v=>apply(v,U);
    let x=vec(O.length); x[0]=-.12*U**.8;
    function state(){
      let J=sum(x,O).map(Math.exp),P=mul(J,sea),norm=asNorm(P);
      return [J.map(v=>v/norm),P.map(v=>v/norm)];
    }
    for(let it=0;it<6;it++){
      const P=state()[1],V=[P,...O.map(o=>mul(o,P))];
      const {c}=ritz(V,H),den=dot(P,sum(c,V));
      let step=c.slice(1).map(z=>z/den),limit=Math.max(...step.map(Math.abs));
      axpy(x,1/Math.max(1,limit),step);
      if(limit<1e-4)break;
    }
    let [J,P]=state();
    function trial(name,v,j){
      let norm=asNorm(v);
      v=v.map(z=>z/norm);j=j.map(z=>z/norm);
      let c0=dot(v,sea),T=new Map(),num=0,den=0;
      pairs.forEach((p,i)=>{
        let a=dot(v,F[i])/c0/Math.sqrt(p.terms.length);
        for(let [,a1,a2] of p.terms)T.set([...a1,...a2].join(),a);
        num+=p.terms.length*p.D*a**3;den+=p.terms.length*a*a;
      });
      trials.push({U,name,v,j,c0,T,g:-N*num/den,W:vec(M),coeff:[]});
    }
    trial("J",P,J);
    let V=[P,...F.map(f=>mul(f,J))],{c}=ritz(V,H);
    trial("J+pairs",sum(c,V),J.map(z=>z*c[0]));
  }
  for(let t of triples){
    let f=wave(t.terms);
    for(let r of trials){
      let a=Math.sqrt(t.terms.length)*formula(r.T,t)*r.g/N-dot(f,r.v)/r.c0;
      r.coeff.push(a);axpy(r.W,a,f);
    }
  }
  let results=trials.map(({U,name,v,j,g,W,c0,coeff})=>{
    let wt=mul(j,W),u=axpy(v.slice(),1,wt),e0=dot(v,apply(v,U)),e1=dot(u,apply(u,U))/dot(u,u);
    let wrong=axpy(v.slice(),-1,wt),flip=dot(wrong,apply(wrong,U))/dot(wrong,wrong);
    assert(Number.isFinite(e1+e0+flip),"energy");
    return {U,name,g,c0,parent:e0,unit:e1,opposite:flip,gainPerSite:(e0-e1)/N};
  });
  return {L,Y,n,N,configurations:count**2,M,eHF,err,sym,pairOrbits:pairs.length,tripleOrbits:triples.length,results};
}
const hubbardCases=[
  [3,3,5,[2,4,8]],[4,3,3,[2,4,8]],[5,3,3,[2,4,8]],[4,4,5,[2,4,8,3,6]]
];

if (typeof module !== "undefined") {
  module.exports={basis, predict, hubbardCases, dot, axpy, asNorm, vec, seq, assert};
  if(require.main===module) console.log(JSON.stringify(hubbardCases.map(c=>predict(...c)),null,2));
}
