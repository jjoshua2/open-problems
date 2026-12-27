
function independentSetup(w){
 const M=65536,P=new Uint8Array(M);for(let i=1;i<M;i++)P[i]=P[i>>1]+(i&1);
 const parity=(x)=>P[x]&1,mask=a=>a.reduce((v,i)=>v+(1<<i),0);
 const terms=w.coeff.map(([kind,h,z,c])=>({kind,a:h[0],b:h[1],z:mask(z),c}));
 if(terms.some(t=>t.kind==="K"&&((t.z>>t.a&1)||(t.z>>t.b&1))))throw Error("noncommuting spectator");
 const mapActions={};
 for(let name of ["x","y","s","p"]){
  const dst=new Uint16Array(M),sg=new Int8Array(M);
  for(let m=0;m<M;m++){let perm=[];for(let i=0;i<16;i++)if(m>>i&1){let x=i%4,y=i>>2;perm.push(name==="x"?3-x+4*y:name==="y"?x+4*(3-y):name==="s"?y+4*x:i)}
   if(name==="p"){let d=M-1,s=1;for(let k=perm.length-1;k>=0;k--){let i=perm[k];if((i%4+(i>>2)+P[d&((1<<i)-1)])&1)s=-s;d^=1<<i}dst[m]=d;sg[m]=s}
   else{let d=0,v=0;for(let i=0;i<perm.length;i++){d|=1<<perm[i];for(let j=0;j<i;j++)v+=+(perm[j]>perm[i])}dst[m]=d;sg[m]=v&1?-1:1}
  }mapActions[name]={dst,sg};
 }
 function row(m){let a=new Map;for(const t of terms){let val=t.c*(parity(t.z&m)?-1:1);if(t.kind==="Z")a.set(m,(a.get(m)||0)+val);else{
 let i=t.a,j=t.b;if((m>>i&1)===(m>>j&1))continue;if(!(m>>i&1))[i,j]=[j,i];
 let q=m^(1<<i),s=(P[m&((1<<i)-1)]+P[q&((1<<j)-1)])&1,y=q^(1<<j);
 a.set(y,(a.get(y)||0)+(s?val:-val));
 }}return a}
 const cache=new Array(M);function R(m){return cache[m]??(cache[m]=row(m))}
 // Explicit commutation, no representative-only assumption.
 let checked=0;for(let m=0;m<M;m++){let r=R(m);for(let {dst,sg}of Object.values(mapActions)){if(dst[dst[m]]!==m||sg[m]*sg[dst[m]]!==1)throw Error("not involution");let s=R(dst[m]);for(let [y,v]of r){if((s.get(dst[y])||0)!==v*sg[m]*sg[y])throw Error("commutation");checked++}}}
 function block(n,chars){
  let ix=new Int32Array(M).fill(-2),si=new Int8Array(M),rep=[],sizes=[],members=[];
  for(let m=0;m<M;m++){if(P[m]!==n||ix[m]!==-2)continue;let orbit=[m],pairs=new Map([[m,1]]),bad=false;for(let j=0;j<orbit.length;j++)for(let [a,ch]of Object.entries(chars)){let t=orbit[j],u=mapActions[a].dst[t],z=pairs.get(t)*mapActions[a].sg[t]*ch;if(pairs.has(u)){if(pairs.get(u)!==z)bad=true}else{orbit.push(u);pairs.set(u,z)}}for(let [t,z]of pairs){ix[t]=bad?-1:rep.length;si[t]=bad?0:z}if(!bad){rep.push(m);sizes.push(orbit.length);members.push(orbit)}}
  // Full summed bra/ket action, independently not using weighted representative.
  let H=members.map((group,i)=>{let row=new Map;for(let m of group)for(let [y,v]of R(m)){let j=ix[y];if(j>=0)row.set(j,(row.get(j)||0)+v*si[m]*si[y])}return row});
  for(let i=0;i<H.length;i++)for(let [j,v]of H[i])if(v!==(H[j].get(i)||0)||!Number.isSafeInteger(v))throw Error("H symmetry");
  return {rep,sizes,H}
 }
 return {block,checked}
}
function independentPSD(s,wit){
 let b=s.block(wit.n,wit.chars),n=b.rep.length;if(JSON.stringify(b.rep)!==JSON.stringify(wit.rep)||JSON.stringify(b.sizes)!==JSON.stringify(wit.sizes))throw Error("orbit mismatch");
 let R=BigInt(wit.scale)**2n,F=1048576,FS=BigInt(F)**2n,vec=wit.vec.map(v=>v.map((x,i)=>BigInt(x)*BigInt(b.sizes[i]))),T=(i,j)=>{let z=BigInt(b.H[i].get(j)||0)-(i===j?BigInt(wit.cut)*BigInt(b.sizes[i]):0n);z*=R;for(let q of vec)z+=q[i]*q[j];return z};
 // Reverse basis order factor, proposal arithmetic unconstrained. Independent proof checks integer factor.
 let A=Array.from({length:n},(_,i)=>Float64Array.from({length:i+1},(_,j)=>Number(T(n-1-i,n-1-j))/Number(R)-(i===j?10:0)));
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j];for(let k=0;k<j;k++)v-=a[k]*c[k];if(i===j){if(!(v>0))throw Error("proposal fail");a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 let H=Array.from({length:n},(_,i)=>new Int32Array(i+1)),L=Array.from({length:n},(_,i)=>new Int32Array(i+1)),base=65536,h=0,l=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(F*A[i][j]);if(!Number.isSafeInteger(z))throw Error("factor");H[i][j]=Math.floor(z/base);L[i][j]=z-base*H[i][j];h=Math.max(h,Math.abs(H[i][j]));l=Math.max(l,L[i][j])}
 if(n*h*h>=2**52||2*n*h*l>=2**52||n*l*l>=2**52)throw Error("limb guard");
 let margins=Array(n).fill(0n),entries=0;
 for(let i=0;i<n;i++){let a=H[i],b=L[i];for(let j=0;j<=i;j++){let c=H[j],d=L[j],hh=0,hl=0,ll=0;for(let k=0;k<=j;k++){hh+=a[k]*c[k];hl+=a[k]*d[k]+b[k]*c[k];ll+=b[k]*d[k]}if(![hh,hl,ll].every(Number.isSafeInteger))throw Error("dot");
 let exact=(BigInt(hh)*65536n+BigInt(hl))*65536n+BigInt(ll),v=T(n-1-i,n-1-j)*FS-R*exact;entries++;
 if(i===j)margins[i]+=v;else{let abs=v<0n?-v:v;margins[i]-=abs;margins[j]-=abs}
 }}
 let min=margins.reduce((a,b)=>a<b?a:b);return {i:wit.i,n,entries,commutationChecks:s.checked,rank:vec.length,cut:wit.cut,h,l,marginNum:String(min),marginDen:String(R*FS),marginApprox:Number(min)/Number(R*FS),pass:min>0n}
}