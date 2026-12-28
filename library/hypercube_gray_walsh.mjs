// Exact combinatorial transfer helper. No Hamiltonian matrix or physical gap claim.
export function grayCube(d) {
  if (!Number.isInteger(d) || d<1 || d>3) throw Error("tested dimensions 1..3");
  const n=4**d, bits=2*d, gray=[0,1,3,2];
  const dig=(x,j)=>(x>>(2*j))&3;
  const mask=x=>Array.from({length:d},(_,j)=>gray[dig(x,j)]<<(2*j)).reduce((a,b)=>a|b,0);
  const pop=x=>{let s=0;for(;x;x>>=1)s+=x&1;return s};
  const h=(x,y)=>pop(mask(x)^mask(y));
  const edges=(x,y,periodic=true)=>{let diff=0;for(let j=0;j<d;j++){let a=Math.abs(dig(x,j)-dig(y,j));if(a===0)continue;if(a!==1&&!(periodic&&a===3))return false;diff++}return diff===1};
  const weight=k=>Array.from({length:d},(_,j)=>[0,1,2,1][dig(k,j)]).reduce((a,b)=>a+b,0);
  let edgeChecks=0,openFailures=0;
  for(let x=0;x<n;x++) for(let y=0;y<n;y++) {
    if(edges(x,y)!==(h(x,y)===1)) throw Error("periodic graph mismatch");
    if(edges(x,y,false)!==(h(x,y)===1)) openFailures++;
    edgeChecks++;
  }
  const phases=[[1,0],[0,1],[-1,0],[0,-1]];
  const phase=(k,x)=>Array.from({length:d},(_,j)=>dig(k,j)*dig(x,j)).reduce((a,b)=>a+b,0)&3;
  let transformChecks=0;
  const counts=Array(bits+1).fill(0), supports=Array(bits+1).fill(0);
  // Direct Gaussian-integer Fourier/Walsh transform, no approximate trig.
  for(let k=0;k<n;k++){
    const r=weight(k); counts[r]++;
    let norm=0,nonzero=0;
    for(let a=0;a<n;a++){
      let re=0,im=0;
      for(let x=0;x<n;x++){
        const s=(pop(a&mask(x))&1)?-1:1;
        const p=phases[phase(k,x)];re+=s*p[0]; im+=s*p[1];transformChecks++;
      }
      if(re||im){if(pop(a)!==r)throw Error("Walsh support mismatch");nonzero++}
      norm+=re*re+im*im;
    }
    if(norm!==n*n)throw Error("unitarity mismatch");
    supports[r]+=nonzero;
  }
  // Independent shell transform: Krawtchouk polynomial by direct character sums.
  const choose=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v};
  let shellChecks=0;
  for(let a=0;a<n;a++)for(let s=0;s<=bits;s++){
    let direct=0;
    for(let x=0;x<n;x++)if(pop(x)===s)direct+=(pop(a&x)&1)?-1:1;
    let poly=0;const r=pop(a);
    for(let j=0;j<=s;j++)poly+=(j&1?-1:1)*choose(r,j)*choose(bits-r,s-j);
    if(direct!==poly)throw Error("shell transform mismatch");shellChecks++;
  }
  for(let r=0;r<=bits;r++)if(counts[r]!==choose(bits,r))throw Error("class cardinality");
  return {d,n,bits,edgeChecks,openFailures,transformChecks,shellChecks,counts,supports};
}
export function selfTest(){return [1,2,3].map(grayCube)}
