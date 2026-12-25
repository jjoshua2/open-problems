// Exact BigInt verification; run with Node.js. No floating-point arithmetic used for claims.
function verify() {
  const S=10n**30n;
  const ceil=(a,b)=>(a+b-1n)/b;
  const M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?((i===0||i===3)?-3n:3n):((i^j)===1||(i^j)===2)?-2n:0n));
  const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));
  const mul=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((u,v,k)=>u+v*B[k][j],0n)));
  const sub=(A,e)=>A.map((row,i)=>row.map((v,j)=>v-e*I[i][j]));
  const eq=(a,b,m)=>{if(a!==b)throw Error(m);};
  const yes=(a,m)=>{if(!a)throw Error(m);};
  const es=[-5n,-3n,3n,5n],weights=[4n,5n,0n,1n];
  // Projector Q_i = product (M - e_j I)/(e_i-e_j).
  const P=es.map((e,i)=>{
    let den=1n,num=I;
    for(let j=0;j<4;j++)if(i!==j){num=mul(num,sub(M,es[j]));den*=e-es[j];}
    eq(num.reduce((s,row,k)=>s+row[k],0n),den,"multiplicity");
    eq(5n*(num[0][0]+num[3][3]),weights[i]*den,"noncommuting A spectral weight");
    const mp=mul(M,num);
    for(let j=0;j<4;j++)for(let k=0;k<4;k++)eq(mp[j][k],e*num[j][k],"spectral equation");
    return {num,den};
  });
  const D=P.reduce((x,p)=>x*p.den,1n);
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)eq(P.reduce((z,p)=>z+p.num[i][j]*(D/p.den),0n),D*I[i][j],"resolution identity");
  yes(M[0][1]!==0n,"event projector does not commute with H");
  function expQ(n,d){
    const neg=n<0n;if(neg)n=-n;
    let lo=S,hi=S,tl=S,th=S;
    for(let k=1n;k<=100n;k++){tl=tl*n/(d*k);th=ceil(th*n,d*k);lo+=tl;hi+=th;}
    yes(n<101n*d,"positive tail ratio");
    // Remaining positive Taylor terms <= term100 * q/(1-q), q=n/(101d).
    hi+=ceil(th*n,101n*d-n);
    return neg?[S*S/hi,ceil(S*S,lo)]:[lo,hi];
  }
  function at(tn,td){
    let za=[0n,0n],zb=[0n,0n],na=[0n,0n],nb=[0n,0n];
    for(let i=0;i<4;i++){
      let z=expQ(-es[i]*td,3n*tn);
      for(let [Z,N,W] of [[za,na,weights[i]],[zb,nb,5n-weights[i]]]){
        for(let k=0;k<2;k++)Z[k]+=W*z[k];
        N[0]+=es[i]*W*z[es[i]<0n?1:0];
        N[1]+=es[i]*W*z[es[i]<0n?0:1];
      }
    }
    return {za,zb,na,nb};
  }
  const a=at(1n,8n),b=at(1n,4n),c=at(3n,4n),d=at(3n,2n),e=at(2n,1n);
  yes(a.na[1]<0n && b.nb[1]<0n && e.na[1]<0n && c.nb[1]<0n,"conditional energy signs");
  yes(a.na[0]*b.zb[1]>b.nb[1]*a.za[0],"positive derivative over [1/8,1/4]");
  yes(e.na[1]*c.zb[0]<c.nb[0]*e.za[1],"negative derivative over [3/4,2]");
  yes(d.za[0]>3n*d.zb[1] && e.za[1]<3n*e.zb[0],"unique p=3/4 crossing on [3/2,2]");
  return "PASS: exact spectral weights, noncommutation, opposite derivative signs on two intervals, unique local p=3/4 crossing in (3/2,2).";
}
if(typeof console!=="undefined")console.log(verify());
