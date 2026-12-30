// Separate post-prediction reference in the sea symmetry sector.
// Lanczos from the same nonzero seed. A variational check, not a proof
// that no other sector has a lower energy.
"use strict";
const {basis,dot,axpy,asNorm,vec,hubbardCases}=require("./hubbard.js");
function reference(L,Y,n,us){
  const {apply,sea,M}=basis(L,Y,n);
  return us.map(U=>{
    let q=sea.slice(),p=vec(M),b=0;
    const di=[],off=[],checks=[];
    for(let it=1;it<=100;it++){
      const v=axpy(apply(q,U),-b,p),a=dot(q,v);
      axpy(v,-a,q);
      di.push(a); off.push(b); b=asNorm(v);
      if(it%20===0 || b<1e-12){
        let lo=-100,hi=100;
        for(let step=0;step<60;step++){
          const x=(lo+hi)/2;
          let pivot=di[0]-x;
          for(let j=1;j<it&&pivot>0;j++)pivot=di[j]-x-off[j]**2/pivot;
          if(pivot<=0)hi=x;else lo=x;
        }
        checks.push({it,e:(lo+hi)/2});
      }
      if(b<1e-12)break;
      p=q; q=v;
      for(let k=0;k<M;k++)q[k]/=b;
    }
    return {L,Y,n,U,checks};
  });
}
if(require.main===module) console.log(JSON.stringify(hubbardCases.flatMap(c=>reference(...c)),null,2));
