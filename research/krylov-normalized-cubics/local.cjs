// Standalone evaluator for real trial states. Every amplitude in one call must
// use a common scale. No division by the parent. visit(x, emit) enumerates
// row H[x,:], including the diagonal exactly once, via emit(y, Hxy).
"use strict";

function terms(z) {
  const a=Math.max(...z.map(Math.abs)), t=[];
  if(!Number.isFinite(a)) throw Error('nonfinite coordinate');
  const v=z.map(x=>a?x/a:0), d=v.reduce((s,x)=>s+x*x,0)||1;
  for(let i=0;i<z.length;i++) for(let j=Math.max(1,i);j<z.length;j++)
    for(let k=j;k<z.length;k++) t.push(a*v[i]*v[j]*v[k]/d);
  return t;
}

function rowFeatures(x, amplitude, visit, model) {
  const {a0,b1,a1,b2,scale}=model;
  if(!(b1>0 && b2>0)) throw Error('reduce the Krylov order on breakdown');
  function first(y) {
    const u=amplitude(y);
    let r=-a0*u, diagonal=0;
    visit(y,(z,h)=>{ r+=h*amplitude(z); if(y===z) diagonal+=h; });
    const v=r/b1;
    const d=model.bounds ? (2*diagonal-model.bounds[0]-model.bounds[1])/
      (model.bounds[1]-model.bounds[0]) : 0;
    return [u,v,...terms([u,scale*v]),d];
  }
  const at=first(x), [u,v,f,g,d]=at;
  let s=-b1*u-a1*v, hf=0, hg=0, hd=0, hd2=0;
  visit(x,(y,h)=>{
    const r=y===x?at:first(y);
    s+=h*r[1]; hf+=h*r[2]; hg+=h*r[3];
    hd+=h*r[4]*r[0]; hd2+=h*r[4]*r[4]*r[0];
  });
  const w=s/b2;
  const prefix=[u,v,w];
  if(model.bounds) {
    for(let k=1;k<=3;k++) {
      prefix.push(u*d**k,v*d**k,w*d**k);
      if(k<3) prefix.push(k===1?hd:hd2);
    }
  }
  return [...prefix,...terms([u,scale*v,scale*w]),f,g,hf,hg];
}

function evaluate(x, amplitude, visit, model) {
  const f=rowFeatures(x,amplitude,visit,model);
  if(model.weights.length!==f.length) throw Error('unexpected number of coefficients');
  return f.reduce((y,v,i)=>y+v*model.weights[i],0);
}

module.exports={terms,rowFeatures,evaluate};
