
function verifyV1LocalGlobal(w,source,W,P){
 const ck=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 ck(source.model==="tV"&&source.lattice==="square"&&source.n_sites===64&&source.boundary==="P"&&source.params.Nf===32&&source.params.V===1,"source");ck(w.q===100000&&w.Q===24&&w.V===1,"gauge");
 let s=tvSetup(w),plan=plannedBlocks(),dims={},entries=0,ncols=0,rows=[];ck(plan.length===25&&W.length===20&&P.length===20,"count");
 for(let i=5;i<25;i++){let z=plan[i],x=W[i-5],b=s.block(z.n,z.chars);ck(x.i===i&&x.n===z.n&&eq(x.chars,z.chars)&&eq(x.rep,b.rep)&&eq(x.sizes,b.sizes),"block "+i);ck(x.scale===262144&&x.vec.every(q=>q.every(Number.isSafeInteger)),"scale");let q=profileWitness(s,P.find(a=>a.i===i));for(let k of ["i","n","chars","cut","scale","rep","sizes","vec"])ck(eq(q[k],x[k]),"exact proposal field "+i+" "+k);let p=exactLocalPSDDirected(b,x.cut,x.vec,x.p.reserve);ck(p.pass&&x.p.pass,"local PSD "+i);dims[z.n]=(dims[z.n]||0)+(z.chars.x===z.chars.y?1:2)*b.rep.length;entries+=p.entries;ncols+=x.vec.length;rows.push({i,p});if(typeof notify==="function")notify({i,p})}
 ck(eq(dims,{6:8008,7:11440,8:12870}),"rank completeness");let G=v1FourierCoverage(w);ck(G.lower==="-1216548933174571772731/2400000000000000000000"&&G.residual==="-48840977724857257577/800000000000000000000","Fourier coverage");
 return {dims,entries,ncols,rows,global:G,neededJoint:"Exact weighted joint all n8..10 and PH, same integer vectors; separate verifier/receipts."}
}
