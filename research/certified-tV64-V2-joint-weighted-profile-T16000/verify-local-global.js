
function verifyProfileLocalAndGlobal(w,source,W,P,oldW){
 const ck=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 ck(source.model==="tV"&&source.lattice==="square"&&source.n_sites===64&&source.boundary==="P"&&source.params.Nf===32&&source.params.V===2,"source");ck(w.q===100000&&w.Q===24&&w.alpha===w.q&&w.V===2,"gauge");
 let s=tvSetup(w),plan=plannedBlocks(),dims={},entries=0,ncols=0,rows=[];ck(plan.length===25&&W.length===25&&P.length===20&&oldW.length===5,"count");
 for(let i=0;i<25;i++){let z=plan[i],x=W[i],b=s.block(z.n,z.chars);ck(x.i===i&&x.n===z.n&&eq(x.chars,z.chars)&&eq(x.rep,b.rep)&&eq(x.sizes,b.sizes),"block "+i);ck(x.scale===262144&&x.vec.every(q=>q.every(Number.isSafeInteger)),"scale");let p;
 if(i<5){ck(eq(x,oldW[i]),"old witness identity");ck(x.cut===-6118912,"old cut");p=x.p.method==="IEEE754 forward-dot outward integer error"?exactLocalPSDDirected(b,x.cut,x.vec,x.p.reserve):exactLocalPSD(b,x.cut,x.vec,x.p.marginApprox>1?10:1)}
 else{let q=profileWitness(s,P.find(a=>a.i===i));for(let k of ["i","n","chars","cut","scale","rep","sizes","vec"])ck(eq(q[k],x[k]),"proposal exact integer equality "+i+" "+k);p=exactLocalPSDDirected(b,x.cut,x.vec,x.p.reserve)}
 ck(p.pass&&x.p.pass,"exact local PSD "+i);dims[z.n]=(dims[z.n]||0)+(z.chars.x===z.chars.y?1:2)*b.rep.length;entries+=p.entries;ncols+=x.vec.length;rows.push({i,p});if(typeof notify==="function")notify({i,p})}
 ck(eq(dims,{5:4368,6:8008,7:11440,8:12870}),"rank completeness");let G=exactCoverageAndRanks(w),outside=G.rank.filter(r=>r.n<=5||r.n>=15);ck(Math.min(...outside.map(r=>r.reserve))===130966,"outside rank");ck(G.counts.keys===8128&&G.counts.nonzero===256&&G.counts.hopping===128&&G.counts.density===128&&G.B===-6268912,"global coverage");
 return {dims,entries,ncols,rows,global:{counts:G.counts,outside,T:16000,B:G.B,target:2*G.B+16000,lower:"-91307/300000",total:"-182614/9375",gain:"1/2000"},neededJoint:"Exact weighted joint all n6..10 and PH, same integer vectors; separate verifier/receipts."}
}
