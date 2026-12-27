
function verifyV4LocalGlobal(w,source,W,P){
 const ck=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 ck(source.model==="tV"&&source.lattice==="square"&&source.n_sites===64&&source.boundary==="P"&&source.params.Nf===32&&source.params.V===4,"source");ck(w.q===100000&&w.Q===24&&w.alpha===w.q&&w.V===4,"gauge");
 let s=tvSetup(w),plan=plannedBlocks(),dims={},entries=0,ncols=0,rows=[];ck(plan.length===25&&W.length===20&&P.length===20,"count");
 for(let i=5;i<25;i++){let z=plan[i],x=W[i-5],b=s.block(z.n,z.chars);ck(x.i===i&&x.n===z.n&&eq(x.chars,z.chars)&&eq(x.rep,b.rep)&&eq(x.sizes,b.sizes),"block "+i);ck(x.scale===262144&&x.vec.every(q=>q.every(Number.isSafeInteger)),"scale");let q=profileWitness(s,P.find(a=>a.i===i));for(let k of ["i","n","chars","cut","scale","rep","sizes","vec"])ck(eq(q[k],x[k]),"exact proposal field "+i+" "+k);let p=exactLocalPSDDirected(b,x.cut,x.vec,x.p.reserve);ck(p.pass&&x.p.pass,"local PSD "+i);dims[z.n]=(dims[z.n]||0)+(z.chars.x===z.chars.y?1:2)*b.rep.length;entries+=p.entries;ncols+=x.vec.length;rows.push({i,p});if(typeof notify==="function")notify({i,p})}
 ck(eq(dims,{6:8008,7:11440,8:12870}),"rank completeness");let G=exactCoverageAndRanks(w),outside=G.rank.filter(r=>r.n<=7||r.n>=13);ck(Math.min(...outside.map(r=>r.reserve))===36608,"outside rank");ck(G.counts.keys===7360&&G.counts.nonzero===256&&G.counts.hopping===128&&G.counts.density===128&&G.B===-10449311,"global coverage");
 return {dims,entries,ncols,rows,global:{counts:G.counts,outside,T:9600,B:G.B,target:2*G.B+9600,lower:"-844511/4800000",total:"-844511/75000",gain:"1/1000"},neededJoint:"Exact weighted joint all n8..10 and PH, same integer vectors; separate verifier/receipts."}
}
