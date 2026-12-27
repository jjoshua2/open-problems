
function verifyV4Joint(P,W,receipts,ns=[8,9,10]){
 let x=buildWitnesses(P),states=x.s.all(x.w),eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);if(states.length!==156||W.length!==20)throw Error("completeness");
 for(let i=0;i<20;i++){let w=W[i];for(let k of ["i","n","chars","rep","sizes","vec","cut","scale"])if(!eq(w[k],x.w[i][k]))throw Error("q mismatch "+i+" "+k);if(!w.p.pass)throw Error("local proof status")}
 let out=[];for(let n of ns){let g=weightedJoint(x.s,states,n),p=[-1,1].map(sign=>psdJoint(g,sign)),r=summaryJoint(g,p),old=receipts.find(a=>a.n===n);if(!p.every(a=>a.pass)||!eq(r,old))throw Error("joint receipt mismatch "+n);out.push({n,k:g.k,proof:p.map(({sign,pass,min,den})=>({sign,pass,min,den})),hash:r.gramFNV});if(typeof notify==="function")notify(out[out.length-1])}
 return out;
}
