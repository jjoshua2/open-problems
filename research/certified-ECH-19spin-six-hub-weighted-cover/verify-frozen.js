
function verifyFrozenTree6(input,sources){const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),{shape,w,q,cert,covers}=input,expected=tree6Setup();
 if(!eq(shape.edges,expected.edges)||!eq(shape.count,expected.count)||shape.n!==19||w.reduce((s,x,i)=>s+x*shape.count[i],0)!==18000)throw Error("shape");
 let actual=weightedCert(shape,w,q,60000);if(!eq(actual,cert))throw Error("exact row receipt");
 let cv=[];for(let L of [2,4,6,8]){let src=sources[L];if(src.model!=="Heisenberg"||src.n_sites!==5*L*L||src.boundary!=="P")throw Error("source");try{cv.push(cover6(makeGraph(L),shape,w))}catch(e){if(L!==2||e.message!=="tree6 alias")throw e;cv.push({L,rejected:e.message})}}if(!eq(cv,covers))throw Error("cover receipt");
 let rejects=[];for(let i=0;i<2;i++){let x=JSON.parse(JSON.stringify(shape)),v=q.slice();if(i===0)v[0]=0;else x.gens[0][0]=1;try{weightedCert(x,w,v,60000);throw Error("accepted malformed")}catch(e){if(e.message==="accepted malformed")throw e;rejects.push(e.message)}}
 let a=BigInt(cert.rawRatio[0]),b=BigInt(cert.rawRatio[1])*60000n,oldN=-8946751059n,oldD=18788162500n;if(a*oldD*2000n < b*oldN*2000n+b*oldD)throw Error("material");
 return {actual,cv,rejects,gain:"22330869918701/39516465812400000",lower:"-100036651/210326400",rawTotals:["-100036651/657270","-100036651/292120","-200073302/328635"]}
}
