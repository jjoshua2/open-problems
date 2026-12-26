function altGeometry(sel,counts,cross,priorCount,priorCross){
 const R=[ [1,4],[3,8],[1,2],[5,8],[3,4],[9,10],[19,20],[1,1] ],sep=[[2,1],[5,2],[3,1]],pLo=3141592653589793n,pHi=3141592653589794n,ps=1000000000000000n;
 const ltSquare=(a,b)=>BigInt(a)*BigInt(a)*ps < BigInt(b)*BigInt(b)*pLo;
 let countRows=[],windows=[],relations=[],lattices=[];
 for(let x of sel.rows){let N=Number(x.id.split("_")[1]),[a,b]={26:[5,1],37:[6,1],58:[7,3]}[N];if(a*a+b*b!==N)throw Error("det");let mod=i=>(i%N+N)%N,key=(i,j)=>mod(i)+","+mod(j);
 let seen=new Set([key(0,0)]),q=[[0,0]];for(let i=0;i<q.length;i++)for(let [u,v] of [[a,-b],[b,a],[-a,b],[-b,-a]]){let z=[mod(q[i][0]+u),mod(q[i][1]+v)],k=key(...z);if(!seen.has(k)){seen.add(k);q.push(z)}}
 if(seen.size!==N)throw Error("quotient");
 let first=[[a,-b],[-a,b],[b,a],[-b,-a]].map(z=>key(...z));if(new Set(first).size!==4||first.includes(key(0,0)))throw Error("first shell");
 // reciprocal character orthogonality: all characters h,k mod N, nontrivial if generator dot nonzero mod N; exactly N chars trivial on orbit
 let reciprocal=0;for(let h=0;h<N;h++)for(let k=0;k<N;k++)if(mod(h*a-k*b)===0&&mod(h*b+k*a)===0)reciprocal++;
 if(reciprocal!==N)throw Error("dual");lattices.push({id:x.id,N,det:N,cosets:seen.size,first:4,dualCharacterResidues:reciprocal});
 for(let [r,d] of R){let lab=d===1?String(r):r+"/"+d,prior=priorCount.find(z=>z.id===x.id&&z.R===lab),original=counts.find(z=>z.id===x.id&&z.R===lab);if(!prior||!original)throw Error("count match");
 // geometric injective relative support p>4R, first neighbor iff diameter >=sqrtπ, second sqrt(2π) beyond.
 if(BigInt(N)*pLo*BigInt(d*d)<=BigInt(16*r*r)*ps)throw Error("injectivity");
 let zero=BigInt(4*r*r)*ps<BigInt(d*d)*pLo,second=BigInt(4*r*r)*ps<BigInt(2*d*d)*pLo;if(!second)throw Error("second");
 // Var upper = μ + 4μ(1-sqrtπ/(2R)) - μ²; strict below μ−μ²/N iff 4(1−sqrtπ/(2R)) < μ(1−1/N).
 // equivalently sqrtπ > 2R(1− μ(1−1/N)/4), exact rational squared.
 let n=BigInt(N),rr=BigInt(r),dd=BigInt(d),numer=2n*rr*(4n*dd*dd*n-rr*rr*(n-1n)),denom=dd*4n*dd*dd*n;
 let strict=zero||numer>0n&&numer*numer*ps<denom*denom*pLo;if(!strict||zero!==original.zero||!original.binomial)throw Error("count cap");
 countRows.push({id:x.id,R:lab,zero,strict,priorBinomial:prior.binomial});}
 for(let [r,d] of R.slice(0,4))for(let [m,n] of sep){let aOverR=n===1?String(m):m+"/"+n,rl=r+"/"+d,anum=BigInt(r*(m+2*n)),aden=BigInt(d*n);
 let geometry=4n*anum*anum*ps<BigInt(N)*pLo*aden*aden;if(!geometry)throw Error("window geometry");
 let empty=anum*anum*ps<aden*aden*pLo,old=cross.find(z=>z.id===x.id&&z.R===rl&&z.aOverR===aOverR);
 if(old&&old.oldNegative&&!empty)throw Error("prior negative");
 let row={id:x.id,R:rl,aOverR,empty,geometry};windows.push(row);if(old)relations.push({...row,oldNegative:old.oldNegative,oldBelowIid:old.oldBelowIid});
 }
 }
 return{lattices,counts:countRows,windows,relations,summary:{count:countRows.length,zeroFactorial:countRows.filter(x=>x.zero).length,priorBinomial:countRows.filter(x=>x.priorBinomial).length,windows:windows.length,zeroCross:windows.filter(x=>x.empty).length,priorMatches:relations.length,priorNegative:relations.filter(x=>x.oldNegative).length,priorZero:relations.filter(x=>x.empty).length}};
}