function localCheck(r){
 let states=[],pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},mir=x=>{let y=0;for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(x>>(4*a+b)&1)y|=1<<(4*a+3-b);return y};for(let x=0;x<65536;x++)if(pop(x)===8)states.push(x);
 let rep=x=>Math.min(x,mir(x),65535^x,65535^mir(x)),reps=[...new Set(states.map(rep))].sort((a,b)=>a-b),ix=new Map(reps.map((x,i)=>[x,i]));
 if(reps.length!==3299||r.v.length!==3299||states.length!==12870||r.v.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error("witness");
 let E=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++){let i=4*y+x;if(x+1<4)E.push([i,i+1,r.H[y]]);if(y+1<4){if(r.V[y][x]!==r.V[y][3-x])throw Error("reflection");E.push([i,i+4,r.V[y][x]])}}
 if(E.length!==24||E.some(e=>!Number.isSafeInteger(e[2])||e[2]<0))throw Error("edges");
 let q=r.v.map(BigInt),Q=new Map(states.map(m=>[m,q[ix.get(rep(m))]])),lo=null,loWord=null,hi=null,denom=1000000000n,ce=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
 for(let x of states){let v=Q.get(x),h=0n;for(let [a,b,w]of E){let same=((x>>a)&1)===((x>>b)&1);h+=BigInt(w)*(same?v:-v-2n*Q.get(x^(1<<a)^(1<<b)))}let f=ce(h*denom,v);if(lo===null||f<lo){lo=f;loWord=x}if(hi===null||f>hi)hi=f}if(String(lo)!==r.lo)throw Error("floor");
 return{lo:String(lo),hi:String(hi),loWord,states:states.length,orbits:reps.length};
}
function coverAlt(W,M,kind,cache){
 let key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(),edges=new Map();for(let x=0;x<W;x++)for(let y=0;y<M;y++){let i=x+W*y;edges.set(key(i,(x+1)%W+W*y),0);if(y<M-1)edges.set(key(i,i+W),0)}
 // Direct window incidence sets rather than incremental count arrays.
 let starts=Array.from({length:M-3},(_,i)=>i),rowCount=y=>starts.filter(t=>t<=y&&y<t+4).length,vertCount=y=>starts.filter(t=>t<=y&&y+1<t+4).length,den=144,total=0n,seen=new Set(),hist={};
 for(let t of starts){let H=[],V=[];for(let y=0;y<4;y++){let g=t+y;if(kind==="balanced"){let degree=(g===0||g===M-1)?1:2;let c=(y>0?1/vertCount(g-1):0)+(y<3?1/vertCount(g):0);H.push(Math.round(den*c/(degree*3)))}else H.push(den/3/rowCount(g));
 if(y<3)V.push(Array.from({length:4},(_,x)=>kind==="balanced"?den*(x===0||x===3?1:2)/6/vertCount(g):den/4/vertCount(g)))}
 if([...H,...V.flat()].some(x=>!Number.isSafeInteger(x)))throw Error("integer");
 let a=JSON.stringify([H,V]),b=JSON.stringify([H.slice().reverse(),V.slice().reverse()]),k=a<b?a:b,c=cache[k];if(!c)throw Error("cache");total+=BigInt(c.lo)*BigInt(W);hist[k]=(hist[k]||0)+1;seen.add(k);
 for(let x=0;x<W;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){let i=(x+z)%W+(t+y)*W;if(z<3){let e=key(i,(x+z+1)%W+(t+y)*W);if(!edges.has(e))throw Error("bond");edges.set(e,edges.get(e)+H[y])}if(y<3){let e=key(i,i+W);if(!edges.has(e))throw Error("bond");edges.set(e,edges.get(e)+V[y][z])}}}
 if(edges.size!==W*(2*M-1)||[...edges.values()].some(v=>v!==den))throw Error("cover");let D=4n*BigInt(den)*1000000000n,N=BigInt(W*M),starN=-BigInt(3*M-1),starD=4n*BigInt(M),gainN=total*starD-starN*D*N,gainD=D*N*starD;
 return{W,M,kind,checks:seen.size*12870,bonds:edges.size,windows:starts.length*W,num:String(total),den:String(D),gainNumerator:String(gainN),gainDenominator:String(gainD),hist};
}