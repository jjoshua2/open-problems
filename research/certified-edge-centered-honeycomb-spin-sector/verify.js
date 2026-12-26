function makeGraph(L){
 const N=5*L*L,site=(x,y,a)=>5*((((x%L)+L)%L)*L+((y%L)+L)%L)+a,edges=[],hub=[],edgeSites=[];
 for(let x=0;x<L;x++)for(let y=0;y<L;y++){hub.push(site(x,y,0),site(x,y,1));for(let e=0;e<3;e++){let dx=e===1?-1:0,dy=e===2?-1:0,E=site(x,y,e+2),A=site(x,y,0),B=site(x+dx,y+dy,1);edges.push([A,E],[B,E]);edgeSites.push({E,A,B})}}
 let A=hub.filter(x=>x%5===0),B=hub.filter(x=>x%5===1),adj=Array.from({length:N},()=>[]);for(let[u,v]of edges){adj[u].push(v);adj[v].push(u)}let seen=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let j of adj[q[i]])if(!seen.has(j)){seen.add(j);q.push(j)}
 if(seen.size!==N||new Set(edges.map(a=>a.slice().sort((a,b)=>a-b).join(","))).size!==6*L*L||hub.some(i=>adj[i].length!==3)||edgeSites.some(e=>adj[e.E].length!==2)||A.length!==L*L||B.length!==L*L)throw Error("graph");
 return{L,N,edges,A,B,edgeSites,adj};
}
function automorphisms(g){
 if(g.L!==2)throw Error("cube L");let as=g.A,bs=g.B,non=as.map(a=>bs.find(b=>!g.edgeSites.some(e=>e.A===a&&e.B===b)));if(new Set(non).size!==4)throw Error("missing");
 function make(p,flip){let perm=Array(g.N).fill(-1);for(let i=0;i<4;i++){perm[as[i]]=flip?non[p[i]]:as[p[i]];perm[non[i]]=flip?as[p[i]]:non[p[i]]}for(let e of g.edgeSites){let a=perm[e.A],b=perm[e.B];let v=g.edgeSites.find(x=>x.A===a&&x.B===b||x.A===b&&x.B===a);if(!v)throw Error("edge map");perm[e.E]=v.E}if(new Set(perm).size!==g.N||perm.some(x=>x<0))throw Error("permutation");return perm}
 let gens=[make([1,0,2,3],false),make([0,2,1,3],false),make([0,1,3,2],false),make([0,1,2,3],true)];
 let key=(a,b)=>Math.min(a,b)+","+Math.max(a,b),es=new Set(g.edges.map(e=>key(...e)));for(let p of gens)for(let e of g.edges)if(!es.has(key(p[e[0]],p[e[1]])))throw Error("automorphism");return gens;
}
function calc(g,k,step=1600){
 const N=g.N,gens=automorphisms(g),pop=x=>{let z=0;while(x){z++;x&=x-1}return z},ts=gens.map(p=>Array.from({length:3},(_,j)=>Uint32Array.from({length:256},(_,x)=>{let z=0;for(let i=0;i<8&&8*j+i<N;i++)if(x>>i&1)z|=1<<p[8*j+i];return z}))),perm=(m,t)=>t[0][m&255]|t[1][m>>8&255]|t[2][m>>16&255],orb=new Int32Array(1<<N).fill(-1),rep=[],mult=[];
 let full=0;for(let m=0;m<1<<N;m++)if(pop(m)===k){full++;if(orb[m]>=0)continue;let i=rep.length,q=[m];orb[m]=i;for(let j=0;j<q.length;j++)for(let t of ts){let x=perm(q[j],t);if(orb[x]<0){orb[x]=i;q.push(x)}else if(orb[x]!==i)throw Error("orbit")};rep.push(m);mult.push(q.length)}
 let rows=[],M=rep.length;for(let m of rep){let mix=0,off=new Map();for(let [u,v]of g.edges)if(((m>>u)^(m>>v))&1){mix++;let o=orb[m^(1<<u)^(1<<v)];if(o<0)throw Error("neighbor");off.set(o,(off.get(o)||0)+2)}rows.push({diag:g.edges.length-2*mix,off:[...off]})}
 let v=new Float64Array(M).fill(1),out=new Float64Array(M),E=0;
 for(let it=0;it<step;it++){let max=0;for(let i=0;i<M;i++){let r=rows[i],z=(g.edges.length-r.diag)*v[i];for(let [j,w] of r.off)z+=w*v[j];out[i]=z;max=Math.max(max,z)}if(max===0)break;for(let i=0;i<M;i++)out[i]/=max;[v,out]=[out,v]}
 let q=Array.from(v,x=>Math.max(1,Math.round(x*1e14)));return {k,full,rep,mult,rows,q,min:Math.min(...q),max:Math.max(...q),gens};
}
function certify(g,w){
 const N=g.N,pop=x=>{let z=0;while(x){z++;x&=x-1}return z},orb=new Int32Array(1<<N).fill(-1);function perm(m,p){let z=0;for(let i=0;i<N;i++)if(m>>i&1)z|=1<<p[i];return z}
 let rep=w.rep,mul=w.mult,q=w.q.map(BigInt);if(rep.length!==mul.length||rep.length!==q.length||q.some(x=>x<=0n))throw Error("witness");
 for(let i=0;i<rep.length;i++){let m=rep[i];if(orb[m]>=0||pop(m)!==w.k)throw Error("rep");let Q=[m];orb[m]=i;for(let j=0;j<Q.length;j++)for(let p of w.gens){let x=perm(Q[j],p);if(orb[x]<0){orb[x]=i;Q.push(x)}else if(orb[x]!==i)throw Error("orbit")};if(Q.length!==mul[i]||Math.min(...Q)!==m)throw Error("orbit counts")}
 let norm=0n,energy=0n,lo=null,hi=null,loMask=null,hiMask=null,full=0;
 for(let m=0;m<1<<N;m++)if(pop(m)===w.k){full++;let i=orb[m];if(i<0)throw Error("missing row");let x=q[i],h=BigInt(g.edges.length)*x;for(let[u,v]of g.edges)if(((m>>u)^(m>>v))&1){let j=orb[m^(1<<u)^(1<<v)];if(j<0)throw Error("neighbor");h-=2n*(x+q[j])}norm+=x*x;energy+=x*h;if(lo===null||h*lo[1]<lo[0]*x){lo=[h,x];loMask=m}if(hi===null||h*hi[1]>hi[0]*x){hi=[h,x];hiMask=m}}
 if(full!==w.full)throw Error("full rows");let f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),c=(a,b)=>-f(-a,b),scale=10n**12n;
 return {k:w.k,Mz:N/2-w.k,orbits:rep.length,full,lo:lo.map(String),hi:hi.map(String),loMask,hiMask,norm:String(norm),energy:String(energy),rawLower:String(f(lo[0]*scale,lo[1])),rawUpper:String(c(energy*scale,norm)),rawRowUpper:String(c(hi[0]*scale,hi[1])),siteLower:String(f(lo[0]*scale,lo[1]*BigInt(4*N))),siteUpper:String(c(energy*scale,norm*BigInt(4*N))),scale:String(scale)};
}
function coverAudit(g,patches){
 let hub=[...g.A,...g.B],nbr=new Map(hub.map(h=>[h,[]]));for(let x of g.edgeSites){nbr.get(x.A).push(x.B);nbr.get(x.B).push(x.A)}
 const covers=[g.edgeSites.map(e=>[e.A,e.B]),hub.flatMap(h=>{let n=nbr.get(h),r=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)r.push([n[i],h,n[j]]);return r}),hub.map(h=>[h,...nbr.get(h)])];
 const mult=[3,9,4],out=[];
 for(let z=0;z<3;z++){let counts=new Map(hub.map(h=>[h,0])),edges=0;for(let h of covers[z]){for(let v of h)counts.set(v,counts.get(v)+1);let inside=g.edgeSites.filter(e=>h.includes(e.A)&&h.includes(e.B));if(inside.length!==h.length-1)throw Error("induced hub tree");let count=g.edges.filter(([u,v])=>h.includes(u)).length;if(count!==3*h.length)throw Error("inner terms");edges+=count;}
 if([...counts.values()].some(c=>c!==mult[z])||edges!==mult[z]*g.edges.length||covers[z].length*patches[z].hubs!==mult[z]*hub.length)throw Error("cover");out.push({hubs:patches[z].hubs,copies:covers[z].length,weight:"1/"+mult[z],bondMultiplicity:mult[z],siteLower:patches[z].siteLower})}
 return {L:g.L,N:g.N,edges:g.edges.length,hub:g.A.length+g.B.length,edge:g.edgeSites.length,groundSpin:g.N/10,groundSpinMoment:(g.N/10)*(g.N/10+1),covers:out};
}
function patchCert(p){let n=p.n,rank=p.rank,edges=p.edges,pop=x=>{let z=0;while(x){z++;x&=x-1}return z},q=p.q.map(BigInt),M=[],ix=new Int32Array(1<<n).fill(-1);for(let m=0;m<1<<n;m++)if(pop(m)===rank){ix[m]=M.length;M.push(m)}if(q.length!==M.length||q.some(x=>x<=0n)||rank!==Math.floor(n/2))throw Error("patch q");let norm=0n,E=0n,lo=null,hi=null;
 for(let i=0;i<M.length;i++){let m=M[i],x=q[i],h=BigInt(edges.length)*x;for(let[u,v]of edges)if(((m>>u)^(m>>v))&1)h-=2n*(x+q[ix[m^(1<<u)^(1<<v)]]);norm+=x*x;E+=x*h;if(lo===null||h*lo[1]<lo[0]*x)lo=[h,x];if(hi===null||h*hi[1]>hi[0]*x)hi=[h,x]}
 let f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),c=(a,b)=>-f(-a,b),S=10n**12n;
 if(String(f(lo[0]*S,lo[1]))!==p.rawLower||String(c(E*S,norm))!==p.rawUpper||String(f(lo[0]*S,lo[1]*BigInt(10*p.hubs)))!==p.siteLower||String(c(E*S,norm*BigInt(10*p.hubs)))!==p.siteUpper)throw Error("patch result");return {states:M.length,lo:lo.map(String),hi:hi.map(String),norm:String(norm),energy:String(E)};}
function tileTransfer(g,base,w,L){
 if(L%2||L<4)throw Error("tile");const N=base.N,pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},orb=new Int32Array(1<<N).fill(-1),q=w.q.map(BigInt);
 function perm(m,p){let z=0;for(let i=0;i<N;i++)if(m>>i&1)z|=1<<p[i];return z}
 for(let i=0;i<w.rep.length;i++){let m=w.rep[i],a=[m];orb[m]=i;for(let j=0;j<a.length;j++)for(let p of w.gens){let x=perm(a[j],p);if(orb[x]<0){orb[x]=i;a.push(x)}}}
 let norm=0n,z=Array(N).fill(0n),local=new Map(),all=[];
 function map(i){let a=i%5,v=(i-a)/5,y=v%L,x=(v-y)/L;return[Math.floor(x/2)+","+Math.floor(y/2),5*((x%2)*2+y%2)+a]}
 for(let [u,v] of g.edges){let[a,i]=map(u),[b,j]=map(v);if(a===b){let k=[i,j].sort((x,y)=>x-y).join(",");local.set(k,(local.get(k)||0)+1)}all.push([a,i,b,j]);}
 let h=new Map([...local.keys()].map(x=>[x,0n]));
 for(let m=0;m<1<<N;m++)if(pop(m)===w.k){let v=q[orb[m]];norm+=v*v;for(let i=0;i<N;i++)z[i]+=v*v*(m>>i&1?-1n:1n);for(let k of h.keys()){let[i,j]=k.split(",").map(Number),same=((m>>i)^(m>>j))&1?false:true,x=same?v*v:-v*v-2n*v*q[orb[m^(1<<i)^(1<<j)]];h.set(k,h.get(k)+x)}}
 let num=0n,internal=0,outer=0;for(let[a,i,b,j]of all){if(a===b){let k=[i,j].sort((x,y)=>x-y).join(",");num+=h.get(k)*norm;internal++}else{num+=z[i]*z[j];outer++}}
 if(internal+outer!==g.edges.length||norm<=0n)throw Error("cover");
 let den=norm*norm*BigInt(4*g.N),S=10n**12n,ce=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b);
 return {L,N:g.N,internal,outer,norm:String(norm),z:z.map(String),local:[...h].map(([k,v])=>[k,String(v)]),energyNumerator:String(num),siteDenominator:String(den),siteUpper:String(ce(num*S,den)),rawTotalUpper:String(ce(num*S,norm*norm))};
}
function thermal(rows){
 const S=10n**80n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
 let U=BigInt(rows[0].rawUpper),den=4n*10n**12n,rank=[],gaps=[];for(let s=0;s<=10;s++)rank[s]=BigInt(2*s+1)*(C(20,10-s)-C(20,9-s));if(rank.reduce((a,b)=>a+b,0n)!==1n<<20n)throw Error("rank");for(let s=3;s<=10;s++){let L=BigInt(rows.find(x=>x.Mz===s).rawLower);if(L<=U)throw Error("gap");gaps[s]=L-U;if(s>3&&gaps[s]<gaps[s-1])throw Error("sector floor monotonicity")}
 function expNeg(num,d){if(num<=0n)return S;let x=floor(num*S,d),t=S,y=S;for(let i=1;i<=220;i++){t=floor(t*x,S*BigInt(i));y+=t}return ceil(S*S,y)}
 let times=["1/40","1/20","3/40","1/10","3/20","1/5","3/10","1/2"],rowsT=[];for(let T of times){let[a,b]=T.split("/").map(BigInt),tail=[];for(let s=3;s<=10;s++){let num=0n,R=0n;for(let j=s;j<=10;j++){num+=rank[j]*expNeg(gaps[j]*b,den*a);R+=rank[j]}let p=ceil(num,5n),single=ceil(R*expNeg(gaps[s]*b,den*a),5n);if(p>S)p=S;if(single>S)single=S;tail.push({s,upper:String(p),singleGapMark:String(single),strict:p<single})}rowsT.push({T,tail})}
 return {scale:String(S),rank:rank.map(String),gaps:gaps.slice(3).map(x=>String(x)+"/"+String(den)),rows:rowsT};
}
function replayEch(inputs,expected,source){
 let {witnesses,patches}=inputs;if(witnesses.length!==9||patches.length!==3||source.official.length!==8)throw Error("scope");
 let g=makeGraph(2),gens=automorphisms(g),rows=[];for(let i=0;i<9;i++){let w=witnesses[i];if(w.k!==8-i||JSON.stringify(w.gens)!==JSON.stringify(gens)||w.q.some(x=>!Number.isSafeInteger(x)||x<=0)||w.rep.some(x=>!Number.isSafeInteger(x)))throw Error("witness guard");rows.push(certify(g,w))}
 if(JSON.stringify(rows)!==JSON.stringify(expected.sectors))throw Error("sector rows");
 let expectedLinks=[[[0,1]],[[0,1],[1,2]],[[0,1],[0,2],[0,3]]];for(let j=0;j<3;j++){let a=patches[j],n=j+2,links=expectedLinks[j],edges=[],deg=Array(n).fill(0),v=n;if(a.hubs!==n||JSON.stringify(a.links)!==JSON.stringify(links))throw Error("patch shape");for(let [i,k]of links){edges.push([i,v],[k,v]);deg[i]++;deg[k]++;v++}for(let i=0;i<n;i++)for(let d=deg[i];d<3;d++)edges.push([i,v++]);if(v!==a.n||JSON.stringify(edges)!==JSON.stringify(a.edges))throw Error("patch geometry")}let p=patches.map(patchCert),c=[2,4,6,8].map(L=>coverAudit(makeGraph(L),patches));if(JSON.stringify({covers:c,patches:p})!==JSON.stringify(expected.covers))throw Error("patch cover");
 let tile=[4,6,8].map(L=>tileTransfer(makeGraph(L),g,witnesses[0],L));if(JSON.stringify(tile)!==JSON.stringify(expected.tiles))throw Error("tiles");
 let th=thermal(rows);if(JSON.stringify(th)!==JSON.stringify(expected.thermal))throw Error("thermal");
 for(let i=0;i<4;i++){let a=source.official[2*i],b=source.official[2*i+1],L=[2,4,6,8][i],j=JSON.parse(a.raw);if(a.sha!==b.sha||a.raw!==b.raw||j.n_sites!==5*L*L||j.model!=="Heisenberg"||j.boundary!=="P"||!j.instance_id.includes("edge-centered-honeycomb-"+L+"x"+L))throw Error("source geometry")}
 return {sectors:rows.length,fullRows:rows.reduce((a,b)=>a+b.full,0),localRows:p.reduce((a,b)=>a+b.states,0),covers:c.length,tiles:tile.length,thermalRows:th.rows.length*8,thermalStrict:th.rows.reduce((s,t)=>s+t.tail.filter(x=>x.strict).length,0)};
}