function makeECGArithmetic(denom=1000000n,prec=70){
const S=10n**BigInt(prec),fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],S),ce(x[3],S)]},scale=(a,s)=>s>=0n?[a[0]*s,a[1]*s]:[a[1]*s,a[0]*s],div=(a,b)=>{if(b[0]<=0n)throw Error("norm");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])};
function root(n){if(n<0n)throw Error("root");if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function sqrtrat(n,d){if(n<0n||d<=0n)throw Error("sqrt");let x=root(n*S*S/d);return[x,x*x*d===n*S*S?x:x+1n]}
function atanInv(q,N){let z=[0n,0n];for(let k=0;k<N;k++){let t=I(1n,BigInt(2*k+1)*q**BigInt(2*k+1));z=k%2?sub(z,t):add(z,t)}let rem=I(1n,BigInt(2*N+1)*q**BigInt(2*N+1));return N%2?[z[0]-rem[1],z[1]]:[z[0],z[1]+rem[1]]}
const pi=sub(scale(atanInv(5n,Math.ceil(prec*.75)+4),16n),scale(atanInv(239n,Math.ceil(prec*.25)+4),4n));
function adj(C){let [a,b,c,d,e,f]=C;let J=[d*f-e*e,c*e-b*f,b*e-c*d,a*f-c*c,b*c-a*e,a*d-b*b],det=a*J[0]+b*J[1]+c*J[2];if(a<=0n||J[5]<=0n||det<=0n)throw Error("SPD");return {J,det}}
function mat(x){let [a,b,c,d,e,f]=x;return [[a,b,c],[b,d,e],[c,e,f]]}
function swap(x){let [a,b,c,d,e,f]=x;return[d,b,e,a,c,f]}
function gaussian(A,B){
 let C=A.map((x,i)=>x+B[i]),{J,det}=adj(C),G=sqrtrat(denom**9n,det**3n),jb=mat(J),bb=mat(B);
 // Ket Laplacian: normalized -1/2 Δ exp(-B)=3 tr(B)-3 tr(B^2 C^-1).
 let cc=mat(C);for(let i=0;i<3;i++)for(let j=0;j<3;j++){let z=0n;for(let k=0;k<3;k++)z+=cc[i][k]*jb[k][j];if(z!==(i===j?det:0n))throw Error('adj identity')}let traceB=bb[0][0]+bb[1][1]+bb[2][2],tr=0n;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)tr+=bb[i][k]*bb[k][j]*jb[j][i];let K=I(3n*(traceB*det-tr),denom*det);
 let V=[0n,0n],q=[J[0],J[3],J[5],J[0]+J[3]-2n*J[1],J[0]+J[5]-2n*J[2],J[3]+J[5]-2n*J[4]];
 for(let i=0;i<q.length;i++){if(q[i]<=0n)throw Error("Coulomb marginal");let low=sqrtrat(det*S,denom*q[i]*pi[1])[0],high=sqrtrat(det*S,denom*q[i]*pi[0])[1];V=add(V,scale([low,high],i<3?-6n:2n))}
 return {G,H:mul(G,add(K,V))};
}
function pair(A,B){let a=gaussian(A,B),x=gaussian(A,swap(B));return {G:sub(a.G,x.G),H:sub(a.H,x.H)}}

function rayleigh(basis,coeff){let G=[0n,0n],H=[0n,0n],count=0,cache=new Map;
 for(let A of basis){adj(A)}
 function primitive(A,B){let x=A.join(","),y=B.join(","),k=x<y?x+";"+y:y+";"+x;let v=cache.get(k);if(!v){v=gaussian(A,B);cache.set(k,v)}return v}
 function half(x){return[fl(x[0],2n),ce(x[1],2n)]}
 for(let i=0;i<basis.length;i++)for(let j=0;j<basis.length;j++){let a=basis[i],b=basis[j],pa=swap(a),pb=swap(b),g=primitive(a,b),h=primitive(a,pb),k=primitive(pa,b),l=primitive(pa,pb),w=coeff[i]*coeff[j];
 let Gij=half(add(sub(sub(g.G,h.G),k.G),l.G)),Hij=half(add(sub(sub(g.H,h.H),k.H),l.H));
 G=add(G,scale(Gij,w));H=add(H,scale(Hij,w));count++}
 let E=div(H,G),ticks=[fl(E[0]*10n**12n,S),ce(E[1]*10n**12n,S)].map(String);return {G:G.map(String),H:H.map(String),E:E.map(String),ticks,count,primitiveTerms:4*count,uniquePrimitives:cache.size};
}
return {S,pi,gaussian,pair,rayleigh,adj,swap};
}
const swap=[1,0,2];
function inv(S){let [a,b,c,d,e,f]=S,det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(det>0))throw Error('SPD');return {det,G:[(d*f-e*e)/det,(c*e-b*f)/det,(b*e-c*d)/det,(a*f-c*c)/det,(b*c-a*e)/det,(a*d-b*b)/det]}}
const full=A=>[[A[0],A[1],A[2]],[A[1],A[3],A[4]],[A[2],A[4],A[5]]],sw=A=>[A[3],A[1],A[4],A[0],A[2],A[5]];
function prim(A,B){let S=A.map((v,i)=>v+B[i]),{det,G}=inv(S),F=full(A),H=full(B),I=full(G),tr=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)tr+=F[i][j]*I[j][k]*H[k][i];let E=3*tr,C=2/Math.sqrt(Math.PI);for(let i=0;i<3;i++)E-=3*C/Math.sqrt(I[i][i]);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)E+=C/Math.sqrt(I[i][i]+I[j][j]-2*I[i][j]);let N=det**(-1.5);return [N,N*E]}
function wedge(A,B){let x=prim(A,B),y=prim(A,sw(B));return [x[0]-y[0],x[1]-y[1]]}
function extend(input,lim=250,seed=918273,cusp=true,mut=true){
let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],round=x=>Math.round(x*1e6)/1e6;
let basis0=input.basis.map(a=>a.map(x=>Number(x)/1e6)),cand=basis0.slice(),seen=new Set(cand.map(a=>a.join(','))),tags=Array(basis0.length).fill('seed');
function add(A,tag){A=A.map(round);let [a,b,c,d,e,f]=A;let det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(a>0&&a*d-b*b>0&&det>0)||seen.has(A.join(',')))return;let z=wedge(A,A)[0];if(!(z>1e-24&&Number.isFinite(z)))return;seen.add(A.join(','));cand.push(A);tags.push(tag)}
const di=[0,3,5],off=[[0,1,1],[0,2,2],[1,2,4]],co=[.05,.15,.5,1.5,5,15,45,135,400,1200],nuc=[.15,.6,2,6,20,60,180,600,1800];
if(cusp)for(let a of basis0){
 for(let [i,j,k]of off)for(let z of co){let b=a.slice();b[di[i]]+=z;b[di[j]]+=z;b[k]-=z;add(b,'pair-cusp')}
 for(let i=0;i<3;i++)for(let z of nuc){let b=a.slice();b[di[i]]+=z;add(b,'nuclear-cusp')}
}
if(mut)for(let k=0;k<(cusp?5500:12340);k++){
 let a=pick(basis0),b=a.slice(),s=[Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7),Math.exp((rand()-.5)*1.3)];
 for(let i=0;i<3;i++)b[di[i]]*=s[i];for(let [i,j,p]of off)b[p]=a[p]*Math.sqrt(s[i]*s[j])+(rand()-.5)*.28*Math.sqrt(b[di[i]]*b[di[j]]);
 add(b,'mutation');
}
return {cand,tags};}
function audit(inputs,authorRows,priorInputs,receipt){
 const prior=priorInputs.find(x=>x.label==="correlated120"),seed=inputs[0];if(JSON.stringify(seed.basis)!==JSON.stringify(prior.basis)||JSON.stringify(seed.q)!==JSON.stringify(prior.q))throw Error("prior mismatch");
 const f=makeECGArithmetic(1000000n,70),D=10n**25n,rows=[];
 for(let[i,x]of inputs.entries()){if(x.scale!==1000000||x.basis.length!==x.q.length)throw Error("input");let o=f.rayleigh(x.basis.map(a=>a.map(BigInt)),x.q.map(BigInt)),e=authorRows[i];if(o.ticks[1]!==e.U12)throw Error("upper");for(let[a,b]of [["G","N"],["H","H"],["E","E"]])if(BigInt(o[a][0])>BigInt(e[b][1])*D||BigInt(o[a][1])<BigInt(e[b][0])*D)throw Error("interval");rows.push({label:x.label,basis:x.basis.length,...o})}
 let results={};for(let mode of ["cusp","mutation"]){let pool=extend(seed,164,918273,mode==="cusp",true),map=new Map(pool.cand.map((b,i)=>[b.map(x=>String(Math.round(x*1e6))).join(","),pool.tags[i]])),last=inputs.find(x=>x.label===mode+"164"),tags=last.basis.map(b=>map.get(b.join(",")));if(tags.some(x=>!x)||JSON.stringify(tags)!==JSON.stringify(receipt[mode].selectedTags)||map.size!==receipt[mode].candidateCount)throw Error("proposal match");let stats={};for(let t of tags.slice(120))stats[t]=(stats[t]||0)+1;results[mode]={pool:map.size,selectedTags:tags,added:stats}}
 let nested=[];for(let [sm,bg]of [["seed120","cusp125"],["cusp125","cusp130"],["cusp130","cusp164"],["seed120","mutation130"],["mutation130","mutation164"]]){let x=inputs.find(x=>x.label===sm),y=inputs.find(x=>x.label===bg),prefix=JSON.stringify(x.basis)===JSON.stringify(y.basis.slice(0,x.basis.length));if(!prefix)throw Error("prefix");nested.push({small:sm,big:bg,prefix})}
 let by=Object.fromEntries(rows.map(x=>[x.label,x])),S=10n**70n,T=10n**12n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d);
 function gap(old,win){let a=by[old].E.map(BigInt),b=by[win].E.map(BigInt);return{old,win,trialDifference12:[String(fl((a[0]-b[1])*T,S)),String(ce((a[1]-b[0])*T,S))],upperEndpointDifference12:String(BigInt(by[old].ticks[1])-BigInt(by[win].ticks[1]))}}
 let gaps=[...rows.filter(x=>x.label!=="seed120").map(x=>gap("seed120",x.label)),gap("mutation130","cusp130"),gap("mutation164","cusp164")];
 let s=seed.basis.map(x=>x.map(BigInt)),sel=inputs.find(x=>x.label==="cusp164").basis.map(x=>x.map(BigInt)),tags=results.cusp.selectedTags,pairWidths=[50000n,150000n,500000n,1500000n,5000000n,15000000n,45000000n,135000000n,400000000n,1200000000n],nucWidths=[150000n,600000n,2000000n,6000000n,20000000n,60000000n,180000000n,600000000n,1800000000n],pairDirs=[[0,3,1],[0,5,2],[3,5,4]],nucDirs=[0,3,5],witnesses=[];
 for(let k=120;k<sel.length;k++){let tag=tags[k];if(tag==="mutation")continue;let found=null;for(let [i,b]of s.entries()){let delta=sel[k].map((v,j)=>v-b[j]);if(tag==="pair-cusp"){for(let[d0,d1,o]of pairDirs)if(pairWidths.includes(delta[d0])&&delta[d1]===delta[d0]&&delta[o]===-delta[d0]&&delta.every((v,j)=>[d0,d1,o].includes(j)||v===0n))found={k,tag,seed:i,indices:[d0,d1,o],width:String(delta[d0])}}else for(let d of nucDirs)if(nucWidths.includes(delta[d])&&delta.every((v,j)=>j===d||v===0n))found={k,tag,seed:i,indices:[d],width:String(delta[d])};if(found)break}if(!found)throw Error("rank-one");witnesses.push(found)}
 return {precision:70,pi:f.pi.map(String),rows,controls:{results,nested,gaps,priorExact:true},rankOneWitnesses:witnesses,verticalIonization12:["184298112577","524008813043"]};
}
if(typeof require!=="undefined"){const fs=require("fs");console.log(JSON.stringify(audit(...process.argv.slice(2,6).map(p=>JSON.parse(fs.readFileSync(p)))),null,2));}
