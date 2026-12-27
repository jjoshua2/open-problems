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
function candidateControl(inputs){let res={};for(let mode of ["correlated","no-valence"]){const MODE=mode;function improved(initial,lim=65,seed=12345678){
let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],round=x=>Math.round(x*1e6)/1e6;
let cand=initial.map(a=>a.map(x=>Number(x)/1e6)),seen=new Set(cand.map(a=>a.join(',')));
function add(A){A=A.map(round);let [a,b,c,d,e,f]=A;let det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(a>0&&a*d-b*b>0&&det>0)||seen.has(A.join(',')))return;seen.add(A.join(','));cand.push(A)}
let core=[.22,.6,1,1.8,3.1,5.4,9.3,16.2,28,48.6,84,145.8,250,437.4],val=[.018,.03,.045,.075,.135,.225,.405,.675,1.215,2.2];
for(let a of core.filter((_,i)=>i%2===1))for(let f of core.filter((_,i)=>i%2===1))for(let d of val)for(let c of [0,.1,.25]){let x=c*Math.min(a,f);add([a-x,0,x,d,0,f-x])}
for(let k=0;k<6500;k++){
let a=pick(core)*Math.exp((rand()-.5)*.9),f=pick(core)*Math.exp((rand()-.5)*.9),d=pick(val)*Math.exp((rand()-.5)*.9);
if(k%3===0){a=Math.exp(-1+rand()*6.9);f=Math.exp(-1+rand()*6.9);d=Math.exp(-4.5+rand()*5.5)}
let b=(rand()-.45)*.7*Math.sqrt(a*d),e=(rand()-.45)*.7*Math.sqrt(d*f),c=(rand()-.1)*.55*Math.sqrt(a*f);
if(k%4===0)b=0;if(k%5===0)e=0;if(k%6===0)c=0;add([a,MODE==='no-valence'?0:b,c,d,MODE==='no-valence'?0:e,f])
}
return cand;}
let cand=improved(inputs[0].basis,120,12345678),keys=new Set(cand.map(x=>x.map(v=>String(Math.round(v*1e6))).join(","))),list=inputs.filter(x=>x.label.startsWith(mode)).map(x=>({label:x.label,allInPool:x.basis.every(b=>keys.has(b.join(",")))}));res[mode]={count:cand.length,list};if(cand.length!==7970||list.some(x=>!x.allInPool))throw Error("pool")}
return res;}

function run(inputs,expected,prior){const f=makeECGArithmetic(1000000n,70),D=10n**25n,rows=[];
if(!prior.some(x=>JSON.stringify(x.basis)===JSON.stringify(inputs[0].basis)&&JSON.stringify(x.q)===JSON.stringify(inputs[0].q)))throw Error("old input");
for(let [i,x]of inputs.entries()){if(x.scale!==1000000||x.basis.length!==x.q.length)throw Error("input");let o=f.rayleigh(x.basis.map(a=>a.map(BigInt)),x.q.map(BigInt)),e=expected[i];if(o.ticks[1]!==e.U12)throw Error("upper "+x.label);
for(let [a,b]of [["G","N"],["H","H"],["E","E"]])if(BigInt(o[a][0])>BigInt(e[b][1])*D||BigInt(o[a][1])<BigInt(e[b][0])*D)throw Error("interval intersection "+x.label+" "+a);
rows.push({label:x.label,basis:x.basis.length,nonzeroValenceCoupling:x.basis.filter(b=>BigInt(b[1])!==0n||BigInt(b[4])!==0n).length,...o})}
let map=Object.fromEntries(rows.map(x=>[x.label,x])),S=10n**70n,scale=10n**12n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d);
function gap(old,win){let x=map[old].E.map(BigInt),y=map[win].E.map(BigInt);return{old,win,trialDifference12:[String(fl((x[0]-y[1])*scale,S)),String(ce((x[1]-y[0])*scale,S))],upperEndpointDifference12:String(BigInt(map[old].ticks[1])-BigInt(map[win].ticks[1]))}}
let gaps=[gap("prior25","correlated30"),gap("prior25","correlated40"),gap("prior25","correlated80"),gap("prior25","correlated120"),gap("prior25","no-valence40"),gap("prior25","no-valence80"),gap("no-valence40","correlated40"),gap("no-valence80","correlated80")],nested=[];
for(let i=0;i<4;i++){let a=inputs[i],b=inputs[i+1];nested.push({small:a.label,big:b.label,prefix:JSON.stringify(a.basis)===JSON.stringify(b.basis.slice(0,a.basis.length))})}nested.push({small:inputs[5].label,big:inputs[6].label,prefix:JSON.stringify(inputs[5].basis)===JSON.stringify(inputs[6].basis.slice(0,40))});if(nested.some(x=>!x.prefix))throw Error("prefix");
return{precision:70,pi:f.pi.map(String),rows,gaps,nested,poolControl:candidateControl(inputs),verticalIonization12:["180747113230","524008813043"]}}
if(typeof require!=="undefined"){let fs=require("fs");let rd=n=>JSON.parse(fs.readFileSync(n));console.log(JSON.stringify(run(rd(process.argv[2]),rd(process.argv[3]),rd(process.argv[4])),null,2))}
