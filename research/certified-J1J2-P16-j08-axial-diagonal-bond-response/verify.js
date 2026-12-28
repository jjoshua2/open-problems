function certify(prior){
const L=4,N=16,S=65536,T=10n**12n,F=10n**18n;
const words=[];const pop=new Uint8Array(S);for(let x=1;x<S;x++)pop[x]=pop[x>>1]+(x&1);
for(let x=0;x<S;x++)if(pop[x]===8)words.push(x);
function pp(w,op){let v=0;for(let i=0;i<N;i++)if(w&(1<<i)){let x=i%4,y=i>>2;if(op==="tx")x=(x+1)&3; if(op==="ty")y=(y+1)&3;if(op==="x")x=(-x)&3;if(op==="y")y=(-y)&3;if(op==="s")[x,y]=[y,x];v|=1<<(4*y+x);}return op==="f"?65535^v:v;}
let gens=["tx","ty","x","y","s","f"],pm=gens.map(op=>{let a=new Uint16Array(S);for(let x of words)a[x]=pp(x,op);return a;});
const bondTypes=[[],[],[],[]];for(let i=0;i<N;i++){let x=i%4,y=i>>2;bondTypes[0].push((1<<i)|(1<<(4*y+((x+1)&3))));bondTypes[1].push((1<<i)|(1<<(4*((y+1)&3)+x)));bondTypes[2].push((1<<i)|(1<<(4*((y+1)&3)+((x+1)&3))));bondTypes[3].push((1<<i)|(1<<(4*((y-1)&3)+((x+1)&3))));}
if(new Set(bondTypes.flat()).size!==64)throw Error("bond uniqueness");
const bonds=bondTypes.flatMap((b,k)=>b.map(edge=>[edge,k<2?5:4,k%2===0?1:-1,k]));
function build(B1){let seen=new Uint8Array(S),idx=new Int16Array(S).fill(-1),phase=new Int8Array(S),reps=[],norm=[];
for(let x of words){if(seen[x])continue;let q=[x],m=new Map([[x,1]]),bad=false;for(let i=0;i<q.length;i++)for(let d=0;d<6;d++){let u=q[i],v=pm[d][u],sg=m.get(u)*(B1&&d===4?-1:1);if(m.has(v)){if(m.get(v)!==sg)bad=true;}else{m.set(v,sg);q.push(v);}}
for(let w of q)seen[w]=1;if(bad)continue;let k=reps.length;reps.push(x);norm.push(q.length);for(let [w,s] of m){idx[w]=k;phase[w]=s;}}
let d=reps.length,M=Array.from({length:d},()=>new Int32Array(d));
for(let x of words){let a=idx[x];if(a<0)continue;for(let [b,w]of bonds){if(pop[x&b]===1){M[a][a]-=w;let y=x^b,c=idx[y];if(c>=0)M[a][c]+=2*w*phase[x]*phase[y];}else M[a][a]+=w;}}
for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(M[i][j]!==M[j][i])throw Error("matrix symmetry");
return {d,reps,norm,idx,phase,M};}
const A=build(false),B=build(true);if(A.d!==107||B.d!==92)throw Error("block dimension");
const floor=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ceil=(n,d)=>-floor(-n,d),sqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}},root=(n,d)=>{let s=sqrt(n/d);return [s,s*s*d===n?s:s+1n];};
const fmt=x=>{let s=(x<0n?-x:x).toString().padStart(19,"0");return (x<0n?"-":"")+s.slice(0,-18)+"."+s.slice(-18);},pair=(a,b)=>[fmt(a),fmt(b)];
function expand(b,q){return Array.from({length:S},(_,x)=>b.idx[x]<0?0n:BigInt(b.phase[x])*q[b.idx[x]]);}
function act(v,mode){let out=Array(S).fill(0n);for(let x of words){let val=0n;for(let [b,w,s,k]of bonds){if(mode==="A"&&k>=2||mode==="B"&&k<2)continue;let coeff=mode==="H"?w:s;let f=pop[x&b]===1;val+=BigInt(coeff)*(f?2n*v[x^b]-v[x]:v[x]);}out[x]=val;}return out;}
const dot=(a,b)=>words.reduce((s,x)=>s+a[x]*b[x],0n);
function residual(q,b){let v=expand(b,q),h=act(v,"H"),n=dot(v,v),hh=dot(v,h),hh2=dot(h,h),delta=n*hh2-hh*hh,dist=20n*n*(-9776000000000n)-hh*T;if(dist<=0n||delta<0n)throw Error("spectral separation");let err=root(2n*delta*T*T*F*F,dist*dist)[1];return {v,n,hh,hh2,delta,dist,err,R:[floor(hh*T,20n*n),ceil(hh*T,20n*n)]};}
const first=[A,B].map((b,i)=>residual(prior[i?"B":"A"].q.map(BigInt),b));
for(let i=0;i<2;i++){let p=prior[i?"B":"A"];if(first[i].n!==BigInt(p.N)||4n*first[i].hh!==BigInt(p.H))throw Error("prior rays");}
function refine(b,q){let norm=b.norm,d=b.d,mat=b.M.map((r,i)=>Array.from(r,(v,j)=>v/(20*Math.sqrt(norm[i]*norm[j]))));
let v=Float64Array.from(q,(x,i)=>Number(x)*Math.sqrt(norm[i]));const norm2=x=>Math.sqrt(x.reduce((s,a)=>s+a*a,0));let z=norm2(v);v=v.map(x=>x/z);
for(let t=0;t<2000;t++){let w=Float64Array.from(mat,(r,i)=>44*v[i]-r.reduce((s,x,j)=>s+x*v[j],0));let z=norm2(w);v=w.map(x=>x/z);}
let max=Math.max(...v.map((x,i)=>Math.abs(x/Math.sqrt(norm[i]))));let qnew=Array.from(v,(x,i)=>Math.round(1e14*x/Math.sqrt(norm[i])/max));if(!qnew.every(Number.isSafeInteger))throw Error("integer");return qnew;}
const qs=[refine(A,prior.A.q),refine(B,prior.B.q)];
let res=[residual(qs[0].map(BigInt),A),residual(qs[1].map(BigInt),B)];
const [g,e]=res,Av=act(g.v,"A"),Bv=act(g.v,"B");
const c=dot(e.v,Av),cb=dot(e.v,Bv),meanA=dot(g.v,Av),meanB=dot(g.v,Bv),nA=dot(Av,Av),nB=dot(Bv,Bv),w=g.n*e.n;
if(cb||meanA||meanB||!c)throw Error("selection check");
let charChecks=0;for(let x of words)for(let j=0;j<6;j++){if(Av[pm[j][x]]!==(j===4?-1n:1n)*Av[x]||Bv[pm[j][x]]!==((j===2||j===3)?-1n:1n)*Bv[x])throw Error("operator character");charChecks+=2;}
let c0=dot(first[1].v,act(first[0].v,"A")),av0=root(c0*c0*F*F,16384n*first[0].n*first[1].n),err0=ceil(3n*(first[0].err+first[1].err),4n),ini=[av0[0]>err0?av0[0]-err0:0n,av0[1]+err0];
let av=root(c*c*F*F,128n*128n*w),er=ceil(3n*(g.err+e.err),4n);
av=[av[0]>er?av[0]-er:0n,av[1]+er];
const frac=(n)=>{let a=floor(n*F,16384n*g.n),b=ceil(n*F,16384n*g.n),e=ceil(9n*g.err,8n);return[a>e?a-e:0n,b+e];};
let WA=frac(nA),WB=frac(nB),c2=[floor(av[0]*av[0],F),ceil(av[1]*av[1],F)],ff=[floor(c2[0]*F,WA[1]),WA[0]>0n?ceil(c2[1]*F,WA[0]):F];
const gLo=238580926978n,gHi=259162002613n,gSel=259580926978n; // C2−prior U0 = −9.776+10.035580926978
const chiAlo=floor(128n*c2[0]*T,gHi),chiBhi=ceil(128n*WB[1]*T,gSel),chiGeneric=ceil(128n*WB[1]*T,gLo);
const ratio=[floor(chiAlo*F,chiBhi),floor(chiAlo*F,chiGeneric)];
let gates={primary:chiAlo>=2n*chiBhi,matchedPrimary:chiAlo>=2n*chiGeneric,fraction:ff[0]*2n>=F,positiveDiagonal:WB[0]>0n};
const small=arr=>arr.map(({v,...r})=>Object.fromEntries(Object.entries(r).map(([k,v])=>[k,Array.isArray(v)?v.map(String):String(v)])));
return {dimensions:[A.d,B.d],words:words.length,links:words.length*64,charChecks,initialAmplitude:pair(...ini),bondCounts:bondTypes.map(x=>x.length),initial:small(first),refined:small(res),qs,exact:{c:String(c),cb:String(cb),meanA:String(meanA),meanB:String(meanB),nA:String(nA),nB:String(nB)},intervals:{amplitude:pair(...av),WA:pair(...WA),WB:pair(...WB),firstWeight:pair(...c2),firstFraction:pair(...ff),chiAlo:fmt(chiAlo),chiBhi:fmt(chiBhi),chiGeneric:fmt(chiGeneric),chiBpositiveLower:fmt(floor(128n*WB[0]*1000n,53246n)),ratio:fmt(ratio[0]),genericRatio:fmt(ratio[1])},gates};
}