function oscillatorPeer(sp,qs){
const N=sp.N,G=sp.G,top=5n*BigInt(N-1),mask=(1n<<BigInt(5*N))-1n,p=[...Array(N)].map((_,j)=>1n<<BigInt(5*j)),minus=w=>(w>>5n)|((w&31n)<<top),plus=w=>((w<<5n)&mask)|(w>>top),neighbors=w=>[minus(w),plus(w),w+1n,...(w&31n?[w-1n]:[])];
let words=[0n],lookup=new Map([[0n,0]]),levels=[1],start=0;for(let depth=1;depth<=G+1;depth++){let end=words.length;for(let i=start;i<end;i++)for(let w of neighbors(words[i]))if(!lookup.has(w)){lookup.set(w,words.length);words.push(w)}start=end;levels.push(words.length)}
let n0=levels[G],n1=levels[G+1];if(qs.length!==n0||JSON.stringify(levels.slice(0,G+1))!==JSON.stringify(sp.row.levels)||n1-n0!==sp.row.leakN)throw Error("census");
let F=[1n];for(let i=1;i<=G+1;i++)F.push(F.at(-1)*BigInt(i));
function info(w){let m=0n,fac=1n,occ=[];for(let j=0;j<N&&w;j++,w>>=5n){let d=w&31n;if(d){m+=d;fac*=F[Number(d)];occ.push([j,d])}}if(F.at(-1)%fac)throw Error("fact");return {m,fac,occ,W:F.at(-1)/fac}}
let Q=qs.map(BigInt),Hq=Array(n1).fill(0n),Z=0n,H=0n,R=0n,leak=0n,M=0n,M2=0n,A=Array(N).fill(0n),links=0,scale=BigInt(sp.scale),g=sp.g==="1"?scale:1414213562370n;
for(let i=0;i<n0;i++){let w=words[i],q=Q[i],s=info(w),v=s.W*q*q;Z+=v;M+=v*s.m;M2+=v*s.m*s.m;Hq[i]+=scale*s.m*q;
for(let t of [minus(w),plus(w)])Hq[lookup.get(t)]-=scale*q;
let j=lookup.get(w+1n);if(j===undefined)throw Error("creation leakage");Hq[j]-=g*((w&31n)+1n)*q;if(w&31n)Hq[lookup.get(w-1n)]-=g*q;
for(let [j,d]of s.occ){let t=lookup.get(w-p[j]);if(t!==undefined&&t<n0){A[j]+=s.W*d*q*Q[t];links++}}
}
for(let i=0;i<n1;i++){let {W}=info(words[i]),h=Hq[i];R+=W*h*h;if(i<n0)H+=W*h*Q[i];else leak+=W*h*h}
return {tag:sp.tag,Z:String(Z),H:String(H),R:String(R),leak:String(leak),links,M:String(M),M2:String(M2),A:A.map(String),n0,n1,levels}}
return oscillatorPeer;