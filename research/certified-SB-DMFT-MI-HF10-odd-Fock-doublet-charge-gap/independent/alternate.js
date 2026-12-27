
function chainMI(src,expected){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),primitive=a=>{let g=a.reduce((x,y)=>gcd(x,y),0n);if(!g)throw Error("rank");return a.map(x=>x/g)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const str=r=>r.join('/');
 function dyadic(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x,true);let low=BigInt(v.getUint32(0,true)),high=v.getUint32(4,true),exp=(high>>>20)&2047;if(exp===2047)throw Error("nonfinite");let m=BigInt(high&0xfffff)*4294967296n+low;if(exp)m+=2n**52n;let pow=(exp||1)-1075;if(high>>>31)m=-m;return pow<0?R(m,2n**BigInt(-pow)):R(m*2n**BigInt(pow))}
 if(src.actual.U!==8||src.actual.spins.up[0]!==-4||JSON.stringify(src.actual.spins.up)!==JSON.stringify(src.actual.spins.dn))throw Error("actual");
 let d=src.actual.spins.up;if(d[1].length!==10||d[1].some(x=>x[2]!==0))throw Error("bath");let D=2n**100n,den=x=>{let r=dyadic(x);if(D%r[1])throw Error("den");return r[0]*(D/r[1])},H=Array.from({length:11},()=>Array(11).fill(0n));H[0][0]=den(d[0]);for(let i=1;i<11;i++){H[i][i]=den(d[1][i-1][0]);H[i][0]=H[0][i]=den(d[1][i-1][1]);}
 let mv=x=>H.map(r=>dot(r,x)),e0=[1n,...Array(10).fill(0n)],pow=e0,vec=[];
 // Independent full Gram-Schmidt of integer powers, reduce each vector to primitive gcd, orient to positive neighbor.
 for(let j=0;j<11;j++){let v=pow.slice();for(let u of vec){let z=dot(u,u),w=dot(u,v);v=primitive(v.map((x,i)=>z*x-w*u[i]));}if(j&&dot(vec[j-1],mv(v))<0n)v=v.map(x=>-x);if(j&&v[0]!==0n)throw Error("bath not orthogonal");if(vec.some(u=>dot(u,v)!==0n))throw Error("orthogonal");vec.push(v);if(j<10)pow=primitive(mv(pow));}
 let norms=vec.map(x=>dot(x,x));if(norms.some(x=>x<=0n))throw Error("norm");let alpha=[],beta=[];
 for(let i=0;i<11;i++)for(let j=0;j<=i;j++){let v=dot(vec[i],mv(vec[j]));if(i===j)alpha.push(R(v,D*norms[i]));else if(i===j+1){if(v<=0n)throw Error("beta");beta.push(R(v*v,D*D*norms[i]*norms[j]));}else if(v!==0n)throw Error("not tridiagonal");}
 let S=10n**16n,isqrt=x=>{if(x<0n)throw Error("sqrt");if(x===0n)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}},alo=alpha.map(([a,b])=>floor(a*S,b)),blo=beta.map(([a,b])=>{let z=isqrt(a*S*S/b);if(z*z*b>a*S*S||(z+1n)**2n*b<=a*S*S)throw Error("sqrt bounds");return z});
 let chain={al:alpha.map(str),be:beta.map(str),alo:alo.map(String),blo:blo.map(String),scale:String(S)};if(JSON.stringify(chain)!==JSON.stringify(expected.chain))throw Error("chain mismatch");

 return chain;
}
function auditScalar(src,expected){
 const S=10n**12n,B=2n**100n,fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y);
 function exact(x){let a=new ArrayBuffer(8),d=new DataView(a);d.setFloat64(0,x);let t=d.getBigUint64(0),e=Number(t>>52n&2047n),m=(t&((1n<<52n)-1n))+(e?1n<<52n:0n),p=(e||1)-1075+100;if(!m)return 0n;if(p<0)throw Error("dyadic range");return (t>>63n?-m:m)<<BigInt(p)}
 let h=src.actual.spins.up,ed=exact(h[0]),e=h[1].map(z=>exact(z[0])),v=h[1].map(z=>exact(z[1])),rd=fl(ed*S,B),re=e.map(x=>fl(x*S,B)),rv=v.map(x=>fl(x*S,B));
 if(String(rd)!==expected.ed||JSON.stringify(re.map(String))!==JSON.stringify(expected.e)||JSON.stringify(rv.map(String))!==JSON.stringify(expected.v))throw Error("rounding");
 function inertia(d,e,v,x,a){let p=e.map(z=>z-x);if(p.some(z=>!z))return null;let prod=p.reduce((z,t)=>z*t,1n),Q=(d+a-x)*prod;for(let i=0;i<p.length;i++)Q-=v[i]*v[i]*(prod/p[i]);if(!Q)return null;return p.filter(z=>z<0n).length+Number(Q*prod<0n)}
 let floor=[],actualChecks=0,roundedChecks=0;
 for(let j=0;j<=400;j++){let a=BigInt(j)*S/50n,x=expected.floor[j];if(String(a)!==x.a)throw Error("grid");let ev=[];
 for(let k=0;k<11;k++){let lo=-16n*S,hi=16n*S;if(inertia(rd,re,rv,lo,a)!==0||inertia(rd,re,rv,hi,a)!==11)throw Error("endpoints");
 while(hi-lo>4n){let t=(hi+lo)/2n,c=inertia(rd,re,rv,t,a);if(c===null){t++;c=inertia(rd,re,rv,t,a);if(c===null){t-=2n;c=inertia(rd,re,rv,t,a);if(c===null)break}}if(c<=k)lo=t;else hi=t}
 let l=lo-11n;if(String(l)!==x.ev[k])throw Error("stored floor");if(inertia(rd,re,rv,lo,a)>k)throw Error("rounded lower");roundedChecks++;
 // Exact actual matrix direct integer representation on common denominator B*S.
 let c=inertia(ed*S,e.map(y=>y*S),v.map(y=>y*S),l*B,a*B);if(c===null||c>k)throw Error("actual floor");actualChecks++;ev.push(l)}
 let sp=[0n];for(let i of ev)sp.push(sp.at(-1)+i);if(JSON.stringify(sp.map(String))!==JSON.stringify(x.sp))throw Error("prefix");floor.push({a,sp})}
 let rows=[];for(let u=0;u<=11;u++)for(let v=u;v<=11;v++){let best;for(let {a,sp}of floor){let L=sp[u]+sp[v]-a;if(!best||L>best.L)best={u,v,L,a}}rows.push({...best,L:String(best.L),a:String(best.a)})}
 if(JSON.stringify(rows)!==JSON.stringify(expected.rows))throw Error("sector max");return{rows,actualChecks,roundedChecks}}
function auditMIAdjacent(chain,Q,k,expected){
 const S=BigInt(chain.scale),T=10n**12n,alo=chain.alo.map(BigInt),blo=chain.blo.map(BigInt),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),parity=x=>{let p=0;while(x){x&=x-1;p^=1}return p},gauge=x=>parity(x&((0b01010101010)|(0b01010101010<<11)))?-1:1;
 function masks(rank){let r=[];function c(j,k,m){if(!k){r.push(m);return}for(let i=j;i<=11-k;i++)c(i+1,k-1,m|1<<i)}c(0,rank,0);return r.sort((a,b)=>a-b)}
 let A=masks(k),B=masks(5),M=A.length,idx=new Map(A.map((m,i)=>[m,i])),sourceIdx=new Map(B.map((m,i)=>[m,i])),q=Q.map(BigInt),tri=(i,j)=>i>j?i*(i+1)/2+j:j*(j+1)/2+i;if(M!==462||q.length!==M*(M+1)/2||q.some(x=>x<=0n))throw Error("q");
 function amplitude(i,j){if(k===5)return q[tri(i,j)];let a=sourceIdx.get(2047^A[i]),b=sourceIdx.get(2047^A[j]);if(a===undefined||b===undefined||a!==M-1-i||b!==M-1-j)throw Error("complement proposal");return q[tri(a,b)]}
 function car(m,i,c){if(Boolean(m&1<<i)===c)return null;return[m^(1<<i),parity(m&((1<<i)-1))?-1:1]}
 // Literal one-species adjacent CAR with global index signs also checked directly during full row construction.
 let N=0n,Hlo=0n,Hhi=0n,min=null,max=null,vis=0,full=0,transpositionTests=0;
 let rep=new Map;
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){let m=A[i]|A[j]<<11,x=amplitude(i,j),d=0n;for(let l=0;l<22;l++)if(m&1<<l)d+=alo[l%11];if((m&1)&&(m&2048))d+=8n*S;let lo=d*x,hi=(d+BigInt(2*k))*x,links=0;
 for(let s=0;s<2;s++)for(let b=0;b<10;b++)for(let r=0;r<2;r++){let a=s*11+b+r,t=s*11+b+1-r,z=car(m,a,false);if(!z)continue;let y=car(z[0],t,true);if(!y)continue;let back=car(y[0],t,false),end=car(back[0],a,true);if(z[1]*y[1]!==1||back[1]*end[1]!==1||end[0]!==m||gauge(m)*gauge(y[0])!==-1)throw Error("CAR");let u=idx.get(y[0]&2047),v=idx.get(y[0]>>11);if(u===undefined||v===undefined)throw Error("rank");let w=amplitude(u,v);lo-=(blo[b]+1n)*w;hi-=blo[b]*w;links++}
 full+=links;if(i>=j)vis+=links;let p=tri(i,j);if(i!==j){let old=rep.get(p);if(old){if(old[0]!==lo||old[1]!==hi||old[2]!==links)throw Error("spin swap");rep.delete(p);transpositionTests++}else rep.set(p,[lo,hi,links])}
 if(!min||lo*min[1]<min[0]*x)min=[lo,x];if(!max||hi*max[1]>max[0]*x)max=[hi,x];N+=x*x;Hlo+=x*lo;Hhi+=x*hi}
 if(rep.size||transpositionTests!==M*(M-1)/2)throw Error("swap closure");
 let r={D:q.length,fullStates:M*M,vis,full,N:String(N),Hlo:String(Hlo),Hhi:String(Hhi),S:String(S),min:[String(min[0]),String(min[1]*S)],max:[String(max[0]),String(max[1]*S)],L12:String(floor(min[0]*T,min[1]*S)),U12:String(-floor(-Hhi*T,N*S)),rayleighLo12:String(floor(Hlo*T,N*S))};for(let [k,v]of Object.entries(expected)){if(k==="min"||k==="max"){if(BigInt(r[k][0])*BigInt(v[1])!==BigInt(r[k][1])*BigInt(v[0]))throw Error(k)}else if(String(r[k])!==String(v))throw Error(k+" "+r[k]+" "+v)}return {r,transpositionTests}}
function finalizeMI(src,scalar,r55,r66,expected){
 let a=src.priorUpperLine.match(/raw ([^ ]+) upper ([^ ]+)/),[p,q]=a[1].split("/").map(BigInt),[u,v]=a[2].split("/").map(BigInt),U=u*10n**12n/v,L=-34673122040000n;if(q<=0n||v<=0n||p*v>u*q||u*10n**12n%v||U!==-34580478552000n)throw Error("prior U");let rows=scalar.rows.map(x=>({...x,gap:String(BigInt(x.L)-U)})),lookup=new Map(rows.map(x=>[x.u+","+x.v,x])),all=[];for(let u=0;u<=11;u++)for(let v=0;v<=11;v++){let z=lookup.get(Math.min(u,v)+","+Math.max(u,v));all.push({...z,u,v})}let others=all.filter(x=>!(x.u===5&&x.v===6)&&!(x.u===6&&x.v===5));if(others.length!==142||others.some(x=>BigInt(x.gap)<100000000000n))throw Error("gate");let min=xs=>xs.reduce((a,b)=>BigInt(a.L)<BigInt(b.L)?a:b),minOther=min(rows.filter(x=>!(x.u===5&&x.v===6))),l10=BigInt(min(all.filter(x=>x.u+x.v===10)).L),l12=BigInt(min(all.filter(x=>x.u+x.v===12)).L),u10=BigInt(r55.U12),u12=BigInt(r66.U12),pole10=BigInt(min(all.filter(x=>x.u+x.v===10&&x.u!==x.v)).L),pole12=BigInt(min(all.filter(x=>x.u+x.v===12&&x.u!==x.v)).L),pole11=BigInt(min(others.filter(x=>x.u+x.v===11)).L);
 let final={rows,minOther,gap:String(BigInt(minOther.L)-U),spinPole11:String(pole11),spinGap11:String(pole11-U),minus:[String(l10-U),String(u10-L)],plus:[String(l12-U),String(u12-L)],chargeGap:[String(l10+l12-2n*U),String(u10+u12-2n*L)],adjacentSingletNonwins:[String(pole10-u10),String(pole12-u12)]};if(JSON.stringify(final)!==JSON.stringify(expected))throw Error("final");return{final,ordered:all}}
const fs=require('fs'),p=require('path'),dir=process.argv[2],read=n=>JSON.parse(fs.readFileSync(p.join(dir,n),'utf8')),src=read('source.json'),expected=read('rows.json'),q=Array.from({length:18},(_,i)=>read('q55_'+String(i).padStart(2,'0')+'.json')).flat(),chain=chainMI(src,expected),scalar=auditScalar(src,expected.scalar),r55=auditMIAdjacent(chain,q,5,expected.r55),r66=auditMIAdjacent(chain,q,6,expected.r66);console.log(JSON.stringify({chain,scalar,r55,r66,final:finalizeMI(src,scalar,r55.r,r66.r,expected.final)},null,2));
