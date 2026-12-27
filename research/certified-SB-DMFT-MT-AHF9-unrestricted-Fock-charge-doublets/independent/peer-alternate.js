
function alternateDMFT(src,rawQ,expected){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),primitive=a=>{let g=a.reduce((x,y)=>gcd(x,y),0n);if(!g)throw Error("rank");return a.map(x=>x/g)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const str=r=>r.join('/');
 function dyadic(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x,true);let low=BigInt(v.getUint32(0,true)),high=v.getUint32(4,true),exp=(high>>>20)&2047;if(exp===2047)throw Error("nonfinite");let m=BigInt(high&0xfffff)*4294967296n+low;if(exp)m+=2n**52n;let pow=(exp||1)-1075;if(high>>>31)m=-m;return pow<0?R(m,2n**BigInt(-pow)):R(m*2n**BigInt(pow))}
 if(src.actual.U!==4||JSON.stringify(src.sector)!=="[4,4]"||JSON.stringify(src.actual.spins.up)!==JSON.stringify(src.actual.spins.dn))throw Error("actual");
 let d=src.actual.spins.up;if(d[1].length!==9||d[1].some(x=>x[2]!==0))throw Error("bath");let D=2n**100n,den=x=>{let r=dyadic(x);if(D%r[1])throw Error("den");return r[0]*(D/r[1])},H=Array.from({length:10},()=>Array(10).fill(0n));H[0][0]=den(d[0]);for(let i=1;i<10;i++){H[i][i]=den(d[1][i-1][0]);H[i][0]=H[0][i]=den(d[1][i-1][1]);}
 let mv=x=>H.map(r=>dot(r,x)),e0=[1n,...Array(9).fill(0n)],pow=e0,vec=[];
 // Independent full Gram-Schmidt of integer powers, reduce each vector to primitive gcd, orient to positive neighbor.
 for(let j=0;j<10;j++){let v=pow.slice();for(let u of vec){let z=dot(u,u),w=dot(u,v);v=primitive(v.map((x,i)=>z*x-w*u[i]));}if(j&&dot(vec[j-1],mv(v))<0n)v=v.map(x=>-x);if(j&&v[0]!==0n)throw Error("bath not orthogonal");if(vec.some(u=>dot(u,v)!==0n))throw Error("orthogonal");vec.push(v);if(j<9)pow=primitive(mv(pow));}
 let norms=vec.map(x=>dot(x,x));if(norms.some(x=>x<=0n))throw Error("norm");let alpha=[],beta=[];
 for(let i=0;i<10;i++)for(let j=0;j<=i;j++){let v=dot(vec[i],mv(vec[j]));if(i===j)alpha.push(R(v,D*norms[i]));else if(i===j+1){if(v<=0n)throw Error("beta");beta.push(R(v*v,D*D*norms[i]*norms[j]));}else if(v!==0n)throw Error("not tridiagonal");}
 let S=10n**16n,isqrt=x=>{if(x<0n)throw Error("sqrt");if(x===0n)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}},alo=alpha.map(([a,b])=>floor(a*S,b)),blo=beta.map(([a,b])=>{let z=isqrt(a*S*S/b);if(z*z*b>a*S*S||(z+1n)**2n*b<=a*S*S)throw Error("sqrt bounds");return z});
 let chain={al:alpha.map(str),be:beta.map(str),alo:alo.map(String),blo:blo.map(String),scale:String(S)};if(JSON.stringify(chain)!==JSON.stringify(expected.chain))throw Error("chain mismatch");

 // Exact scalar comparison via independently summed rational Schur complement.
 const T=10n**12n,e=d[1].map(x=>floor(den(x[0])*T,D)),v=d[1].map(x=>floor(den(x[1])*T,D)),ed=floor(den(d[0])*T,D);
 function inertia(x,a){const p=e.map(z=>z-x);if(p.some(z=>z===0n))return null;let A=ed+a-x,B=1n;for(let i=0;i<9;i++){[A,B]=R(A*p[i]-B*v[i]*v[i],B*p[i]);}if(A===0n)return null;return p.filter(z=>z<0n).length+(A<0n?1:0)}
 let scalar={scale:String(T),e:e.map(String),v:v.map(String),ed:String(ed),floor:[],rows:[]},calls=0;
 for(let j=0;j<=200;j++){let aa=BigInt(j)*T/50n,ev=[];for(let k=0;k<10;k++){let lo=-12n*T,hi=12n*T;if(inertia(lo,aa)!==0||inertia(hi,aa)!==10)throw Error("endpoint");while(hi-lo>4n){let x=(hi+lo)/2n,c=inertia(x,aa);calls++;if(c===null){x++;c=inertia(x,aa);if(c===null){x-=2n;c=inertia(x,aa);if(c===null)break}}if(c<=k)lo=x;else hi=x}if(inertia(lo,aa)>k||inertia(hi,aa)<=k)throw Error("bracket");ev.push(lo-10n)}let sp=[0n];for(let x of ev)sp.push(x+sp.at(-1));scalar.floor.push({a:String(aa),ev:ev.map(String),sp:sp.map(String)})}
 for(let u=0;u<=10;u++)for(let w=u;w<=10;w++){let best=null;for(let r of scalar.floor){let g=BigInt(r.sp[u])+BigInt(r.sp[w])-BigInt(r.a);if(!best||g>best.L)best={L:g,a:r.a}}scalar.rows.push({u,v:w,L:String(best.L),a:best.a})}
 if(JSON.stringify(scalar)!==JSON.stringify(expected.scalar))throw Error("scalar mismatch");
 // Independently full literal ordered CAR matrices rather than representative compression.
 const rankMasks=k=>{let m=[];function comb(i,l,x){if(!l){m.push(x);return}for(let j=i;j<=10-l;j++)comb(j+1,l-1,x|(1<<j))}comb(0,k,0);m.sort((a,b)=>a-b);return m};
 const parity=x=>{let r=0;while(x){r^=1;x&=x-1}return r},gauge=x=>parity(x&0xAAAAA)?-1:1;
 const tri=(i,j)=>i>=j?i*(i+1)/2+j:j*(j+1)/2+i;
 function contraction(u,w,qq){let U=rankMasks(u),V=rankMasks(w),M=U.length,J=V.length,bal=u===w,iu=new Map(U.map((x,i)=>[x,i])),iv=new Map(V.map((x,i)=>[x,i])),Q=qq.map(BigInt);if(Q.length!==(bal?M*(M+1)/2:M*J)||Q.some(x=>x<=0n))throw Error("positive q");
 let N=0n,Hlo=0n,Hhi=0n,l=null,r=null,full=0,vis=0,reverse=0,orbit=0;
 for(let i=0;i<M;i++)for(let j=0;j<J;j++){let mask=U[i]|V[j]<<10,p=bal?tri(i,j):i*J+j,x=Q[p],d=0n;
 for(let s=0;s<2;s++)for(let k=0;k<10;k++)if(mask&(1<<(10*s+k)))d+=alo[k];if((mask&1)&&(mask&1024))d+=4n*S;
 let lo=d*x,hi=(d+BigInt(u+w))*x;
 for(let s=0;s<2;s++)for(let k=0;k<9;k++){let a=10*s+k,b=a+1,A=1<<a,B=1<<b;if(Boolean(mask&A)===Boolean(mask&B))continue;
 let from=mask&A?a:b,to=from===a?b:a,mid=mask^(1<<from),z=mid|(1<<to),sg=(parity(mask&((1<<from)-1))?-1:1)*(parity(mid&((1<<to)-1))?-1:1);if(sg!==1||gauge(mask)*gauge(z)!==-1)throw Error("CAR");
 let back=z^(1<<to),sg2=(parity(z&((1<<to)-1))?-1:1)*(parity(back&((1<<from)-1))?-1:1);if((back|(1<<from))!==mask||sg2!==1)throw Error("reverse");reverse++;
 let ri=iu.get(z&1023),rj=iv.get(z>>10);if(ri===undefined||rj===undefined)throw Error("rank");
 let y=Q[bal?tri(ri,rj):ri*J+rj];if(bal){ // explicit swapped directed transition maps to the same quotient incidence.
 let sw=(z>>10)|((z&1023)<<10),si=iu.get(sw&1023),sj=iv.get(sw>>10);if(tri(si,sj)!==tri(ri,rj))throw Error("swap");orbit++}
 lo-=(blo[k]+1n)*y;hi-=blo[k]*y;full++;if(bal&&i>=j)vis++;
 }
 if(!l||lo*l[1]<l[0]*x)l=[lo,x];if(!r||hi*r[1]>r[0]*x)r=[hi,x];N+=x*x;Hlo+=lo*x;Hhi+=hi*x;
 }
 const min=[String(l[0]),String(l[1]*S)],max=[String(r[0]),String(r[1]*S)];
 const L12=String(floor(l[0]*T,l[1]*S)),U12=String(ceil(Hhi*T,N*S));let rows=bal?{D:Q.length,fullStates:M*J,vis,full,N:String(N),Hlo:String(Hlo),Hhi:String(Hhi),S:String(S),min,max,L12,U12,rayleighLo12:String(floor(Hlo*T,N*S))}:{u,v:w,D:Q.length,links:full,L12,U12,min,N:String(N),Hhi:String(Hhi)};
 return {rows,reverse,orbit};
 }
 function compare(a,b){for(let k of Object.keys(b)){if(k==="min"||k==="max"){if(BigInt(a[k][0])*BigInt(b[k][1])!==BigInt(a[k][1])*BigInt(b[k][0]))throw Error("ratio "+k)}else if(String(a[k])!==String(b[k]))throw Error("mismatch "+k)}}
 let fixed=contraction(4,4,rawQ["44"]),mixed=[contraction(3,4,rawQ["34"]),contraction(4,5,rawQ["45"])];compare(fixed.rows,expected.fixed);mixed.forEach((a,i)=>compare(a.rows,expected.mixed[i]));
 let q=rawQ["44"].slice();q[0]=String(BigInt(q[0])*101n/100n);let mutation=contraction(4,4,q);compare(mutation.rows,expected.mutation);q[0]="0";let zeroRejected=false;try{contraction(4,4,q)}catch(e){if(!String(e).includes("positive q"))throw e;zeroRejected=true}
 if(!zeroRejected||BigInt(mutation.rows.U12)-BigInt(mutation.rows.L12)<=10000000n)throw Error("control");
 let U0=BigInt(fixed.rows.U12),L0=BigInt(fixed.rows.L12);
 let selected=scalar.rows.map(a=>{let L=BigInt(a.L),method="scalar shift";if(a.u===a.v&&a.u===4){L=L0;method="positive q balanced"}if(a.u===3&&a.v===4){L=BigInt(mixed[0].rows.L12);method="positive q"}if(a.u===4&&a.v===5){L=BigInt(mixed[1].rows.L12);method="positive q"}return {...a,selected:String(L),method,gap:String(L-U0)}});if(JSON.stringify(selected)!==JSON.stringify(expected.rows))throw Error("sector selection");
 const min=(arr)=>arr.reduce((a,b)=>a<b?a:b),other=selected.filter(x=>x.u!==4||x.v!==4),charge=n=>selected.filter(x=>x.u+x.v===n),L7=BigInt(mixed[0].rows.L12),U7=BigInt(mixed[0].rows.U12),L9=BigInt(mixed[1].rows.L12),U9=BigInt(mixed[1].rows.U12);
 let g=min(other.map(x=>BigInt(x.gap))),g7=min(charge(7).filter(x=>x.v-x.u>=3).map(x=>BigInt(x.selected)-U7)),g9=min(charge(9).filter(x=>x.v-x.u>=3).map(x=>BigInt(x.selected)-U9)),g8=min(charge(8).filter(x=>x.u!==x.v).map(x=>BigInt(x.selected)-U0));
 if(g<10000000000n||g7<=0n||g9<=0n||g8<=0n)throw Error("scope");
 let out={global:[L0,U0],allOther:g,otherOrdered:other.reduce((s,x)=>s+(x.u===x.v?1:2),0),scalarOtherOrdered:other.filter(x=>x.method==="scalar shift").reduce((s,x)=>s+(x.u===x.v?1:2),0),spinN8:g8,spinN7:g7,spinN9:g9,remove:[L7-U0,U7-L0],add:[L9-U0,U9-L0],charge:[L7+L9-2n*U0,U7+U9-2n*L0]};
 return {chain,scalar,scalarBisectionCalls:calls,fixed,mixed,selected,mutation,zeroRejected,physical:JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v)),integerBasis:vec.map(x=>x.map(String))};
}

if (typeof require==="function"&&typeof module!=="undefined"&&require.main===module){const fs=require("fs"),read=p=>JSON.parse(fs.readFileSync(p,"utf8"));let q={};for(let [uv,n] of [["44",8],["34",5],["45",9]])q[uv]=Array.from({length:n},(_,j)=>read("q"+uv+"_"+String(j).padStart(2,"0")+".json")).flat();console.log(JSON.stringify(alternateDMFT(read("source.json"),q,read("rows.json")),null,2));}
