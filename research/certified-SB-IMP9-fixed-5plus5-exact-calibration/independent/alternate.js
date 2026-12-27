
function alternate(src,rawQ,expected){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),primitive=a=>{let g=a.reduce((x,y)=>gcd(x,y),0n);if(!g)throw Error("rank");return a.map(x=>x/g)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const str=r=>r.join('/');
 function dyadic(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x,true);let low=BigInt(v.getUint32(0,true)),high=v.getUint32(4,true),exp=(high>>>20)&2047;if(exp===2047)throw Error("nonfinite");let m=BigInt(high&0xfffff)*4294967296n+low;if(exp)m+=2n**52n;let pow=(exp||1)-1075;if(high>>>31)m=-m;return pow<0?R(m,2n**BigInt(-pow)):R(m*2n**BigInt(pow))}
 if(src.actual.U!==2||JSON.stringify(src.sector)!=="[5,5]"||JSON.stringify(src.actual.spins.up)!==JSON.stringify(src.actual.spins.dn))throw Error("actual");
 let d=src.actual.spins.up;if(d[1].length!==9||d[1].some(x=>x[2]!==0))throw Error("bath");let D=2n**100n,den=x=>{let r=dyadic(x);if(D%r[1])throw Error("den");return r[0]*(D/r[1])},H=Array.from({length:10},()=>Array(10).fill(0n));H[0][0]=den(d[0]);for(let i=1;i<10;i++){H[i][i]=den(d[1][i-1][0]);H[i][0]=H[0][i]=den(d[1][i-1][1]);}
 let mv=x=>H.map(r=>dot(r,x)),e0=[1n,...Array(9).fill(0n)],pow=e0,vec=[];
 // Independent full Gram-Schmidt of integer powers, reduce each vector to primitive gcd, orient to positive neighbor.
 for(let j=0;j<10;j++){let v=pow.slice();for(let u of vec){let z=dot(u,u),w=dot(u,v);v=primitive(v.map((x,i)=>z*x-w*u[i]));}if(j&&dot(vec[j-1],mv(v))<0n)v=v.map(x=>-x);if(j&&v[0]!==0n)throw Error("bath not orthogonal");if(vec.some(u=>dot(u,v)!==0n))throw Error("orthogonal");vec.push(v);if(j<9)pow=primitive(mv(pow));}
 let norms=vec.map(x=>dot(x,x));if(norms.some(x=>x<=0n))throw Error("norm");let alpha=[],beta=[];
 for(let i=0;i<10;i++)for(let j=0;j<=i;j++){let v=dot(vec[i],mv(vec[j]));if(i===j)alpha.push(R(v,D*norms[i]));else if(i===j+1){if(v<=0n)throw Error("beta");beta.push(R(v*v,D*D*norms[i]*norms[j]));}else if(v!==0n)throw Error("not tridiagonal");}
 let S=10n**16n,isqrt=x=>{if(x<0n)throw Error("sqrt");if(x===0n)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}},alo=alpha.map(([a,b])=>floor(a*S,b)),blo=beta.map(([a,b])=>{let z=isqrt(a*S*S/b);if(z*z*b>a*S*S||(z+1n)**2n*b<=a*S*S)throw Error("sqrt bounds");return z});
 let chain={al:alpha.map(str),be:beta.map(str),alo:alo.map(String),blo:blo.map(String),scale:String(S)};if(JSON.stringify(chain)!==JSON.stringify(expected.chain))throw Error("chain mismatch");
 let masks=[];function comb(i,left,v){if(left===0){masks.push(v);return}for(let j=i;j<=10-left;j++)comb(j+1,left-1,v|(1<<j))}comb(0,5,0);masks.sort((a,b)=>a-b);if(masks.length!==252)throw Error("rank census");let idx=new Map(masks.map((x,i)=>[x,i])),q=rawQ.map(BigInt),M=masks.length;
 function tri(i,j){return i>=j?i*(i+1)/2+j:j*(j+1)/2+i}
 const parity=x=>{let p=0;while(x){p^=1;x&=x-1}return p},gauge=x=>parity(x&0b10101010101010101010)?-1:1;
 function neighbors(mask){let out=[];for(let s=0;s<2;s++)for(let k=0;k<9;k++){let a=s*10+k,b=a+1,aa=1<<a,bb=1<<b;if(Boolean(mask&aa)===Boolean(mask&bb))continue;
 let src=mask&aa?a:b,dst=src===a?b:a,sg=parity(mask&((1<<src)-1))?-1:1,mid=mask^(1<<src);sg*=parity(mid&((1<<dst)-1))?-1:1;let child=mid|(1<<dst);
 // Verify physical adjacent CAR bare + and alternate sign chain orbital gauge flips.
 if(sg!==1||gauge(mask)*gauge(child)!==-1||!(child&(1<<dst))||child&(1<<src))throw Error("literal sign");
 let reverse=child^(1<<dst),revsg=(parity(child&((1<<dst)-1))?-1:1)*(parity(reverse&((1<<src)-1))?-1:1);if((reverse|(1<<src))!==mask||revsg!==1)throw Error("reverse");
 let i=idx.get(child&1023),j=idx.get(child>>10);if(i===undefined||j===undefined)throw Error("rank");out.push({i,j,b:k});
 }return out;}
 let one=neighbors(masks[0]|(masks[0]<<10)); // product connectivity checked by one-spin swaps below.
 let seen=new Set([masks[0]]),queue=[masks[0]];while(queue.length){let v=queue.pop();for(let k=0;k<9;k++)if(Boolean(v&(1<<k))!==Boolean(v&(1<<(k+1)))){let w=v^(3<<k);if(!seen.has(w)){seen.add(w);queue.push(w)}}}if(seen.size!==M)throw Error("connected");
 // Full ordered physical Fock states, not quotient row expansion; verify orbit equality by direct physical incidences.
 function contraction(q){if(q.length!==M*(M+1)/2||q.some(x=>x<=0n))throw Error("positive q");let N=0n,Hlo=0n,Hhi=0n,loPair=null,hiPair=null,vis=0,full=0,repLinks=new Map,repRows=new Map,check=0;
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){let mask=masks[i]|masks[j]<<10,p=tri(i,j),x=q[p],diag=0n;for(let s=0;s<2;s++)for(let k=0;k<10;k++)if(mask&(1<<(s*10+k)))diag+=alo[k];if((mask&1)&&(mask&(1<<10)))diag+=2n*S;
 let lo=diag*x,hi=(diag+10n)*x,links=neighbors(mask),cnt=new Map;
 for(let z of links){let r=tri(z.i,z.j),w=q[r];lo-=(blo[z.b]+1n)*w;hi-=blo[z.b]*w;let key=r*10+z.b;cnt.set(key,(cnt.get(key)||0)+1)}
 full+=links.length;if(i>=j){vis+=links.length;repLinks.set(p,cnt);repRows.set(p,[lo,hi])}else{let old=repRows.get(p);if(!old){ // transpose row generated later: check counts via direct swapped mask
 let trans=neighbors(masks[j]|masks[i]<<10),t=new Map;for(let z of trans){let k=tri(z.i,z.j)*10+z.b;t.set(k,(t.get(k)||0)+1)}if(t.size!==cnt.size||[...cnt].some(([k,v])=>t.get(k)!==v))throw Error("swap");
 }else if(old[0]!==lo||old[1]!==hi)throw Error("swap energy");}
 if(!loPair||lo*loPair[1]<loPair[0]*x)loPair=[lo,x];if(!hiPair||hi*hiPair[1]>hiPair[0]*x)hiPair=[hi,x];N+=x*x;Hlo+=lo*x;Hhi+=hi*x;
 }
 let weight=Array(q.length).fill(2);for(let i=0;i<M;i++)weight[tri(i,i)]=1;
 for(let [p,c]of repLinks)for(let [key,v]of c){let r=Math.floor(key/10),b=key%10,rr=repLinks.get(r).get(p*10+b)||0;if(weight[p]*v!==weight[r]*rr)throw Error("weighted reciprocity");check++;}
 let T=10n**12n;return{D:q.length,fullStates:M*M,vis,full,N:String(N),Hlo:String(Hlo),Hhi:String(Hhi),S:String(S),min:[String(loPair[0]),String(loPair[1]*S)],max:[String(hiPair[0]),String(hiPair[1]*S)],L12:String(floor(loPair[0]*T,loPair[1]*S)),U12:String(ceil(Hhi*T,N*S)),rayleighLo12:String(floor(Hlo*T,N*S)),weightedChecks:check};
 }
 function compare(r,a){for(let k of Object.keys(a)){if(k==="min"||k==="max"){if(BigInt(r[k][0])*BigInt(a[k][1])!==BigInt(r[k][1])*BigInt(a[k][0]))throw Error(k)}else if(String(r[k])!==String(a[k]))throw Error(k+" mismatch "+r[k]+" vs "+a[k])}}
 let result=contraction(q);compare(result,expected.result);let mut=q.slice();mut[0]=mut[0]*101n/100n;let mutation=contraction(mut);compare(mutation,expected.mutation);let zero=q.slice();zero[0]=0n;let rejected=false;try{contraction(zero)}catch(e){if(!String(e).includes("positive q"))throw e;rejected=true}if(!rejected)throw Error("zero");
 return {chain,result,mutation,zeroRejected:rejected,orthogonalPrimitiveBasis:vec.map(x=>x.map(String)),norms:norms.map(String),singleSpinConnected:seen.size,physicalNonzeros:result.full+result.fullStates};
}

const fs=require('fs'),src=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),expected=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),q=process.argv.slice(4).flatMap(p=>JSON.parse(fs.readFileSync(p,'utf8')));console.log(JSON.stringify(alternate(src,q,expected),null,2));
