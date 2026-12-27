function audit(author){
const S=10n**9n,gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),sc=(a,b,c=1n)=>mul(a,F(b,c)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b),assert=(x,msg)=>{if(!x)throw Error(msg)},zero=F(0n);
 function atan(m,n){let a=zero;for(let j=0;j<n;j++)a=add(a,F(j%2?-1n:1n,BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1)));return a}
 let pl=add(sc(atan(5,32),16n),sc(atan(239,33),-4n)),pu=add(sc(atan(5,33),16n),sc(atan(239,32),-4n));
 function cosine(t,n){let a=F(1n),p=F(1n),x=mul(t,t);for(let j=1;j<=n;j++){p=sc(mul(p,x),-1n,BigInt(2*j*(2*j-1)));a=add(a,p)}return sc(a,2n)}
 let c=Array(32);c[0]=[2n*S,2n*S];c[8]=[0n,0n];for(let j=1;j<8;j++){let l=cosine(sc(pu,BigInt(j),16n),15),u=cosine(sc(pl,BigInt(j),16n),16);c[j]=[floor(l[0]*S,l[1]),ceil(u[0]*S,u[1])]}
 for(let j=9;j<=16;j++)c[j]=[-c[16-j][1],-c[16-j][0]];for(let j=17;j<32;j++)c[j]=c[32-j];
 for(let j=0;j<32;j++){let [l,u]=author.c[j].map(BigInt);assert(l<=c[j][0]&&u>=c[j][1],'author enclosing independent tighter cosine '+j)}
 let bits=Array.from({length:32},(_,i)=>1n<<BigInt(i)),occ=m=>bits.map((b,j)=>m&b?j:-1).filter(j=>j>=0),sector=m=>occ(m).reduce((s,x)=>(s+x)%32,0),rank=m=>occ(m).length,energy=(m,cc)=>occ(m).reduce(([a,b],j)=>[a-cc[j][1],b-cc[j][0]],[0n,0n]),mask=a=>a.reduce((s,j)=>s|bits[j],0n);
 let A=author.c.map(r=>r.map(BigInt)),base=mask(Array.from({length:32},(_,j)=>j).filter(j=>j<8||j>24));assert(rank(base)===15&&sector(base)===0,'neg shell');
 // Alternate combine all independent hole/add subsets; no repeated nested pair loop ordering.
 function subsets(xs,n){if(n===0)return[0n];if(xs.length<n)return[];return [...subsets(xs.slice(1),n),...subsets(xs.slice(1),n-1).map(y=>y|bits[xs[0]])]}
 let all=new Set;for(let z of [8,24]){let m=base|bits[z],p=occ(m),q=occ(((1n<<32n)-1n)^m);for(let n=0;n<=2;n++)for(let h of subsets(p,n))for(let a of subsets(q,n))all.add((m^h)|a)}
 assert(all.size===25682,'census');let groups=Array.from({length:32},()=>[]);for(let m of all){assert(rank(m)===16,'rank');let [lo,hi]=energy(m,A);groups[sector(m)].push({m:Number(m),k:sector(m),lo:String(lo),hi:String(hi)})}
 for(let k=0;k<32;k++){let r=groups[k];r.sort((a,b)=>Number(BigInt(a.hi)-BigInt(b.hi))||a.m-b.m);assert(JSON.stringify({k,n:r.length,states:r.slice(0,2)})===JSON.stringify(author.results[k]),'rank rows '+k);assert(r[0].m!==r[1].m&&BigInt(r[1].hi)*15625n< -197504n*S,'obstruction')}
 // All determinants via rank and momentum DP: retain two smallest *upper* energies per cell, same additive per-orbital upper, safe for true second kinetic energy.
 let dp=Array.from({length:17},()=>Array.from({length:32},()=>[]));dp[0][0]=[{m:0n,e:0n}];for(let j=0;j<32;j++)for(let n=Math.min(j+1,16);n>=1;n--)for(let k=0;k<32;k++){let dst=dp[n][k],src=dp[n-1][(k-j+32)%32];let z=dst.concat(src.map(r=>({m:r.m|bits[j],e:r.e-c[j][0]})));z.sort((a,b)=>a.e<b.e?-1:a.e>b.e?1:a.m<b.m?-1:1);dp[n][k]=z.slice(0,2)}
 let result=dp[16].map((r,k)=>({k,states:r.map(x=>{assert(rank(x.m)===16&&sector(x.m)===k&&energy(x.m,c)[1]===x.e,'DP final');return{mask:String(x.m),energy:energy(x.m,c).map(String)}})}));assert(result.every(r=>r.states.length===2&&r.states[0].mask!==r.states[1].mask&&BigInt(r.states[1].energy[1])*15625n< -197504n*S),'DP obstruction');
 return{count:all.size,independentCos:c.map(x=>x.map(String)),literalRows:groups.map((r,k)=>({k,n:r.length,states:r.slice(0,2)})),allDeterminantDP:result,worst:result.reduce((a,b)=>BigInt(a.states[1].energy[1])>BigInt(b.states[1].energy[1])?a:b)}
}
const fs=require('fs'),crypto=require('crypto');const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='c54a684c3f67386df5832569afb4a0825a3ecacd')throw Error('author rows SHA');console.log(JSON.stringify(audit(JSON.parse(b)),null,2));