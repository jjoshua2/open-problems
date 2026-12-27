
function audit(I,author,primitive){
 const D=10n**12n,M=12,assert=(x,m)=>{if(!x)throw Error(m)},ceil=(a,b)=>{assert(b>0n,"den");return a>=0n?(a+b-1n)/b:-((-a)/b)};
 const occ=[],F=[1n];for(let i=1;i<=M;i++)F.push(F.at(-1)*BigInt(i));for(let a=0;a<=M;a++)for(let b=0;b<=M;b++)for(let c=0;c<=M;c++)if(a+b+c<=M)occ.push([a,b,c]);
 const key=a=>a.join(","),idx=new Map(occ.map((a,i)=>[key(a),i])),n=occ.map(a=>a.reduce((s,x)=>s+x,0)),p=occ.map(a=>(a[0]+2*a[1]+3*a[2])%4),rev=occ.map(a=>idx.get(key([a[2],a[1],a[0]])));
 let edges=[],high=new Map;
 for(let x=0;x<occ.length;x++)for(let j=0;j<3;j++){let a=occ[x].slice();a[j]++;let k=key(a),y=idx.get(k);if(y!==undefined)edges.push([x,y,a[j]]);else{assert(n[x]===12,"high");if(!high.has(k))high.set(k,[]);high.get(k).push([x,a[j]])}}
 let sch=[];for(const l of high.values())for(const [x,v] of l)for(const [y,w] of l)sch.push([x,y,w]);
 assert(occ.length===455&&n.filter(x=>x===12).length===91&&high.size===105&&sch.length===741&&edges.length===1092,"census "+[occ.length,high.size,sch.length,edges.length]);
 let rrows=[],coarse=[],forwardCount=0,reverseCount=0;
 function calc(x,crude=null){
 let g=BigInt(x.g),B=4n*D*D,C=g*g,q=x.q.map(BigInt),E=x.trial?0n:BigInt(x.target)*B+2n*C*D,e=ceil(E,B),ap=x.trial?1n:BigInt(x.ap);
 assert(q.length===455&&q.every((v,i)=>i===0&&x.Q?v===0n:v>0n),"q sign");
 let W=occ.map((a,i)=>C**BigInt(n[i])*B**BigInt(M-n[i])*(F[M]/a.reduce((s,j)=>s*F[j],1n)));
 for(let [i,j,v] of edges)assert(W[i]*C===W[j]*B*BigInt(v),"metric low");
 // Schur high image weighted symmetry independently, preserving repeated diagonals.
 let zmap=new Map;for(let [i,j,w] of sch)zmap.set(i+":"+j,(zmap.get(i+":"+j)||0n)+BigInt(w));
 for(let [k,v] of zmap){let [i,j]=k.split(":").map(Number);assert(W[i]*v===W[j]*zmap.get(j+":"+i),"metric high")}
 let first=[],count=0,minPiv=null,fwd=0;
 if(!x.trial&&crude===null){
 assert(65n*B>=12n*C&&1849n*B>=16n*3n*C*65n,"far tail");
 assert(5n*D*B-E>6n*C*D,"dark gap");
 for(let d=0;d<=13;d++){
 let a=9n*D+BigInt(d)*D/2n-e;
 for(let k=64;k>=13-d;k--){a=BigInt(k+d)*D/2n-2n*D-e-ceil(3n*C*BigInt(k+1)*D*D,B*a);assert(a>0n,"pivot");count++;if(minPiv===null||a<minPiv)minPiv=a}assert(a>=ap,"ap");first.push(String(a));
 // Independent undivided forward leading determinant certification for full chain
 // with final scalar representing tail lower and first row subtract chosen ap.
 // Matrix is scaled by B*D, offdiagonal squares exact.
 let prev2=1n,prev=1n;for(let k=13-d;k<=65;k++){
 let diag=(k===65?(9n*D+BigInt(d)*D/2n):((BigInt(k+d)*D/2n)-2n*D))*B-E;
 if(k===13-d)diag-=ap*B;let v=k===13-d?diag:diag*prev-3n*C*B*D*D*BigInt(k)*prev2;
 assert(v>0n,"forward "+[x.g,x.m,d,k]);prev2=prev;prev=v;fwd++
 }
 }forwardCount+=fwd;
 }else if(crude!==null){let t=BigInt(crude);assert((9n*D/2n-t)>0n&&(9n*D/2n-t)**2n*B>=4n*3n*C*13n*D*D,"crude tail");ap=t-e;if(ap<=0n)return {g:String(g),m:x.m,Q:x.Q,target:x.target,reason:"nonpositive crude gap",gap:String(ap)}}
 const diag=(m,i)=>BigInt(n[i])*B/2n-B*BigInt([2,0,-2,0][(p[i]+m+4)%4]);
 function evaluate(q,m){let h=q.map((v,i)=>diag(m,i)*v),Z=q.map(()=>0n),norm=0n,H=0n,edgeH=0n,min=null,bad=0;
 for(let [i,j,w] of edges){h[i]-=C*q[j];h[j]-=B*BigInt(w)*q[i];edgeH-=2n*C*W[i]*q[i]*q[j]}
 for(let [i,j,w] of sch)Z[i]+=BigInt(w)*q[j];
 for(let i=0;i<q.length;i++){if(i===0&&x.Q)continue;norm+=W[i]*q[i]*q[i];H+=W[i]*q[i]*h[i];edgeH+=W[i]*q[i]*q[i]*diag(m,i);if(!x.trial){let v=(D*h[i]-E*q[i])*ap-C*D*D*Z[i];if(v<0n)bad++;if(min===null||v<min)min=v}}
 assert(H===edgeH,"energy symmetry");return {norm:String(norm),numerator:String(H-2n*C*norm),denominator:String(B*norm),upper:String(ceil((H-2n*C*norm)*D,B*norm)),bad,min:min===null?null:String(min)}
 }
 let vals=evaluate(q,x.m),revVals=evaluate(rev.map(i=>q[i]),(4-x.m)%4);assert(JSON.stringify(vals)===JSON.stringify(revVals),"conjugate");reverseCount++;
 let {norm,numerator,denominator,upper,bad,min}=vals;return {g:String(g),m:x.m,Q:x.Q,trial:!!x.trial,target:x.target??null,ap:x.ap??null,states:455-(x.Q?1:0),boundary:91,schlinks:741,bad,min,pivots:count,minPiv:minPiv===null?null:String(minPiv),first,norm,numerator,denominator,upper};
 }
 for(let x of I)rrows.push(calc(x));for(let x of I.filter(x=>x.m===2))coarse.push(calc(x,x.g==="707106781187"?"80000000000":x.g==="1000000000000"?"-1750000000000":"-2350000000000"));
 assert(JSON.stringify(rrows)===JSON.stringify(author.rows),"all original rows");assert(JSON.stringify(coarse)===JSON.stringify(primitive),"coarse");
 const results=[];for(const [g,L,U,ml,gate,q0] of [
 ["707106781187",-2392158815142n,-2392158815141n,-2029000000000n,-2000000000000n,-1800000000000n],
 ["1000000000000",-2834349023521n,-2834349023519n,-2632000000000n,-2600000000000n,-2500000000000n],
 ["1095445115010",-3043101753317n,-3043101753316n,-2916000000000n,-2900000000000n,-2850000000000n]]){
 let rr=rrows.filter(x=>x.g===g),trial=rr.find(x=>x.trial),z0=rr.find(x=>x.Q&&x.m===0),z1=rr.find(x=>x.Q&&x.m===1),z2=rr.find(x=>!x.Q&&x.m===2),low=rr.find(x=>!x.Q&&!x.trial&&x.m===1);let hi=BigInt(trial.upper);assert(rr.every(x=>!x.bad)&&BigInt(low.target)===ml&&BigInt(z0.target)===q0&&BigInt(z1.target)===gate&&BigInt(z2.target)===gate&&hi<gate&&hi<q0&&L+D/2n>gate,"spectral");
 results.push({g,gap:[String(ml-U),String(hi-L)],absolute:[String(ml),String(hi)],uniform:[String(L+D/2n),String(U+D/2n)],q0:[String(q0),z0.upper],uniformFirst:U+D/2n<q0,uniformQNonwin:BigInt(z0.upper)<L+D/2n,gate:String(gate)});
 }assert(JSON.stringify(results)===JSON.stringify(author.results),"results");
 return {census:{states:occ.length,Q:454,edges:edges.length,boundary:91,high:high.size,schlinks:sch.length,schUnique:new Set(sch.map(([i,j])=>i+":"+j)).size},forwardCount,reverseCount,rows:rrows,coarse,results}
}

const fs=require('fs'),crypto=require('crypto');
const read=(p,s)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s)throw Error('Git SHA '+p);return JSON.parse(b)};
if(process.argv.length!==5)throw Error('usage: node alternate.js inputs.json rows.json coarse-control.json');
const I=read(process.argv[2],'9b5fdda071a3deb8ecb2c581f25a22cdcb31c7a1'),a=read(process.argv[3],'a4009999acdc20ee9722e5e7558b4600c84343a6'),c=read(process.argv[4],'207679b2a48246928244fcc24dbd529f1b2f6e88');
console.log(JSON.stringify(audit(I,a,c),null,2));
