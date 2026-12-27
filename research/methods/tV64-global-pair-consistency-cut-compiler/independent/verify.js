function direct(C){
 const assert=(x,m)=>{if(!x)throw Error(m)},full=(1<<20)-1,weights=new Map,pc=m=>{let n=0;for(;m;m&=m-1)n++;return n};
 for(let [mask,q] of C){assert(pc(mask)===10&&Number.isSafeInteger(q)&&q!==0,'rank/integer');let w=BigInt(q)**2n,O=new Set;
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){let n=0;for(let j=0;j<20;j++)if(mask>>j&1){let x=j%4,y=j>>2;n|=1<<((b?4-y:y)*4+(a?3-x:x))}O.add(n);O.add(full^n)}
 assert(Math.min(...O)===mask,'canonical');for(let n of O){assert(!weights.has(n),'disjoint');weights.set(n,w)}}
 let norm=0n,one=Array(20).fill(0n),two=Array.from({length:20},()=>Array(20).fill(0n));
 for(let [m,w]of weights){norm+=w;let occ=[];for(let j=0;j<20;j++)if(m>>j&1){one[j]+=w;occ.push(j)}for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)two[occ[i]][occ[j]]+=w}
 let cl=(x,y)=>[Math.min(x,8-x),Math.min(y,8-y)].sort((a,b)=>b-a).join(','),mult=new Map;for(let x=0;x<8;x++)for(let y=0;y<8;y++){let c=cl(x,y);mult.set(c,(mult.get(c)||0)+1)}
 let groups=new Map;for(let i=0;i<20;i++)for(let j=i+1;j<20;j++){let c=cl(Math.abs(i%4-j%4),Math.abs((i>>2)-(j>>2))),num=norm-2n*(one[i]+one[j])+4n*two[i][j];if(!groups.has(c))groups.set(c,[]);groups.get(c).push([i,j,String(num)])}
 return{support:weights.size,norm:String(norm),rows:[...groups].map(([k,pairs])=>{let v=pairs.reduce((s,p)=>s+BigInt(p[2]),0n);return{k,n:pairs.length,m:mult.get(k),numerator:String(v),denominator:String(norm*BigInt(pairs.length)),staggered:String(k.split(',').map(Number).reduce((s,v)=>s+v,0)%2?-v:v),pairs}})}
}
function globalAudit(M,expected,compiled){
 let assert=(x,m)=>{if(!x)throw Error(m)},gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},lcm=(a,b)=>a/gcd(a,b)*b;
 let N=BigInt(M.norm),D=M.rows.reduce((d,r)=>lcm(d,BigInt(r.denominator)),N),C=new Map;
 let cls=(x,y)=>[Math.min(x,8-x),Math.min(y,8-y)].sort((a,b)=>b-a).join(',');
 let offsets=Array.from({length:64},(_,m)=>[m%8,m>>3]),counts=new Map;
 for(let [x,y]of offsets){let c=cls(x,y);counts.set(c,(counts.get(c)||0)+1)}
 assert(M.rows.length===13&&M.rows.reduce((s,r)=>s+r.n,0)===190&&M.rows.reduce((s,r)=>s+r.m,0)===62,'coverage');
 for(let r of M.rows){assert(r.m===counts.get(r.k)&&BigInt(r.staggered)>0n,'counts/sign');C.set(r.k,BigInt(r.numerator)*(D/BigInt(r.denominator)))}
 let sum=0n;for(let [c,v]of C)sum+=v*BigInt(counts.get(c));C.set('0,0',D);C.set('4,4',-D-sum);
 let same=(x,y,a)=>BigInt(a[0])*y===x*BigInt(a[1]);assert(same(sum,D,expected.sum)&&same(C.get('4,4'),D,expected.missing),'missing');
 let cos2=[[2n,0n],[0n,1n],[0n,0n],[0n,-1n],[-2n,0n],[0n,-1n],[0n,0n],[0n,1n]],neg=[],rows=[];
 const R=1414213562373n,S=10n**12n;assert(R*R<2n*S*S&&(R+1n)**2n>2n*S*S,'sqrt bracket');
 for(let k=0;k<8;k++)for(let l=0;l<8;l++){let a=0n,b=0n,coeff=new Map,s=(k+l)%2?-1n:1n;for(let [x,y]of offsets){let c=cls(x,y),[u,v]=cos2[(k*x+l*y)%8],w=C.get(c);a+=u*w;b+=v*w;if(c!=='4,4'&&c!=='0,0'){let [pa,pb]=coeff.get(c)||[0n,0n];coeff.set(c,[pa+u-2n*s,pb+v])}}
 let sign=a===0n?Math.sign(Number(b)):b===0n?Math.sign(Number(a)):a>0n&&b>0n?1:a<0n&&b<0n?-1:(a*a>2n*b*b?(a>0n?1:-1):(b>0n?1:-1));
 let e=expected.all[8*k+l];assert(same(a,2n*D,e.a)&&same(b,2n*D,e.b)&&sign===e.sign,'fourier');if(sign<0)neg.push([k,l]);
 let c=compiled.fourier[8*k+l],guard=0n,A=2n*D*(1n-s),B=0n;assert(c.constant===Number(1n-s),'constant');for(let q of c.pairWeights){let [u,v]=coeff.get(q.key),n=M.rows.find(r=>r.k===q.key).n,w=C.get(q.key);assert(q.coefficient[0]===String(u)&&q.coefficient[1]===String(v)&&q.coefficient[2]===String(2*n)&&q.pairs===n,'coefficient');guard+=v<0n?-v:v;A+=u*w;B+=v*w}assert(A===a&&B===b&&c.roundGuard===String(guard)+'/2000000000000'&&c.rationalSqrt2===String(R)+'/'+String(S),'guard + eliminated equality');
 // evaluate exact rational safe cut for actual moment and sign-valid four chosen targets
 let safeNum=A*S+B*R+guard*D;rows.push({k,l,a:String(a),b:String(b),den:String(2n*D),sign,guard:String(guard),safeNumerator:String(safeNum),safeDen:String(2n*D*S)});
 }
 assert(neg.length===expected.negative,'negative count');for(let [key,sgn,constant] of [['chargeLower',1,2],['chargeUpper',-1,-1]]){let q=compiled[key];assert(q.constant===constant&&q.coeff.length===13,'charge');for(let c of q.coeff){let r=M.rows.find(r=>r.k===c.key);assert(c.n===r.n&&c.m===sgn*r.m,'charge coeff')}}return{D:String(D),sum:String(sum),missing:String(C.get('4,4')),negative:neg,rows};
}
// Invoke direct(originalReps),direct(correctedReps), globalAudit(moment,expected,compilerRows); fetch author inputs per manifest.
