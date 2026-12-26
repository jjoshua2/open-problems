function independent(){
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},choose=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x},out=[];
for(let N of [4,6,8]){const full=(1<<N)-1,masks=Array.from({length:1<<N},(_,i)=>i).filter(x=>pop(x)===N/2);let counts=Array.from({length:N/2+1},()=>new Map()),moves=0;for(let u of masks)for(let v of masks){let D=pop(u&v),def=full^(u^v);counts[D].set(def,(counts[D].get(def)||0)+1);let expected=new Map(),actual=new Map();for(let i=0;i<N;i++){let j=(i+1)%N,bi=1<<i,bj=1<<j;if(((def>>i)^(def>>j))&1)expected.set(def^bi^bj,1);for(let spin=0;spin<2;spin++){let w=spin===0?u:v;if(!(((w>>i)^(w>>j))&1))continue;let a=spin===0?u^bi^bj:u,b=spin===1?v^bi^bj:v;if(pop(a&b)!==D)continue;let f=full^(a^b);actual.set(f,(actual.get(f)||0)+1);moves++}}if(actual.size!==expected.size||[...actual].some(([k,v])=>expected.get(k)!==v))throw Error('fiber edge')}
for(let d=0;d<=N/2;d++){let G=choose(2*d,d)*choose(N-2*d,N/2-d);if(counts[d].size!==choose(N,2*d)||[...counts[d].values()].some(x=>x!==G)||G>2**N)throw Error('fiber rank')}
let jw=0,wrong=0;for(let m=0;m<=N;m+=2)for(let x=0;x<=full;x++)if(pop(x)===m)for(let i=0;i<N;i++){let j=(i+1)%N;if(!(((x>>i)^(x>>j))&1))continue;let src=x>>i&1?i:j,dst=src===i?j:i,sgn=(-1)**(pop(x&((1<<src)-1))+pop((x^(1<<src))&((1<<dst)-1)));let seam=i===N-1?-1:1;if(sgn*seam!==1)throw Error('AP wedge');if(sgn!==1)wrong++;jw++}
out.push({N,sectorLabels:masks.length**2,preservingDirectedMoves:moves,fiberSizes:counts.map((x,d)=>[d,x.size,[...x.values()][0]]),jw,wrongPeriodic:wrong})}
return out}

console.log(JSON.stringify(independent(),null,2));
