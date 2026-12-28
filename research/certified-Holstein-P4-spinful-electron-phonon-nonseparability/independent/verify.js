function peer(){
 const masks=[3,5,9,6,10,12],pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 const T=masks.map(a=>masks.map(b=>{let diff=a^b;if(pop(diff)!==2)return 0n;let i=Math.log2(a&diff),j=Math.log2(b&diff);if(![1,3].includes(Math.abs(i-j)))return 0n;let lo=Math.min(i,j),hi=Math.max(i,j),between=((1<<hi)-1)^((1<<(lo+1))-1);return pop(a&between)%2?1n:-1n;}));
 // Independent permutation-subset determinant, all leading principal orders in one recurrence.
 const min=Array(6).fill(null),args=Array(6).fill(null),counts={},fails=[];let cells=0,pivots=0;
 for(let t=0;t<65536;t++){
  let k=[t>>12,(t>>8)&15,(t>>4)&15,t&15],s=k.reduce((a,b)=>a+b,0);counts[s]=(counts[s]||0)+1;if(s<28||s>32)continue;
  cells++;let C=16384n+25n*k.reduce((v,j)=>v+BigInt(j)*BigInt(j+1),0n);
  let A=T.map((r,i)=>r.map((v,j)=>3200n*v+(i===j?C-400n*k.reduce((a,b,l)=>a+((masks[i]>>l&1)?BigInt(2*b+1):0n),0n):0n)));
  let D=Array(64).fill(0n);D[0]=1n;
  for(let b=1;b<64;b++){let r=pop(b)-1;for(let j=0;j<6;j++)if(b>>j&1){let sg=pop(b>>(j+1))%2?-1n:1n;D[b]+=sg*A[r][j]*D[b^(1<<j)];}}
  for(let j=0;j<6;j++){let d=D[(2<<j)-1];pivots++;if(d<=0n)fails.push({k,j,d:String(d)});if(min[j]===null||d<min[j]){min[j]=d;args[j]=k;}}
 }
 let choose=(n,k)=>{if(n<k||n<0)return 0;let p=1;for(let i=1;i<=k;i++)p=p*(n-i+1)/i;return p;};
 let analytic=Array.from({length:5},(_,i)=>{let s=i+28;return Array.from({length:5},(_,j)=>(j%2?-1:1)*choose(4,j)*choose(s-16*j+3,3)).reduce((a,b)=>a+b,0)});
 return {masks,T:T.map(r=>r.map(String)),cells,pivots,counts:analytic,observed:Array.from({length:5},(_,i)=>counts[i+28]),fails,min:min.map(String),args, crude:"-12",classLower:"-10.24",gapTick:String(-10240000000000n-(-10291988626865n))};
}
console.log(JSON.stringify(peer(),null,2));
