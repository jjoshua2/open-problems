function countAlt(B){
if(!Number.isInteger(B)||B<1||B>14)throw Error("B");let delta=[1,-1,41,-41],root=20+41*20,occ=new Uint8Array(41*41*4),blocked=new Uint8Array(41*41),p=new Int16Array(B+1),d=new Uint8Array(B),hist=Array.from({length:B+1},()=>new Map),counts=new Uint32Array(B+1),pruned=new Uint32Array(B+1);p[0]=root;
function walk(n,x,w){counts[n]++;let h=hist[n];h.set(w,(h.get(w)||0)+1);if(n===B)return;
for(let k=0;k<4;k++){let y=x+delta[k];if(blocked[y]){pruned[n+1]++;continue}let first=n;for(let i=0;i<n;i++)if(p[i]===x&&d[i]>k){first=i;break}
let forbidden=false;if(first<n){for(let i=first;i<=n;i++)if(p[i]===y){forbidden=true;break}}if(forbidden){pruned[n+1]++;continue}
if(first<n)for(let i=first;i<=n;i++)blocked[p[i]]++;
let a=x*4+k;d[n]=k;p[n+1]=y;let c=++occ[a];walk(n+1,y,w*c);occ[a]--;if(first<n)for(let i=first;i<=n;i++)blocked[p[i]]--;}}
walk(0,root,1);let f=1n;return hist.map((h,b)=>{if(b)f*=BigInt(b);let n=0n;for(let [k,v]of h){if(!Number.isSafeInteger(k)||!Number.isSafeInteger(v)||f%BigInt(k))throw Error("weight/count");n+=f/BigInt(k)*BigInt(v)}return {b,n:String(n),den:String(f),count:counts[b],pruned:pruned[b],hist:[...h].sort((a,b)=>a[0]-b[0])}})}
