function countLow(L=6,N=13,Cmax=4){
 let masks=Array.from({length:1<<L},(_,i)=>i),pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},p=masks.map(pop),h=masks.map(x=>pop(x&((x<<1|x>>(L-1))&((1<<L)-1)))),count=Array(Cmax+1).fill(0n);for(let a of masks){let dp=new Map([[a+","+p[a]+","+h[a],1n]]);for(let y=1;y<L;y++){let nx=new Map();for(let[k,num]of dp){let [m,n,c]=k.split(",").map(Number);for(let b of masks){let n1=n+p[b],c1=c+h[b]+pop(m&b);if(n1>N||c1>Cmax)continue;let z=[b,n1,c1].join();nx.set(z,(nx.get(z)||0n)+num)}}dp=nx}for(let[k,num]of dp){let[m,n,c]=k.split(",").map(Number);c+=pop(m&a);if(n===N&&c<=Cmax)count[c]+=num}}return count.map(String)}
function enumLow(L=6,N=13,Cmax=2,callback){
 const rows=Array.from({length:1<<L},(_,i)=>i),pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},p=rows.map(pop),h=rows.map(x=>pop(x&((x<<1|x>>(L-1))&63)));
 // recursive row masks; use memo feasibility for remaining rows, include closing vertical.
 for(let first of rows){let memo=new Map();function feasible(y,last,n,c){if(n>N||c>Cmax)return false;if(y===L)return n===N&&c+pop(last&first)<=Cmax;let key=[y,last,n,c].join();if(memo.has(key))return memo.get(key);let yes=rows.some(b=>feasible(y+1,b,n+p[b],c+h[b]+pop(last&b)));memo.set(key,yes);return yes}
 let rr=[first];function walk(y,last,n,c){if(y===L){callback(rr.slice(),c+pop(last&first));return}for(let b of rows){let nn=n+p[b],cc=c+h[b]+pop(last&b);if(feasible(y+1,b,nn,cc)){rr.push(b);walk(y+1,b,nn,cc);rr.pop()}}}if(feasible(1,first,p[first],h[first]))walk(1,first,p[first],h[first])}
}
function rowStats(rows){
 let occ=Array.from({length:36},(_,i)=>rows[i/6|0]>>(i%6)&1),adj=Array.from({length:36},(_,i)=>{let x=i%6,y=i/6|0;return[(x+1)%6+6*y,(x+5)%6+6*y,x+6*((y+1)%6),x+6*((y+5)%6)]}),d=adj.map(a=>a.reduce((s,x)=>s+occ[x],0)),hist=Array(7).fill(0);for(let i=0;i<36;i++)if(occ[i])for(let j of adj[i])if(!occ[j]){let delta=d[j]-1-d[i];hist[delta+3]++}return hist
}