function audit(F){
 const assert=(x,s)=>{if(!x)throw Error(s)},fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b;
 function rows(row){
 let {W:w,k}=row,N=w*k,rank=[],m=(1<<(N/2))-1,lim=1<<N;while(m<lim){rank.push(m);let c=m&-m,r=m+c;m=(((r^m)>>>2)/c|0)|r}
 let idx=new Int32Array(lim).fill(-1),orbit=0,mults=[],q=row.v.map(x=>{assert(Number.isSafeInteger(x)&&x>0,'positive');return BigInt(x)});
 let actions=[a=>(a%w+1)%w+w*Math.floor(a/w),a=>(w-a%w)%w+w*Math.floor(a/w)];if(!Array.isArray(row.hw))actions.push(a=>a%w+w*(k-1-Math.floor(a/w)));
 function perm(m,f){let t=0;for(let a=0;a<N;a++)if(m&1<<a)t|=1<<f(a);return t}
 // BFS group generators, sorted rank seeds. No use of compressed transition rows.
 for(let m of rank){if(idx[m]>=0)continue;let todo=[m];idx[m]=orbit;for(let i=0;i<todo.length;i++){let a=todo[i];for(let x of [...actions.map(f=>perm(a,f)),lim-1-a]){if(idx[x]===-1){idx[x]=orbit;todo.push(x)}else assert(idx[x]===orbit,'orbit overlap')}}mults.push(todo.length);orbit++}
 assert(orbit===row.orbits&&q.length===orbit&&rank.length===row.dim&&mults.reduce((s,x)=>s+x,0)===rank.length,'census');
 let E=[];for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){let x=a%w,y=Math.floor(a/w),u=b%w,v=Math.floor(b/w);if(y===v&&(u-x===1||u-x===w-1))E.push([a,b,BigInt(Array.isArray(row.hw)?row.hw[y]:row.hw)]);if(x===u&&v-y===1)E.push([a,b,BigInt(Array.isArray(row.vw)?row.vw[y]:row.vw)])}
 assert(E.length===w*(2*k-1),'local graph');
 let lo=null,checks=0;for(let m of rank){let a=q[idx[m]],z=0n;for(let [i,j,w] of E){if((m>>i&1)===(m>>j&1))z+=w*a;else{let t=idx[m^(1<<i)^(1<<j)];assert(t>=0,'rank');z-=w*(a+2n*q[t])}}let floor=fl(z*1000000000n,a);if(lo===null||floor<lo)lo=floor;checks++}
 assert(String(lo)===row.lo,'local exact');return {checks,lo:String(lo),orbits:orbit}
 }
 let out=[];
 for(let kind of ['clip','full','balanced'])for(let w of [4,6]){
 let W=JSON.parse(F[kind+'-'+w+'.json']),{M:L,K:k}=W,D=BigInt(W.den)/4000000000n,placements=[];
 for(let t=kind==='clip'?1-k:0;t<=(kind==='clip'?L-1:L-k);t++){let a=Math.max(t,0),b=Math.min(t+k,L),p=kind==='clip'?W.rows[b-a-1]:W.rows[t];placements.push({a,b,p})}
 const rowCount=Array(L).fill(0),vertical=Array(L-1).fill(0);for(let {a,b} of placements){for(let y=a;y<b;y++)rowCount[y]++;for(let y=a;y<b-1;y++)vertical[y]++}
 let hsum=Array(L).fill(0n),vsum=Array(L-1).fill(0n),seen=new Map(),sum=0n,checks=0;
 for(let {a,b,p} of placements){assert(p.k===b-a,'patch');let v=Array.from({length:b-a-1},(_,i)=>BigInt(Array.isArray(p.vw)?p.vw[i]:p.vw)),h=Array.from({length:b-a},(_,i)=>BigInt(Array.isArray(p.hw)?p.hw[i]:p.hw));
 for(let i=0;i<v.length;i++){assert(v[i]*BigInt(vertical[a+i])===D,'vertical incidence');vsum[a+i]+=v[i]}
 for(let i=0;i<h.length;i++){let y=a+i;hsum[y]+=h[i];if(kind==='balanced'){let degree=y===0||y===L-1?1n:2n;assert(h[i]*degree===(v[i-1]||0n)+(v[i]||0n),'degree balance')}else assert(h[i]*BigInt(rowCount[y])===D,'horizontal incidence')}
 let key=JSON.stringify([p.k,p.hw,p.vw,p.v]);if(!seen.has(key)){let r=rows(p);seen.set(key,r);checks+=r.checks}else assert(seen.get(key).lo===p.lo,'dup');sum+=BigInt(p.lo)
 }
 assert([...hsum,...vsum].every(x=>x===D)&&String(sum)===W.num,'cover');out.push({kind,w,L,k,bonds:w*(2*L-1),patches:placements.length,unique:seen.size,checks,num:String(sum),den:W.den,rowCount,vertical,hsum:hsum.map(String),vsum:vsum.map(String)})
 }
 return out
}