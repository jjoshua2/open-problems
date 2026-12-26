function spinPatch(frozen=null){
 const W=3,L=4,N=12,edges=[];for(let x=0;x<L;x++)for(let y=0;y<W;y++){let i=3*x+y;if(x<L-1)edges.push([i,i+3,4]);if(y<W-1)edges.push([i,i+1,3]);}
 function pc(x){let n=0;while(x){x&=x-1;n++}return n}
 function canon(h){let vals=[];for(let s=0;s<4;s++){let t=0;for(let i=0;i<N;i++)if(h>>i&1){let x=Math.floor(i/3),y=i%3;if(s&1)x=3-x;if(s&2)y=2-y;t|=1<<(x*3+y)}vals.push(t)}return Math.min(...vals)}
 let masks=[],weights={},rows=[],rep=new Set,all=[];for(let h=0;h<(1<<N);h++)if(pc(h)<=2){let k=canon(h);all.push([h,k]);if(rep.has(k))continue;rep.add(k);let sites=Array.from({length:N},(_,i)=>i).filter(i=>!(k>>i&1)),n=sites.length,m=Math.floor(n/2),loc=new Map(sites.map((i,j)=>[i,j])),ed=edges.filter(e=>e.slice(0,2).every(i=>loc.has(i))).map(([i,j,w])=>[loc.get(i),loc.get(j),w]);let st=[],idx=new Int32Array(1<<n).fill(-1);for(let x=0;x<(1<<n);x++)if(pc(x)===m){idx[x]=st.length;st.push(x)}
 let adj=[],deg=[];for(let s of st){let a=[],d=0;for(let [i,j,w]of ed)if(((s>>i)^(s>>j))&1){d+=w;a.push([idx[s^(1<<i)^(1<<j)],w])}adj.push(a);deg.push(d)}
 let v;if(frozen){if(!Array.isArray(frozen[k])||frozen[k].length!==st.length)throw Error('shape');v=frozen[k].map(BigInt);if(v.some(z=>z<=0n))throw Error('positive')}else{let q=new Float64Array(st.length).fill(1),z=q.slice();for(let it=0;it<300;it++){let mx=0;for(let i=0;i<q.length;i++){let s=(40+deg[i])*q[i];for(let[j,w]of adj[i])s+=w*q[j];z[i]=s;mx=Math.max(mx,s)}for(let i=0;i<q.length;i++)z[i]/=mx;[q,z]=[z,q]}v=Array.from(q,x=>BigInt(Math.max(1,Math.round(x*1e12))));}
 let p=0n,r=1n;for(let i=0;i<v.length;i++){let s=BigInt(deg[i])*v[i]+adj[i].reduce((a,[j,w])=>a+BigInt(w)*v[j],0n);if(s*r>p*v[i]){p=s;r=v[i]}}let c=(p*1000000000n+r-1n)/r;for(let i=0;i<v.length;i++){let s=BigInt(deg[i])*v[i]+adj[i].reduce((a,[j,w])=>a+BigInt(w)*v[j],0n);if(s*1000000000n>c*v[i])throw Error('row')}
 rows.push({mask:k,h:pc(k),n:st.length,cap:String(c),edges:ed.length});weights[k]=v.map(String);
 }
 return{rows,all,weights,edges};
}
module.exports=spinPatch;
