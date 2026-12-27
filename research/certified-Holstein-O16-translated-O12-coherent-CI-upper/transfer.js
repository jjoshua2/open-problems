
function transferSetup(L,old,q2,shift,exact=false){
 const masks=[];for(let i=0;i<4096;i++){let n=0;for(let k=i;k;k&=k-1)n++;if(n===2)masks.push(i)}
 const N=4356,map=new Map(masks.map((v,i)=>[v,i])),el=[],occ=[],near=[],idx=new Map(),pairs=[];for(let i=0;i<12;i++)for(let j=i;j<12;j++)pairs.push([i,j]);for(let a of masks)for(let b of masks){let i=el.length,u=a<<shift,d=b<<shift,key=u+2**L*d;el.push([u,d]);idx.set(key,i);occ.push(Array.from({length:L},(_,j)=>(u>>j&1)+(d>>j&1)));let row=[];for(let [spin,m]of [a,b].entries())for(let j=0;j<11;j++)if((m>>j&1)!==(m>>(j+1)&1)){let k=m^(3<<j);row.push(spin?map.get(a)*66+map.get(k):map.get(k)*66+map.get(b))}near.push(row)}
 let A=[[537,169,49,13],[850,90,20,0]].map(p=>occ.map(n=>n.map((v,j)=>{if(j<shift||j>=shift+12)return 0;let z=p[0]*v;for(let r=1;r<=3;r++)z+=p[r]*((n[j-r]||0)+(n[j+r]||0));return z}))),ca=[518650,178622],cb=[62895,45681],cc=-607355;
 const comp=occ.map((n,x)=>{let out=[];for(let t=0;t<2;t++){let a=A[t][x],q=BigInt(old[t][x]),d=a.reduce((z,v,j)=>z+v*v-2000*v*n[j],0),v0=q*(1000000n*BigInt(ca[t])+BigInt(cb[t])*BigInt(d)),v1=a.map((v,j)=>1000n*BigInt(cb[t])*q*BigInt(v-1000*n[j])),H=null;
 if(t===0){v0+=1000000n*BigInt(cc)*BigInt(q2[x*91]);for(let j=0;j<12;j++)v1[j+shift]+=1000000n*BigInt(cc)*BigInt(q2[x*91+1+j]);H=Array.from({length:L},()=>Array(L).fill(0n));for(let k=0;k<pairs.length;k++){let [i,j]=pairs[k],v=1000000n*BigInt(cc)*BigInt(q2[x*91+13+k]);if(i===j)H[i+shift][j+shift]=2n*v;else H[i+shift][j+shift]=H[j+shift][i+shift]=v}}
 out.push({a,v0,v1,H,degree:t===0?2:1});for(let y of near[x])out.push({a:A[t][y],v0:-1000000n*BigInt(cb[t])*BigInt(old[t][y]),v1:null,H:null,degree:0})}
 if(!exact)for(let p of out){p.a=p.a.map(x=>x/1000);p.v0=Number(p.v0)/1e22;if(p.v1)p.v1=p.v1.map(x=>Number(x)/1e22);if(p.H)p.H=p.H.map(r=>r.map(x=>Number(x)/1e22))}
 return out});
 return{L,shift,N,el,occ,near,idx,comp}
}
function numericCross(A,B){
 let L=A.L,dim=2**L,dx=new Float64Array(L),p1=new Float64Array(L),q1=new Float64Array(L);let norm=0,ham=0,nPairs=0,hPairs=0;
 function inner(p,q,n){let e=0,ab=0;for(let i=0;i<L;i++){dx[i]=q.a[i]-p.a[i];e+=dx[i]**2;if(n)ab+=p.a[i]*q.a[i]-n[i]*(p.a[i]+q.a[i])}let w=Math.exp(-e/2);if(!p.degree&&!q.degree){let v=p.v0*q.v0*w;return [v,n?ab*v:0]}
 let P=p.v0,Q=q.v0,gg=0,hh=0;for(let i=0;i<L;i++){let a=p.v1?p.v1[i]:0,b=q.v1?q.v1[i]:0;P+=a*dx[i];Q-=b*dx[i];if(p.H){let h=0;for(let j=0;j<L;j++)h+=p.H[i][j]*dx[j];P+=.5*dx[i]*h;a+=h}if(q.H){let h=0;for(let j=0;j<L;j++)h+=q.H[i][j]*dx[j];Q+=.5*dx[i]*h;b-=h}p1[i]=a;q1[i]=b;gg+=a*b}
 if(p.H&&q.H)for(let i=0;i<L;i++)for(let j=0;j<L;j++)hh+=p.H[i][j]*q.H[i][j];
 let O=P*Q+gg+.5*hh,H=0;if(n){H=ab*O+gg+hh;for(let i=0;i<L;i++){let pa=p1[i]*Q,qa=P*q1[i];if(p.H)for(let j=0;j<L;j++)pa+=p.H[i][j]*q1[j];if(q.H)for(let j=0;j<L;j++)qa+=q.H[i][j]*p1[j];H+=(q.a[i]-n[i])*pa+(p.a[i]-n[i])*qa}}return[O*w,H*w]}
 for(let i=0;i<A.N;i++){let [u,d]=A.el[i],j=B.idx.get(u+dim*d);if(j!==undefined)for(let p of A.comp[i])for(let q of B.comp[j]){let [v,h]=inner(p,q,A.occ[i]);norm+=v;ham+=h;nPairs++}
 for(let [s,m]of [u,d].entries())for(let k=0;k<L-1;k++)if((m>>k&1)!==(m>>(k+1)&1)){let t=m^(3<<k),j=B.idx.get(s?u+dim*t:t+dim*d);if(j!==undefined)for(let p of A.comp[i])for(let q of B.comp[j]){ham-=inner(p,q,null)[0];hPairs++}}
 }
 return{norm,ham,nPairs,hPairs}
}
