
function exactCross(A,B){
 let L=A.L,dim=2**L,D=1000n,D2=D*D,D4=D2*D2,D6=D4*D2,dx=Array(L).fill(0n),p1=Array(L).fill(0n),q1=Array(L).fill(0n),gN=new Map,gH=new Map,nPairs=0,hPairs=0;
 const add=(g,e,v)=>{g.set(e,(g.get(e)||0n)+v)};
 function inner(p,q,n){let e=0,ab=0;for(let i=0;i<L;i++){let d=q.a[i]-p.a[i];e+=d*d;dx[i]=BigInt(d);if(n)ab+=p.a[i]*q.a[i]-1000*n[i]*(p.a[i]+q.a[i])}
 if(!p.degree&&!q.degree){let v=D4*p.v0*q.v0;return[e,v,n?BigInt(ab)*v:0n]}
 let P=D2*p.v0,Q=D2*q.v0,gg=0n,hh=0n;for(let i=0;i<L;i++){let a=p.v1?p.v1[i]:0n,b=q.v1?q.v1[i]:0n;P+=D*a*dx[i];Q-=D*b*dx[i];a*=D;b*=D;if(p.H){let h=0n;for(let j=0;j<L;j++)if(dx[j]&&p.H[i][j])h+=p.H[i][j]*dx[j];P+=dx[i]*h/2n; // diagonal products even? per-row offdiag may odd; accumulated halves below
 a+=h}if(q.H){let h=0n;for(let j=0;j<L;j++)if(dx[j]&&q.H[i][j])h+=q.H[i][j]*dx[j];Q+=dx[i]*h/2n;b-=h}p1[i]=a;q1[i]=b;gg+=a*b}
 // Correct rowwise division issue: odd cross terms pair, each missing .5 from positive/negative odd. Rebuild polynomial evaluation on rank2 by direct i<=j.
 if(p.H){P=D2*p.v0;for(let i=0;i<L;i++){P+=D*p.v1[i]*dx[i];if(dx[i]){P+=p.H[i][i]/2n*dx[i]*dx[i];for(let j=i+1;j<L;j++)if(dx[j]&&p.H[i][j])P+=p.H[i][j]*dx[i]*dx[j]}}}
 if(q.H){Q=D2*q.v0;for(let i=0;i<L;i++){Q-=D*q.v1[i]*dx[i];if(dx[i]){Q+=q.H[i][i]/2n*dx[i]*dx[i];for(let j=i+1;j<L;j++)if(dx[j]&&q.H[i][j])Q+=q.H[i][j]*dx[i]*dx[j]}}}
 if(p.H&&q.H)for(let i=0;i<L;i++)for(let j=0;j<L;j++)if(p.H[i][j]&&q.H[i][j])hh+=p.H[i][j]*q.H[i][j];
 if(hh%2n)throw Error("Hess parity");let O=P*Q+D2*gg+D4*(hh/2n),H=0n;
 if(n){H=BigInt(ab)*O+D4*gg+D6*hh;for(let i=0;i<L;i++){let pa=p1[i]*Q,qa=P*q1[i];if(p.H)for(let j=0;j<L;j++)if(p.H[i][j]&&q1[j])pa+=D2*p.H[i][j]*q1[j];if(q.H)for(let j=0;j<L;j++)if(q.H[i][j]&&p1[j])qa+=D2*q.H[i][j]*p1[j];H+=D2*(BigInt(q.a[i]-1000*n[i])*pa+BigInt(p.a[i]-1000*n[i])*qa)}}
 return[e,O,H]}
 for(let i=0;i<A.N;i++){let [u,d]=A.el[i],j=B.idx.get(u+dim*d);if(j!==undefined)for(let p of A.comp[i])for(let q of B.comp[j]){let [e,v,h]=inner(p,q,A.occ[i]);add(gN,e,v);add(gH,e,h);nPairs++}
 for(let [s,m]of [u,d].entries())for(let k=0;k<L-1;k++)if((m>>k&1)!==(m>>(k+1)&1)){let t=m^(3<<k),j=B.idx.get(s?u+dim*t:t+dim*d);if(j!==undefined)for(let p of A.comp[i])for(let q of B.comp[j]){let [e,v]=inner(p,q,null);add(gH,e,-D2*v);hPairs++}}
 if(i%1000===999&&typeof notify==="function")notify({shift:B.shift,i:i+1,nPairs,hPairs})}
 let groups=[gN,gH].map(g=>[...g.entries()].sort((a,b)=>a[0]-b[0]).map(([e,v])=>[String(e),String(v)]));
 return{shift:B.shift,groups,nPairs,hPairs}
}
