function moments(s,A,old){
const n=s.n,AS=1000000n,F=10n**40n,aq=BigInt(old.q[0]),bq=BigInt(old.q[1]),Q0=old.Q,mu=Number(BigInt(old.E[0])+BigInt(old.E[1]))/2e12,ev=Number(BigInt(old.base[0])+BigInt(old.base[1]))/2e12,b=Number(bq)/Number(aq)*1e6;
let q=Q0.map(r=>r.map(x=>x/1e6)),R=q.map(r=>r.map(x=>b*(ev+1-mu)*x)),R4=Array(n).fill(0);
for(let j=0;j<n-1;j++){let d=A.map(r=>(r[j+1]-r[j])/1e6),c=-4*Number(s.P[j][j+1])/Number(s.det)*Math.exp(-d.reduce((a,x)=>a+x*x,0)/2),v=q.map(r=>r.reduce((a,x,i)=>a+x*d[i],0)),p=d.reduce((a,x,i)=>a+x*v[i],0);for(let i=0;i<n;i++){R4[i]+=c*(d[i]**4+b*(p*d[i]**4-8*d[i]**3*v[i]+12*d[i]**2*q[i][i]));for(let k=0;k<n;k++)R[i][k]+=c*(.5*d[i]*d[k]+b*(-v[i]*d[k]-d[i]*v[k]+.5*p*d[i]*d[k]))}}
let max=Math.max(...R.flat().map(Math.abs)),Q=R.map((r,i)=>r.map((x,j)=>Math.round((x+R[j][i])/(2*max)*1e6))),D=Q.map((r,i)=>r.map((x,j)=>i===j?x:0)),md=Math.max(...D.flat().map(Math.abs));D=D.map(r=>r.map(x=>Math.round(x/md*1e6)));let m4=Math.max(...R4.map(Math.abs)),V=R4.map(x=>Math.round(x/m4*1e6));if(!max||!md||!m4)throw Error("zero candidate");
let P=[{deg:0},{deg:2,Q:Q0.map(r=>r.map(BigInt))},{deg:2,Q:Q.map(r=>r.map(BigInt))},{deg:2,Q:D.map(r=>r.map(BigInt))},{deg:4,V:V.map(BigInt)}],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sc=(a,n,d=1n)=>n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)];
function gram(x,y){if(x.deg!==y.deg)return 0n;if(x.deg===0)return 1n;if(x.deg===2)return 2n*x.Q.reduce((s,r,i)=>s+dot(r,y.Q[i]),0n);return 24n*dot(x.V,y.V)}
let G=P.map(x=>P.map(y=>gram(x,y))),stat=old.stat.map(BigInt),H=P.map((x,i)=>P.map((y,j)=>sc(add(stat,[BigInt(x.deg)*F/2n,BigInt(x.deg)*F/2n]),G[i][j]))),rows=[];
for(let j=0;j<n-1;j++){let d=A.map(r=>BigInt(r[j+1]-r[j])),delta=d.map(x=>x*x),d2=dot(d,d),z=P.map(x=>x.deg===2?{v:x.Q.map(r=>dot(r,d))}:x.deg===4?{p4:dot(x.V,d.map(x=>x**4n))}:{});for(let i=1;i<4;i++)z[i].p=dot(d,z[i].v);
function W(i,k){if(i>k)return W(k,i);let x=P[i],y=P[k],a=z[i],b=z[k];if(x.deg===0){if(y.deg===0)return[1n,1n];if(y.deg===2)return[b.p,AS**2n];return[b.p4,AS**4n]}
if(y.deg===2)return[G[i][k]*AS**4n-4n*dot(a.v,b.v)*AS**2n+a.p*b.p,AS**4n];
if(x.deg===2){let v=y.V.reduce((s,r,h)=>s+r*(a.p*d[h]**4n-8n*d[h]**3n*a.v[h]*AS**2n+12n*d[h]**2n*x.Q[h][h]*AS**4n),0n);return[v,AS**6n]}
let v=a.p4*b.p4+x.V.reduce((s,r,h)=>s+r*y.V[h]*(-16n*d[h]**6n*AS**2n+72n*d[h]**4n*AS**4n-96n*d[h]**2n*AS**6n+24n*AS**8n),0n);return[v,AS**8n]}
let e=old.rows[j].exp.map(BigInt),coef=BigInt(old.rows[j].coef);if(String(d2)!==old.rows[j].d2||coef!==-4n*s.P[j][j+1])throw Error("prior bond");for(let i=0;i<5;i++)for(let k=i;k<5;k++){let [w,den]=W(i,k),h=sc(e,coef*w,s.det*den);H[i][k]=add(H[i][k],h);H[k][i]=H[i][k];rows.push({j,i,k,w:String(w),den:String(den),h:h.map(String)})}}
if(H[0][0].join(",")!==old.H[0].join(",")||H[0][1].join(",")!==old.H[1].join(",")||H[1][1].join(",")!==old.H[2].join(","))throw Error("prior H");
let M=[[aq,bq,0n,0n,0n],[0n,0n,1n,0n,0n],[0n,0n,0n,1n,0n],[0n,0n,0n,0n,1n]],GG=M.map(a=>M.map(b=>a.reduce((s,x,i)=>s+x*b.reduce((t,y,j)=>t+y*G[i][j],0n),0n))),HH=M.map(a=>M.map(b=>a.reduce((s,x,i)=>b.reduce((t,y,j)=>add(t,sc(H[i][j],x*y)),s),[0n,0n])));
if(String(GG[0][0])!==old.norm||HH[0][0].join(",")!==old.num.join(","))throw Error("prior exact base");
return{Q,D,V,mx:[max,md,m4],G:GG.map(r=>r.map(String)),H:HH.map(r=>r.map(v=>v.map(String))),primitiveG:G.map(r=>r.map(String)),primitiveH:H.map(r=>r.map(v=>v.map(String))),F:String(F),rows};
}