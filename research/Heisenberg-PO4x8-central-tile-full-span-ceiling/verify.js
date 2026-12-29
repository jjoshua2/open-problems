function solve(input){
const G=input.G.flat().map(r=>r.map(BigInt)),K=input.K.flat().map(r=>r.map(BigInt)),n=35,S=1000000000000n;
const bare=A=>{A=A.map(r=>r.slice());let p=1n, piv=[];for(let i=0;i<n;i++){let d=A[i][i];piv.push(d.toString());if(d<=0n)return {pass:false,piv};for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){const x=d*A[j][k]-A[j][i]*A[i][k];if(x%p)throw Error("nonexact");A[j][k]=A[k][j]=x/p;}p=d;}return {pass:true,piv}};
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(G[i][j]!==G[j][i]||K[i][j]!==K[j][i])throw Error("symmetry");
const gram=bare(G);if(!gram.pass)throw Error("G not SPD");
const sc=G.map((r,i)=>Math.sqrt(Number(r[i]))),g=G.map((r,i)=>r.map((v,j)=>Number(v)/sc[i]/sc[j])),h=K.map((r,i)=>r.map((v,j)=>Number(v)/sc[i]/sc[j]/4));
const L=g.map(r=>r.map(()=>0));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=g[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];L[i][j]=i===j?Math.sqrt(v):v/L[j][j];}
const Li=L.map(r=>r.map(()=>0));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=i===j?1:0;for(let k=j;k<i;k++)v-=L[i][k]*Li[k][j];Li[i][j]=v/L[i][i];}
const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0))),tr=a=>a[0].map((_,i)=>a.map(r=>r[i]));
const A=mul(mul(Li,h),tr(Li)), V=A.map((r,i)=>r.map((_,j)=>+(i===j)));let sweep=0,max=0;
for(;sweep<200;sweep++){max=0;for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){let b=A[p][q];max=Math.max(max,Math.abs(b));if(Math.abs(b)<1e-14)continue;const theta=(A[q][q]-A[p][p])/(2*b),t=Math.sign(theta||1)/(Math.abs(theta)+Math.hypot(theta,1)),c=1/Math.hypot(t,1),s=t*c,ap=A[p][p],aq=A[q][q];A[p][p]=ap-t*b;A[q][q]=aq+t*b;A[p][q]=A[q][p]=0;for(let i=0;i<n;i++){if(i!==p&&i!==q){let x=A[i][p],y=A[i][q];A[i][p]=A[p][i]=c*x-s*y;A[i][q]=A[q][i]=s*x+c*y;}let x=V[i][p],y=V[i][q];V[i][p]=c*x-s*y;V[i][q]=s*x+c*y;}}if(max<1e-14)break;}
let j=0;for(let i=1;i<n;i++)if(A[i][i]<A[j][j])j=i;
const x=tr(Li).map((r,i)=>r.reduce((s,v,k)=>s+v*V[k][j],0)/sc[i]), mx=Math.max(...x.map(Math.abs)),q=x.map(v=>BigInt(Math.sign(v)*Math.floor(Math.abs(v/mx)*1e12+.5)));
const f=M=>M.reduce((s,r,i)=>s+r.reduce((t,v,j)=>t+q[i]*v*q[j],0n),0n),N=f(G),E=f(K),D=4n*N,floor=(a,b)=>a/b-(a%b<0n?1n:0n),lo=floor(S*E,D),up=-floor(-S*E,D);
const at=t=>({tick:t.toString(),...bare(K.map((r,i)=>r.map((v,j)=>v*S-4n*t*G[i][j])))});
const tries=[];for(let i=1n;i<=12n;i++){const z=at(lo-i);tries.push(z);if(z.pass)break;}if(!tries.at(-1).pass)tries.push(at(lo-1000n));
return {gram,proposal:{sweep,max,approx:A[j][j],cholDiag:L.map((r,i)=>r[i]),q:q.map(String)},N:String(N),K:String(E),upper:String(up),floor:String(lo),tries,material:at(-20965214260445n),matched:at(-20949394964685n),stretch:at(-21194154000000n)};
}
if(typeof require!=="undefined"){const fs=require("fs");console.log(JSON.stringify(solve(JSON.parse(fs.readFileSync(process.argv[2],"utf8"))),null,2));}
