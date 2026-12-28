function basis(M){let pc=x=>{let a=0;for(;x;x&=x-1)a++;return a},m=Array.from({length:16},(_,i)=>i).filter(x=>pc(x)===2),states=[],index=new Map,ener=[-2,0,2,0],key=(em,p)=>em+'/'+p.join('/');for(let r=0;r<=M;r++)for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++){let p=[a,b,r-a-b];for(let u of m)for(let d of m){let em=u|d<<4,occ=[];for(let i=0;i<8;i++)if(em>>i&1)occ.push(i);if((occ.reduce((s,i)=>s+i%4,0)+p[0]+2*p[1]+3*p[2])%4)continue;index.set(key(em,p),states.length);states.push({em,p,r,diag:4*r+occ.reduce((s,i)=>s+ener[i%4],0)-4,occ})}}
let edges=[];for(let [i,s]of states.entries())if(s.r<M)for(let k of s.occ)for(let b=1;b<=3;b++){let j=k-k%4+(k%4-b+4)%4;if(s.em>>j&1)continue;let l=Math.min(k,j),h=Math.max(k,j),sign=pc(s.em&(((1<<h)-1)^((1<<(l+1))-1)))%2?1:-1,p=s.p.slice();p[b-1]++;let t=index.get(key(s.em^(1<<k)^(1<<j),p));if(t===undefined)throw Error('edge');edges.push([i,t,sign,p[b-1]])}
return{states,edges}}
function project(q,basis){
 let {states,edges}=basis(11),F=[1n];for(let i=1;i<=11;i++)F.push(F.at(-1)*BigInt(i));let x=states.map((s,i)=>BigInt(q[i]??0)),w=states.map(s=>F[11]/s.p.reduce((p,n)=>p*F[n],1n));
 let em=[...new Set(states.map(s=>s.em))].sort((a,b)=>a-b),idx=new Map(em.map((e,i)=>[e,i])),N=em.map(()=>0n),H=em.map(()=>em.map(()=>0n));
 for(let [i,s]of states.entries()){let j=idx.get(s.em),v=w[i]*x[i]**2n;N[j]+=v;H[j][j]+=v*BigInt(s.diag);}
 for(let [i,j,sg,n]of edges){let a=idx.get(states[i].em),b=idx.get(states[j].em),t=w[j]*BigInt(sg*n)*x[i]*x[j];if(t!==w[i]*BigInt(sg)*x[i]*x[j])throw Error("metric");H[a][b]+=t;H[b][a]+=t}
 let keep=N.map((v,i)=>v>0n?i:-1).filter(i=>i>=0),S=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 let n=keep.map(i=>N[i]),h=keep.map(i=>keep.map(j=>H[i][j])),labels=keep.map(i=>em[i]);
 function ev(q){let A=0n,B=0n;for(let i=0;i<n.length;i++){A+=n[i]*q[i]**2n;for(let j=0;j<n.length;j++)B+=q[i]*q[j]*h[i][j]}if(A<=0n)throw Error("norm");return {N:A,H:B,E:[fl(B*S,A),ce(B*S,A)]}}
 function psd(t){let a=h.map((r,i)=>r.map((v,j)=>v*S-(i===j?t*n[i]:0n))),old=1n,p=[];for(let i=0;i<n.length;i++){let z=a[i][i];p.push(z);if(z<=0n)return {pass:false,p,index:i};for(let j=i+1;j<n.length;j++)for(let k=i+1;k<n.length;k++){let v=a[j][k]*z-a[j][i]*a[i][k];if(v%old)throw Error("not exact");a[j][k]=v/old}old=z}return {pass:true,p,a}}
 let base=ev(n.map(()=>1n)),gate=-10291993626865n,test=psd(gate),lo=-10291999438226n,hi=base.E[1];if(!psd(lo).pass)throw Error("prior L");while(hi-lo>1n){let m=(lo+hi)/2n;if(psd(m).pass)lo=m;else hi=m}
 // solve near-null triangular system from retained fraction-free upper rows using exact fixed-point; last component 1.
 let fac=psd(lo),Q=10n**50n,v=n.map(()=>0n);v[v.length-1]=Q;for(let i=v.length-2;i>=0;i--)v[i]=-fac.a[i].slice(i+1).reduce((s,a,j)=>s+a*v[i+1+j],0n)/fac.a[i][i];let mx=v.reduce((s,a)=>{let z=a<0n?-a:a;return z>s?z:s},0n),fit=v.map(x=>x*S/mx),ritz=ev(fit);
 // Matched ordinary vs Jacobi in fixed conditional vectors. Physical Gram metric map normalized residual r_i/N_i;
 // each direction has same maximum physical relative coefficient 1e12; optimize scalar via exact 2D Rayleigh.
 let e=base.E[1],res=h.map((r,i)=>r.reduce((a,b)=>a+b,0n)*base.N-base.H*n[i]);
 function direction(jac){let d=res.map((r,i)=>{let den=jac?h[i][i]*base.N-base.H*n[i]:n[i]*base.N;if(den<=0n)throw Error("den");return -r*Q/den}),mx=d.reduce((s,a)=>{let z=a<0n?-a:a;return z>s?z:s},0n);return d.map(a=>a*S/mx)}
 function pair(d){let dp=d.map(x=>Number(x)/1e12),NN=n.map(Number),HH=h.map(r=>r.map(Number)),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i]*NN[i],0),hh=(a,b)=>a.reduce((s,v,i)=>s+v*HH[i].reduce((t,z,j)=>t+z*b[j],0),0),u=n.map(()=>1),A=dot(u,u),B=dot(u,dp),C=dot(dp,dp),f=hh(u,u),g=hh(u,dp),j=hh(dp,dp),a=g*C-j*B,b=f*C-j*A,c=f*B-g*A,disc=b*b-4*a*c;let roots=[(-b+Math.sqrt(disc))/(2*a),(-b-Math.sqrt(disc))/(2*a),0],e=t=>(f+2*g*t+j*t*t)/(A+2*B*t+C*t*t),t=roots.reduce((a,b)=>e(a)<e(b)?a:b);let tick=BigInt(Math.round(t*1e12)),q=d.map(v=>S+v*tick/S);return {d,tick,q,ev:ev(q)}}
 let ordinary=pair(direction(false)),jacobi=pair(direction(true));
 return JSON.parse(JSON.stringify({labels,n,h,states:states.length,edges:edges.length,nnz:x.filter(v=>v!==0n).length,base,gate,test:{pass:test.pass,p:test.p},finite:[lo,hi],floorPivots:fac.p,fit,ritz,ordinary,jacobi},(_,v)=>typeof v==="bigint"?String(v):v))
}
console.log(JSON.stringify(project(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8")),basis),null,2));
