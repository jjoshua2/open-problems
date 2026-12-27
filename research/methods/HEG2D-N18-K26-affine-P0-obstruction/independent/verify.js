function audit(){
const S=10n**18n,P=10n**38n,ceil=(a,b)=>a<0n?-((-a)/b):(a+b-1n)/b,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b;
function atan(n){let lo=0n,hi=0n;for(let i=0;i<80;i++){let d=BigInt(2*i+1)*n**BigInt(2*i+1);if(i%2){lo-=ceil(P,d);hi-=fl(P,d)}else{lo+=fl(P,d);hi+=ceil(P,d)}}hi+=ceil(P,161n*n**161n);return[lo,hi];}
let x=atan(5n),y=atan(239n),pi=[16n*x[0]-4n*y[1],16n*x[1]-4n*y[0]];
function sqrt(n){let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let c=(a+b)/2n;if(c*c<=n)a=c;else b=c;}return a}
let L=[sqrt(18n*pi[0]*P),sqrt(18n*pi[1]*P)+1n],k=[fl(100n*pi[0]*S,9n*P),ceil(100n*pi[1]*S,9n*P)],v=[fl(10n*P*S,L[1]),ceil(10n*P*S,L[0])],self=[fl(-9n*3900264921n*v[1],1000000000n),ceil(-9n*3900264919n*v[0],1000000000n)];
const norm=p=>p[0]*p[0]+p[1]*p[1],key=(p,s)=>[s,...p].join(','),dist=(p,q)=>(p[0]-q[0])**2+(p[1]-q[1])**2,occ=[];for(let s=0;s<2;s++)for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)occ.push({p:[a,b],s,key:key([a,b],s)});const set=new Set(occ.map(x=>x.key)),K=occ.reduce((s,x)=>s+norm(x.p),0);
let census=new Map;for(let i=0;i<occ.length;i++){let a=occ[i];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++){let b=[x,y];if(set.has(key(b,a.s)))continue;let n=K+norm(b)-norm(a.p);if(n<=26){let m=[x-a.p[0],y-a.p[1]].join(','),c=census.get(m)||0;census.set(m,c+1);}}}let shapes={};for(let [m,n]of census){let k=m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');let z=shapes[k]||[0,n];if(z[1]!==n)throw Error("shape");z[0]++;shapes[k]=z;}
if(K!==24||census.has('0,0')||census.size!==12)throw Error("shell");
let cache=new Map;function amp(d){if(!cache.has(d)){if(d<=0)throw Error("transfer");let l=sqrt(BigInt(d)*P*P);cache.set(d,[fl(v[0]*P,l+1n),ceil(v[1]*P,l)]);}return cache.get(d);}
let diag=[BigInt(K)*k[0]+self[0],BigInt(K)*k[1]+self[1]];for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++)if(occ[i].s===occ[j].s){let A=amp(dist(occ[i].p,occ[j].p));diag[0]-=A[1];diag[1]-=A[0];}
const a=[fl(k[0]*19n,20n),ceil(k[1]*19n,20n)],b=-132364080n*S/1000000n;
function children(R){let count=0,zero=0,min=Infinity,hist={},sum=[0n,0n],sumU=[0n,0n],seen=new Set,ts=[72149n*S/100n,72198n*S/100n];
for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++){let p=occ[i],q=occ[j];for(let tx=-R-1;tx<=R+1;tx++)for(let ty=-R-1;ty<=R+1;ty++){let u=[p.p[0]+tx,p.p[1]+ty],w=[q.p[0]-tx,q.p[1]-ty];if(u.some(x=>Math.abs(x)>R)||w.some(x=>Math.abs(x)>R))continue;let uk=key(u,p.s),wk=key(w,q.s);if(set.has(uk)||set.has(wk))continue; // same species exchange orientation canonical
if(p.s===q.s&&(u[0]>w[0]||u[0]===w[0]&&u[1]>=w[1]))continue;
let d1=dist(u,p.p),d2=dist(u,q.p);if(p.s===q.s&&d1===d2){zero++;continue;}
let v1=amp(d1),v2=p.s===q.s?amp(d2):[0n,0n],Amin, Amax;if(p.s===q.s){let t=v1[0]-v2[1],z=v2[0]-v1[1];Amin=t>z?t:z;if(Amin<0n)Amin=0n;Amax=v1[1]-v2[0]>v2[1]-v1[0]?v1[1]-v2[0]:v2[1]-v1[0]}else{Amin=v1[0];Amax=v1[1];}
let kk=K+norm(u)+norm(w)-norm(p.p)-norm(q.p);if(kk<28)throw Error("double shell");min=Math.min(min,kk);hist[kk]=(hist[kk]||0)+1;
// label both holes and both output spin/momenta; uniqueness from exact excitation replacement
let id=i+":"+j+":"+uk+":"+wk;if(seen.has(id))throw Error("duplicate");seen.add(id);count++;
for(let t=0;t<ts.length;t++){let dl=a[0]*BigInt(kk)+b-ts[t],du=a[1]*BigInt(kk)+b-ts[t];if(dl<=0n||du<=0n)throw Error("Q weighted positivity");sum[t]+=fl(Amin*Amin,du);sumU[t]+=ceil(Amax*Amax,dl);}
}}
if(seen.size!==count)throw Error("count");return{R,count,zero,min,hist,rows:ts.map((t,i)=>({target:String(t),lowerGram:String(sum[i]),upperGramFinite:String(sumU[i]),optimisticMargin:String(diag[1]-t-sum[i]),optimisticUpper12:String(ceil((diag[1]-t-sum[i])*10n**12n,S))}))};}
return {scale:String(S),pi:pi.map(String),L0:L.map(String),kin:k.map(String),v:v.map(String),self:self.map(String),diag:diag.map(String),a:a.map(String),b:String(b),census:{states:1+[...census.values()].reduce((a,b)=>a+b,0),sectors:1+census.size,p0:1,shapes},rows:[10,20,30].map(children)};
}
let r=audit(),S=BigInt(r.scale),a=BigInt(r.a[0]),b=BigInt(r.b),v=BigInt(r.v[1]),diag=BigInt(r.diag[0]),ce=(a,b)=>(a+b-1n)/b;let tails=r.rows[0].rows.map(x=>{let t=BigInt(x.target),tail=0n;for(let m=10n;m<=128n;m++){let d=a*(24n+2n*m*m-6n*m)+b-t;if(d<=0n)throw Error("den");tail+=ce(153n*v*v*8n*m,m*m*d);}if(a*(24n+129n**2n-6n*129n)+b-t<0n)throw Error("tail");tail+=ce(153n*v*v*8n,a*2n*128n**2n);return {target:x.target,tail:String(tail),conservativeMargin:String(diag-t-BigInt(x.upperGramFinite)-tail)}});console.log(JSON.stringify({result:r,tails},null,2));
