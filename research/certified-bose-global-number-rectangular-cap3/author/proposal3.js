function screen(w,h,U,mu,gamma,seeds=null,it=300){
let n=w*h,D=4**n,p=Array.from({length:n},(_,i)=>4**i),occ=Array.from({length:D},(_,m)=>p.map(v=>Math.floor(m/v)%4)),rank=occ.map(a=>a.reduce((s,x)=>s+x,0)),bonds=[];for(let y=0;y<h;y++)for(let x=0;x<w;x++){let i=x+w*y;if(x+1<w)bonds.push([i,i+1]);if(y+1<h)bonds.push([i,i+w]);}
let degree=Array(n).fill(4);for(let [i,j]of bonds){degree[i]--;degree[j]--}
let pair=a=>a.reduce((s,x)=>s+x*(x-1)/2,0),ok=occ.map((a,m)=>pair(a)<=5&&rank[m]>=3&&rank[m]<=12),diag=occ.map((a,m)=>U*pair(a)-mu*rank[m]);let shift=100+gamma*4*n+4*n;let adj=occ.map((a,m)=>{let v=[];if(!ok[m])return v;for(let [i,j]of bonds)for(let [s,t]of [[i,j],[j,i]])if(a[s]>0&&a[t]<3&&ok[m-p[s]+p[t]])v.push([m-p[s]+p[t],Math.sqrt(a[s]*(a[t]+1))]);if(gamma)for(let i=0;i<n;i++){if(a[i]>0&&ok[m-p[i]])v.push([m-p[i],gamma*degree[i]*Math.sqrt(a[i])]);if(a[i]<3&&ok[m+p[i]])v.push([m+p[i],gamma*degree[i]*Math.sqrt(a[i]+1)])}return v})
let q=seeds?Float64Array.from(seeds):Float64Array.from(occ,(a,m)=>ok[m]?Math.exp(-.8*a.filter(x=>x!==1).length):0);let tmp=new Float64Array(D);
for(let t=0;t<it;t++){let norm=0;for(let m=0;m<D;m++){if(!ok[m]){tmp[m]=0;continue}let z=(shift-diag[m])*q[m];for(let [j,v]of adj[m])z+=v*q[j];tmp[m]=z;norm+=z*z}norm=Math.sqrt(norm);for(let m=0;m<D;m++)tmp[m]/=norm;[q,tmp]=[tmp,q]}
return {w,h,n,D,p,occ,rank,bonds,degree,q:Array.from(q),ok};
}
function evaluate(s,L,U){
let {w,h,n,D,p,occ,rank,bonds,q}=s,M=L*L/n,K=L*L;let ok=s.ok;let N=Array(3*n+1).fill(0),H=N.slice(),B=Array.from({length:n},()=>N.slice());
// tilt to mean n, keep exact invariant numerically 
let lo=-20,hi=20;for(let t=0;t<70;t++){let x=(lo+hi)/2,a=0,b=0;for(let m=0;m<D;m++){let v=q[m]**2*Math.exp((rank[m]-n)*x);a+=v;b+=v*rank[m]}if(b/a<n)lo=x;else hi=x}
let x=(lo+hi)/2;q=q.map((v,m)=>v*Math.exp((rank[m]-n)*x/2));let z=Math.sqrt(q.reduce((s,x)=>s+x*x,0));q=q.map(v=>v/z);
for(let m=0;m<D;m++){if(!ok[m])continue;let a=occ[m],r=rank[m];N[r]+=q[m]**2;H[r]+=U*a.reduce((s,x)=>s+x*(x-1)/2,0)*q[m]**2;for(let [i,j]of bonds)for(let [f,t]of [[i,j],[j,i]])if(a[f]>0&&a[t]<3&&ok[m-p[f]+p[t]])H[r]-=q[m]*q[m-p[f]+p[t]]*Math.sqrt(a[f]*(a[t]+1));for(let i=0;i<n;i++)if(a[i]<3&&ok[m+p[i]])B[i][r]+=q[m]*q[m+p[i]]*Math.sqrt(a[i]+1)}
function conv(a,b){let c=Array(Math.min(K+1,a.length+b.length-1)).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<c.length;j++)c[i+j]+=a[i]*b[j];return c}
let pow=[ [1] ];for(let m=1;m<=M;m++)pow.push(conv(pow[m-1],N));let norm=pow[M][K],energy=M*conv(pow[M-1],H)[K];
for(let y=0;y<h;y++){let a=y*w,b=a+w-1;energy-=2*M*conv(pow[M-2],conv(B[a],B[b]))[K-1]}
for(let x=0;x<w;x++){let a=x,b=x+w*(h-1);energy-=2*M*conv(pow[M-2],conv(B[a],B[b]))[K-1]}
return {energy:energy/norm/K,q};
}