function moments(q){
let G=1414213562370n,T=10n**12n,C=G*G,B=6n*T*T,M=18,F=[1n];for(let i=1;i<=20;i++)F.push(F[i-1]*BigInt(i));let P=Array.from({length:21},(_,r)=>C**BigInt(r)*B**BigInt(20-r)),st=[],key=a=>a.reduce((s,x,i)=>s+x*2**(5*i),0),rec=(r,a=[])=>{if(a.length===5){st.push(a);return}for(let i=0;i<=r;i++)rec(r-i,[...a,i])};rec(18);if(q.length!==st.length)throw Error("q");
let map=new Map(st.map((a,i)=>[key(a),BigInt(q[i])]));st=[];rec(20);let mixed=0n,norm=0n,acc=Array.from({length:5},()=>[0n,0n]),count=Array(5).fill(0),scales=[1n,1n,B,C*B,1n],J=[-2,-1,1,2,1,-1],W=[1,32,1024,32768,1048576];
for(let a of st){let r=a.reduce((s,v)=>s+v,0),z=key(a),u=map.get(z)||0n,w=P[r]*F[20]/a.reduce((s,v)=>s*F[v],1n),k=J[a.reduce((s,v,i)=>s+(i+1)*v,0)%6],N=BigInt(r)*u,K=BigInt(k)*u;
let V=0n;for(let i=0;i<5;i++){V+=C*(map.get(z+W[i])||0n);if(a[i])V+=B*BigInt(a[i])*(map.get(z-W[i])||0n)}
let direct=V-2n*B*N,vir=-2n*C*B*N;for(let [i,j,m]of [[0,4,2n],[1,3,2n],[2,2,1n]]){let f=W[i]+W[j];vir+=m*C*C*(map.get(z+f)||0n);if(a[i]&&a[j]-(i===j?1:0)>0)vir+=m*B*B*BigInt(a[i]*(a[j]-(i===j?1:0)))*(map.get(z-f)||0n)}
norm+=w*u*u;mixed+=w*direct*vir;
let h=[N,K,direct,vir,0n];for(let i=0;i<4;i++){acc[i][0]+=w*u*h[i];acc[i][1]+=w*h[i]*h[i];if(h[i])count[i]++}
}
return JSON.parse(JSON.stringify({norm,mixed,rows:acc.slice(0,4).map((x,i)=>({name:["Nrel","K","Ddirect","Dvir"][i],scale:scales[i],z:x[0],h:x[1],nonzero:count[i]})),full:st.length},(_,x)=>typeof x==="bigint"?String(x):x))
}