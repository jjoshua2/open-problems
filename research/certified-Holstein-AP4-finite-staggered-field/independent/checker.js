function alt(qraw){let M=18,ts=[],map=new Map(),masks=[];for(let w=0;w<16;w++)if(w.toString(2).replace(/0/g,"").length===2)masks.push(w);let m=masks.map(w=>[1,-1,1,-1].reduce((a,x,i)=>a+((w>>i)&1)*x,0)),sg=(w,i)=>w.toString(2).length?((w&((1<<i)-1)).toString(2).replace(/0/g,"").length%2?-1:1):1,edges=[];for(let i=0;i<masks.length;i++)for(let j=i+1;j<masks.length;j++){let a=masks[i],b=masks[j],f=a&~b,t=b&~a;if(!f||!t||(f&(f-1))||(t&(t-1)))continue;let x=Math.log2(f),y=Math.log2(t);if((Math.abs(x-y)%2)!==1)continue;let c=-(Math.abs(x-y)===3?-1:1)*sg(a,x)*sg(a^f,y);edges.push([i,j,c])}
let F=[1n];for(let i=1;i<=19;i++)F.push(F.at(-1)*BigInt(i));for(let r=0;r<=19;r++)for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++)for(let c=0;c<=r-a-b;c++){let t=[a,b,c,r-a-b-c],i=ts.length;map.set(t.join(),i);ts.push({t,r,w:F[19]/t.reduce((p,x)=>p*F[x],1n)})}
let q=Array(ts.length*6).fill(0n);qraw.forEach((v,i)=>q[i]=BigInt(v));let v0=q.map((x,i)=>x*BigInt(m[i%6])),v1=q.map(()=>0n),Hq=q.map(()=>0n),H0=q.map(()=>0n),H1=q.map(()=>0n),K=0n,Z=0n,km=0;
function scatter(v,h){for(let j=0;j<ts.length;j++){let {t,r}=ts[j];if(r>M)continue;let b=j*6;for(let i=0;i<6;i++){let x=v[b+i];if(!x)continue;h[b+i]+=2n*BigInt(r)*x;for(let k=0;k<4;k++)if(masks[i]>>k&1){let n=t.slice();n[k]++;let y=map.get(n.join())*6+i;h[y]-=3n*BigInt(n[k])*x;if(t[k]){n[k]-=2;h[map.get(n.join())*6+i]-=3n*x}}}for(let [i,k,s]of edges){h[b+i]+=2n*BigInt(s)*v[b+k];h[b+k]+=2n*BigInt(s)*v[b+i]}}}
for(let j=0;j<ts.length;j++){let {t,r,w}=ts[j],b=j*6;if(r>M)continue;for(let i=0;i<6;i++){let x=q[b+i],rot=map.get([t[3],t[0],t[1],t[2]].join()),mask=((masks[i]<<1)&15)|(masks[i]>>3);if(x!==q[rot*6+masks.indexOf(mask)])km++;Z+=w*x*x}for(let [i,k,s]of edges){let a=b+i,c=b+k,d=BigInt(s*(m[k]-m[i]));v1[a]+=d*q[c];v1[c]-=d*q[a];K+=2n*w*q[a]*q[c]*BigInt(s)}}
scatter(q,Hq);scatter(v0,H0);scatter(v1,H1);
let vs=[q,v0,v1],hs=[Hq,H0,H1],mk=()=>Array.from({length:3},()=>[0n,0n,0n]),N=mk(),H=mk(),OV=mk(),MM=mk(),s=[0n,0n,0n],ext=[0,0,0],extC=0,hamEq=0,commEq=0,QH=0n,QH2=0n;
for(let i=0;i<q.length;i++){let w=ts[Math.floor(i/6)].w,mi=BigInt(m[i%6]);if(H0[i]-mi*Hq[i]!==2n*v1[i])throw Error("commutator");commEq++;QH+=w*q[i]*Hq[i];QH2+=w*Hq[i]*Hq[i];if(ts[Math.floor(i/6)].r===19){[Hq,H0,H1].forEach((v,j)=>{if(v[i])ext[j]++});if(H0[i]-mi*Hq[i])extC++}
for(let j=0;j<3;j++){s[j]+=w*q[i]*mi*vs[j][i];for(let k=0;k<3;k++){MM[j][k]+=w*mi*vs[j][i]*vs[k][i];N[j][k]+=w*vs[j][i]*vs[k][i];H[j][k]+=w*vs[j][i]*hs[k][i];OV[j][k]+=w*mi*mi*vs[j][i]*vs[k][i]}}}
let un=x=>{if(x%19n)throw Error("scale");return String(x/19n)};
return {m,edges,tuples:ts.filter(x=>x.r<=18).length,tuples19:ts.length,Z:un(Z),K:un(K),N:N.map(a=>a.map(un)),H:H.map(a=>a.map(un)),OV:OV.map(a=>a.map(un)),s:s.map(un),MM:MM.map(a=>a.map(un)),symmetryFailures:km,exterior:ext,extC,commEq,QH:un(QH),QH2:String(QH2),QH2Metric:'19!'}
}

function check(row){
const P=10n**42n,T=10n**12n,abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>r(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),div=(a,b)=>r(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fl=(a,S)=>a[0]>=0n?a[0]*S/a[1]:-((-a[0]*S+a[1]-1n)/a[1]),ce=(a,S)=>-fl(neg(a),S),root=n=>{let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a},sr=a=>{let n=root(fl(a,P*P));return[r(n,P),r(n*n*a[1]===a[0]*P*P?n:n+1n,P)]};
let N=row.N.map(a=>a.map(x=>r(x))),F=row.H.map((a,i)=>a.map((x,j)=>sub(r(x,2),r(row.MM[i][j],10)))),M=row.MM.map(a=>a.map(x=>r(x))),zero=r(0),one=r(1),L=r(-5825950300000n,T),U=r(-5825950135565n,T);
function bil(A,x,y){let z=zero;for(let i=0;i<3;i++)for(let j=0;j<3;j++)z=add(z,mul(A[i][j],mul(x[i],y[j])));return z}
let p=[one,zero,zero],out=[];
for(let [name,c,a,lower] of [["raw",zero,zero,0n],["ordinary",zero,r(3059,62500),-5836409388162n],["correlated",r(-8399,40000),r(48339,250000),-5849634027275n]]){
let d=[zero,one,c],v=[one,a,mul(a,c)],norm=bil(N,v,v),ray=div(bil(F,v,v),norm),u=r(ce(ray,T),T),drop=sub(L,u),pol=mul(r(10),drop),trialM=div(bil(M,v,v),norm),floor=r(lower,T),piv=[];
if(lower){for(let A of [N,F.map((x,i)=>x.map((y,j)=>sub(y,mul(floor,N[i][j]))))]){let d0=bil(A,d,d),cross=bil(A,p,d),d1=sub(bil(A,p,p),div(mul(cross,cross),d0));if(d0[0]<=0n||d1[0]<=0n)throw Error("PD");piv.push([d0,d1])}}
out.push({name,v,ray,u,drop,pol,trialM,floor,piv})}
let bestOrdinaryDrop=sub(U,out[1].floor),freePolU=div(r(1,5),sr(r(201,100))[0]),freeDropU=mul(r(2),sub(sr(r(201,100))[1],sr(r(2))[0])),ratio=div(out[2].pol,freePolU),dropRatio=div(out[2].drop,freeDropU),gain=div(sub(out[2].drop,bestOrdinaryDrop),bestOrdinaryDrop),result={out,bestOrdinaryDrop,freePolU,freeDropU,ratio,dropRatio,gain,lowerEnergy:sub(L,r(1,5))};return JSON.parse(JSON.stringify(result,(_,x)=>typeof x==="bigint"?String(x):x))
}
// alt(q) then check(row); q arrays inherited exact M18.
