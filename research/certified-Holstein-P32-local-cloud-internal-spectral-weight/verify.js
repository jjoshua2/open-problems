function spectral(sp,qs){
 const N=sp.N,G=sp.G,row=sp.row,b=23n,last=b**BigInt(N-1),whole=b*last,left=x=>x/b+x%b*last,right=x=>(x*b)%whole+x/last,all=[0n],seen=new Set(all),levels=[1];let front=[0n];
 for(let i=1;i<=G+1;i++){let next=[];for(let x of front)for(let y of [left(x),right(x),x+1n,...(x%b?[x-1n]:[])])if(!seen.has(y)){seen.add(y);next.push(y)}all.push(...next);front=next;levels.push(all.length)}
 if(levels[G]!==qs.length||JSON.stringify(levels.slice(0,-1))!==JSON.stringify(row.levels)||levels[G+1]-levels[G]!==row.leakN)throw Error("BFS");
 let F=[1n];for(let i=1;i<=G+1;i++)F.push(F.at(-1)*BigInt(i));let sc=BigInt(sp.scale),gs=sp.g.split('.'),g=BigInt(gs.join(''))*sc/10n**BigInt((gs[1]||'').length),map=new Map(all.map((x,i)=>[x,i])),w=[],A=[],C=[],nn=[],q=all.map((_,i)=>BigInt(qs[i]??0));for(let x of all){let y=x,f=1n,n=0,a=true;for(let i=0;i<N;i++){let c=Number(y%b);y/=b;f*=F[c];n+=c;if(c&&i!==0&&i!==1&&i!==N-1)a=false}w.push(F[G+1]/f);A.push(a&&n>0?1:0);C.push(n>0?1:0);nn.push(n)}
 let H=q.map((u,i)=>u*sc*BigInt(nn[i])),HA=q.map(()=>0n),HC=q.map(()=>0n),m1=[0n,0n],Z=0n,PA=0n,PC=0n,counts=[0,0],split=[[0n,0n],[0n,0n]];
 for(let i=0;i<qs.length;i++){let x=all[i],u=q[i],z=w[i]*u*u;Z+=z;PA+=BigInt(A[i])*z;PC+=BigInt(C[i])*z;let adj=[[left(x),-sc,0],[right(x),-sc,0],[x+1n,-g*(x%b+1n),1]];if(x%b)adj.push([x-1n,-g,1]);for(let [y,c,t]of adj){let j=map.get(y);if(j===undefined)throw Error("exterior");H[j]+=c*u;for(let [k,S]of [A,C].entries()){let d=S[i]-S[j];if(d){if(k===0)HA[j]+=c*u*BigInt(d);else HC[j]+=c*u*BigInt(d);let z=-c*u*q[j]*w[j];m1[k]+=z;split[k][t]+=z;counts[k]++;}}}}
 let dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i]*w[i],0n),hm=dot(q,H),hm2=dot(H,H),leak=H.slice(qs.length).reduce((z,x,i)=>z+x*x*w[qs.length+i],0n);
 if(Z!==BigInt(row.Z)||hm!==BigInt(row.H)||hm2!==BigInt(row.R)||leak!==BigInt(row.leak))throw Error("full moments");
 if(m1.some(x=>x%2n)||split.some(r=>r.some(x=>x%2n)))throw Error("half");
 let m2=[dot(HA,HA),dot(HC,HC)],V=Z*hm2-hm*hm,R=10n**12n,dist=BigInt(sp.pole)*sc*Z-hm*R,S=10n**30n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=x=>{if(!x)return 0n;let z=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let t=(z+x/z)/2n;if(t>=z)return z;z=t}},ru=(a,b)=>{let z=sqrt(a/b);return z*z*b===a?z:z+1n},delta=ru(V*R*R*S*S,dist*dist),p0=[PA,PC];
 function rowCalc(k){let p=[fl(p0[k]*S,Z)-delta,ce(p0[k]*S,Z)+delta],prod=x=>fl(x*(S-x),S),a=prod(p[0]),b=prod(p[1]),W=[a<b?a:b, p[0]<=S/2n&&p[1]>=S/2n?S/4n:ce((a>b?p[0]:p[1])*(S-(a>b?p[0]:p[1])),S)];
 // m1 observable = −half cross H, norm ≤(2+g)/2, range≤2+g; m2 positive norm≤(2+g)^2.
 let cap=(k===0?2n*sc:0n)+g,m1err=ce(cap*delta,sc),m2err=ce(cap*cap*delta,sc*sc),M1=[fl(m1[k]*S,2n*sc*Z)-m1err,ce(m1[k]*S,2n*sc*Z)+m1err],M2=[fl(m2[k]*S,sc*sc*Z)-m2err,ce(m2[k]*S,sc*sc*Z)+m2err];if(W[0]<=0n||M1[0]<=0n)throw Error("moment");
 let mean=[fl(M1[0]*S,W[1]),ce(M1[1]*S,W[0])],sec=[fl(M2[0]*S,W[1]),ce(M2[1]*S,W[0])],variance=sec[1]-fl(mean[0]*mean[0],S),cut=4n*S,Gap=(BigInt(sp.pole)-BigInt(row.U))*S/R,mark= S-ce(mean[1],4n),gapmark= S-ce((mean[1]-Gap)*S,cut-Gap),second=S-ce(sec[1],16n),cant=mean[1]<cut?fl((cut-mean[1])**2n*S,(cut-mean[1])**2n+variance*S):0n,best=[mark,gapmark,second,cant,0n].reduce((a,b)=>a>b?a:b),gain=mark>0n?fl((best-mark)*1000000n,mark):0n,chi=[fl(2n*W[0]*W[0],M1[1]),ce(2n*W[1]*S,Gap)];
 return {label:k===0?"A":"C",p,W,M1,M2,mean,sec,variance,Gap,mark,gapmark,second,cant,best,gain,chi,split:split[k]};
 }
 return JSON.parse(JSON.stringify({tag:sp.tag,N,G,levels,Z,H:hm,H2:hm2,leak,delta,counts,m1,m2,out:[rowCalc(0),rowCalc(1)]},(_,v)=>typeof v==="bigint"?String(v):v))
}
const fs=require("fs"),[sp,w,s]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")));console.log(JSON.stringify(sp.filter(x=>x.N===32).map(x=>spectral(x,x.group===0?w:s)),null,2));
