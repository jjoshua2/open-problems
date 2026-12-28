const fs=require('fs');const args=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));const inputs=args.slice(0,4),[expectedMoments,expectedCert,expectedFsum]=args.slice(4);const run=(inputs,expectedMoments,expectedCert,expectedFsum)=>{
const F=10n**15n,T=10n**12n, fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cl=(a,b)=>-fl(-a,b);
function sqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}function su(a,b){let x=sqrt(a/b);return x*x*b===a?x:x+1n}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const W=[], map=new Map;let retained=[],rmap=new Map,fac=[1n],size=16;for(let i=1;i<=15;i++)fac.push(fac[i-1]*BigInt(i));
// Full Cartesian grid filtered by total, independent ordering and packed base16.
for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++)for(let d=0;d<16;d++)for(let e=0;e<16;e++){let v=[a,b,c,d,e],n=a+b+c+d+e;if(n>15)continue;let key=a+16*b+256*c+4096*d+65536*e,p=(a+2*b+3*c+4*d+5*e)%6,r={v,n,p,key,id:W.length};W.push(r);map.set(key,r.id);if(n<=14){rmap.set(key,retained.length);retained.push(r)}}
let E=[];for(let r of W)if(r.n<15)for(let j=0;j<5;j++)E.push([r.id,map.get(r.key+16**j),r.v[j]+1]);
const moms=[],cert=[],fsum=[],checks=[];
for(let g of ['1','1.41421356237']){
let [a,b='']=g.split('.'),u=BigInt(a+b)**2n,v=6n*10n**BigInt(2*b.length),gg=gcd(u,v);u/=gg;v/=gg;
const w=W.map(r=>u**BigInt(r.n)*v**BigInt(15-r.n)*(fac[15]/r.v.reduce((s,x)=>s*fac[x],1n)));
let Q=[0,1].map(m=>{let q=inputs.find(x=>x.g===g&&x.m===m).q;if(q.length!==retained.length||q.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error('q');return W.map(r=>r.n<=14?BigInt(q[rmap.get(r.key)]):0n)});
let hc=[],N=[],H=[],K=[],leaks=[],cross=0n,S=0n;
let diag=[2,1,-1,-2,-1,1];
for(let m=0;m<2;m++){
let q=Q[m],h=W.map(r=>(v*BigInt(r.n-diag[(r.p+m)%6])-u)*q[r.id]),ind=0n;
for(let [i,j,k]of E){if(w[i]*u!==w[j]*v*BigInt(k))throw Error('metric');h[i]-=u*q[j];h[j]-=v*BigInt(k)*q[i];ind-=2n*w[i]*u*q[i]*q[j]}
let n=0n,s=0n,k=0n,l=0;for(let r of W){let i=r.id;n+=w[i]*q[i]**2n;s+=w[i]*q[i]*h[i];k+=w[i]*h[i]**2n;ind+=w[i]*q[i]**2n*(v*BigInt(r.n-diag[(r.p+m)%6])-u);if(r.n===15&&h[i])l++;}
if(s!==ind||l!==3876)throw Error('edge');N.push(n);H.push(s);K.push(k);leaks.push(l);hc.push(h)}
for(let r of W){let i=r.id;cross+=w[i]*Q[0][i]*Q[1][i];S+=w[i]*Q[0][i]**2n*BigInt(diag[r.p]-diag[(r.p+1)%6])}
moms.push({g,C:[String(u),String(v)],N:N.map(String),H:H.map(String),K:K.map(String),cross:String(cross),leaks,nrows:W.length,edges:E.length,retained:retained.length});
let weak=g==='1',L0=weak?-2471477664240n:-3000756231017n,U0=weak?-2471477664238n:-3000756231014n,L1=weak?-1923000000000n:-2665000000000n,U1=weak?-1922708330968n:-2663779065636n,B0=L0+T,B1=weak?-1900000000000n:-2600000000000n;
let ctl=[],en=[],err=[];
for(let m=0;m<2;m++){let d=N[m]*K[m]-H[m]**2n,dist=(m?B1:B0)*v*N[m]-T*H[m],l=m?L1:L0,uu=m?U1:U0,b=m?B1:B0;if(d<0n||dist<=0n)throw Error('pole');let e=su(2n*d*T*T*F*F,dist*dist),ec=su(2n*(uu-l)*F*F,b-uu);ctl.push({delta:String(d),dist:String(dist),err:String(e),energyControl:String(ec)});err.push(e);en.push([String(fl(H[m]*T,v*N[m])),String(cl(H[m]*T,v*N[m]))])}
let rt=sqrt(N[0]*N[1]*F*F),a0=fl(cross*F*F,rt+1n)-err[0]-err[1],a1=cl(cross*F*F,rt)+err[0]+err[1];a0=a0<0n?0n:a0;a1=a1>F?F:a1;let pL=fl(a0*a0,F),pU=cl(a1*a1,F),gL=L1-U0,gU=U1-L0,g2=B1-U0,chi0=fl(pL*T,gU),chi1=cl(pU*T,gL)+cl((F-pL)*T,g2),oldChi=cl(F*T,gL);
cert.push({g,ctl,E:en,amp:[String(a0),String(a1)],fraction:[String(pL),String(pU)],gap:[String(gL),String(gU)],nextSameMomentum:String(g2),chi:[String(chi0),String(chi1)],oldChi:String(oldChi)});
let lo=fl(S*F,N[0])-4n*err[0],hi=cl(S*F,N[0])+4n*err[0],rest=cl(hi*T-pL*gL,T),base=fl(F*F,hi),split=chi0+fl((F-pU)**2n,rest);
fsum.push({g,N:String(N[0]),S:String(S),moment:[String(lo),String(hi)],chiFsumLower:String(base),chiSplitJensenLower:String(split)});
// Improved optional correlated-tail upper: p is same scalar in both terms; increasing in p.
let sharpUpper=cl((pU*g2+(F-pU)*gL)*T,gL*g2);
checks.push({g,sharpUpper:String(sharpUpper),ratioVsOld:String(fl(split*F,oldChi)),qCount:Q[0].filter(x=>x!==0n).length});
}
if(JSON.stringify(moms)!==JSON.stringify(expectedMoments)||JSON.stringify({F:String(F),T:String(T),rows:cert})!==JSON.stringify(expectedCert)||JSON.stringify(fsum)!==JSON.stringify(expectedFsum))throw Error('exact replay mismatch');
let proposals=[];let n=retained.length,up=new Int32Array(5*n).fill(-1),dn=new Int32Array(5*n).fill(-1),occ=new Uint8Array(5*n);for(let i=0;i<n;i++){let r=retained[i];for(let j=0;j<5;j++){up[5*i+j]=rmap.get(r.key+16**j)??-1;dn[5*i+j]=r.v[j]?rmap.get(r.key-16**j):-1;occ[5*i+j]=r.v[j]}}
for(let g of ['1','1.41421356237'])for(let m of [0,1]){let d=retained.map(r=>r.n-[2,1,-1,-2,-1,1][(r.p+m)%6]),C=Number(g)**2/6,x=new Float64Array(n).fill(1),y=new Float64Array(n);for(let it=0;it<1000;it++){let max=0;for(let i=0;i<n;i++){let z=(24-d[i])*x[i];for(let j=0;j<5;j++){let k=5*i+j;if(up[k]>=0)z+=C*x[up[k]];if(dn[k]>=0)z+=occ[k]*x[dn[k]]}y[i]=z;max=Math.max(max,z)}for(let i=0;i<n;i++)y[i]/=max;[x,y]=[y,x]}let expected=inputs.find(r=>r.g===g&&r.m===m).q,miss=0,delta=0;for(let i=0;i<n;i++){let q=Math.max(1,Math.round(x[i]*1e14));if(q!==expected[i])miss++;delta=Math.max(delta,Math.abs(q-expected[i]))}proposals.push({g,m,miss,delta})}
return {proposals,counts:{W:W.length,retained:retained.length,E:E.length,metric:4*E.length},moms,cert,fsum,checks};
};const amended=(inputs,expectedMoments,expectedCert,expectedFsum)=>{
const F=10n**15n,T=10n**12n, fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cl=(a,b)=>-fl(-a,b);
function sqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}function su(a,b){let x=sqrt(a/b);return x*x*b===a?x:x+1n}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const W=[], map=new Map;let retained=[],rmap=new Map,fac=[1n],size=16;for(let i=1;i<=15;i++)fac.push(fac[i-1]*BigInt(i));
// Full Cartesian grid filtered by total, independent ordering and packed base16.
for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++)for(let d=0;d<16;d++)for(let e=0;e<16;e++){let v=[a,b,c,d,e],n=a+b+c+d+e;if(n>15)continue;let key=a+16*b+256*c+4096*d+65536*e,p=(a+2*b+3*c+4*d+5*e)%6,r={v,n,p,key,id:W.length};W.push(r);map.set(key,r.id);if(n<=14){rmap.set(key,retained.length);retained.push(r)}}
let E=[];for(let r of W)if(r.n<15)for(let j=0;j<5;j++)E.push([r.id,map.get(r.key+16**j),r.v[j]+1]);
const moms=[],cert=[],fsum=[],checks=[];
for(let g of ['1','1.41421356237']){
let [a,b='']=g.split('.'),u=BigInt(a+b)**2n,v=6n*10n**BigInt(2*b.length),gg=gcd(u,v);u/=gg;v/=gg;
const w=W.map(r=>u**BigInt(r.n)*v**BigInt(15-r.n)*(fac[15]/r.v.reduce((s,x)=>s*fac[x],1n)));
let Q=[0,1].map(m=>{let q=inputs.find(x=>x.g===g&&x.m===m).q;if(q.length!==retained.length||q.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error('q');return W.map(r=>r.n<=14?BigInt(q[rmap.get(r.key)]):0n)});
let hc=[],N=[],H=[],K=[],leaks=[],cross=0n,S=0n;
let diag=[2,1,-1,-2,-1,1];
for(let m=0;m<2;m++){
let q=Q[m],h=W.map(r=>(v*BigInt(r.n-diag[(r.p+m)%6])-u)*q[r.id]),ind=0n;
for(let [i,j,k]of E){if(w[i]*u!==w[j]*v*BigInt(k))throw Error('metric');h[i]-=u*q[j];h[j]-=v*BigInt(k)*q[i];ind-=2n*w[i]*u*q[i]*q[j]}
let n=0n,s=0n,k=0n,l=0;for(let r of W){let i=r.id;n+=w[i]*q[i]**2n;s+=w[i]*q[i]*h[i];k+=w[i]*h[i]**2n;ind+=w[i]*q[i]**2n*(v*BigInt(r.n-diag[(r.p+m)%6])-u);if(r.n===15&&h[i])l++;}
if(s!==ind||l!==3876)throw Error('edge');N.push(n);H.push(s);K.push(k);leaks.push(l);hc.push(h)}
for(let r of W){let i=r.id;cross+=w[i]*Q[0][i]*Q[1][i];S+=w[i]*Q[0][i]**2n*BigInt(diag[r.p]-diag[(r.p+1)%6])}
moms.push({g,C:[String(u),String(v)],N:N.map(String),H:H.map(String),K:K.map(String),cross:String(cross),leaks,nrows:W.length,edges:E.length,retained:retained.length});
let weak=g==='1',L0=weak?-2471477664240n:-3000756231017n,U0=weak?-2471477664238n:-3000756231014n,L1=weak?-1923000000000n:-2665000000000n,U1=weak?-1922708330968n:-2663779065636n,B0=L0+T,B1=weak?-1630000000000n:-2600000000000n;
let ctl=[],en=[],err=[];
for(let m=0;m<2;m++){let d=N[m]*K[m]-H[m]**2n,dist=(m?B1:B0)*v*N[m]-T*H[m],l=m?L1:L0,uu=m?U1:U0,b=m?B1:B0;if(d<0n||dist<=0n)throw Error('pole');let e=su(2n*d*T*T*F*F,dist*dist),ec=su(2n*(uu-l)*F*F,b-uu);ctl.push({delta:String(d),dist:String(dist),err:String(e),energyControl:String(ec)});err.push(e);en.push([String(fl(H[m]*T,v*N[m])),String(cl(H[m]*T,v*N[m]))])}
let rt=sqrt(N[0]*N[1]*F*F),a0=fl(cross*F*F,rt+1n)-err[0]-err[1],a1=cl(cross*F*F,rt)+err[0]+err[1];a0=a0<0n?0n:a0;a1=a1>F?F:a1;let pL=fl(a0*a0,F),pU=cl(a1*a1,F),gL=L1-U0,gU=U1-L0,g2=B1-U0,chi0=fl(pL*T,gU),chi1=cl(pU*T,gL)+cl((F-pL)*T,g2),oldChi=cl(F*T,gL);
cert.push({g,ctl,E:en,amp:[String(a0),String(a1)],fraction:[String(pL),String(pU)],gap:[String(gL),String(gU)],nextSameMomentum:String(g2),chi:[String(chi0),String(chi1)],oldChi:String(oldChi)});
let lo=fl(S*F,N[0])-4n*err[0],hi=cl(S*F,N[0])+4n*err[0],rest=cl(hi*T-pL*gL,T),base=fl(F*F,hi),split=chi0+fl((F-pU)**2n,rest);
fsum.push({g,N:String(N[0]),S:String(S),moment:[String(lo),String(hi)],chiFsumLower:String(base),chiSplitJensenLower:String(split)});
// Improved optional correlated-tail upper: p is same scalar in both terms; increasing in p.
let sharpUpper=cl((pU*g2+(F-pU)*gL)*T,gL*g2);
checks.push({g,sharpUpper:String(sharpUpper),ratioVsOld:String(fl(split*F,oldChi)),qCount:Q[0].filter(x=>x!==0n).length});
}
if(JSON.stringify(moms)!==JSON.stringify(expectedMoments))throw Error('exact replay mismatch');
return {counts:{W:W.length,retained:retained.length,E:E.length},moms,cert,fsum,checks};};console.log(JSON.stringify({original:run(inputs,expectedMoments,expectedCert,expectedFsum),amended:amended(inputs,expectedMoments,expectedCert,expectedFsum)},null,2));
