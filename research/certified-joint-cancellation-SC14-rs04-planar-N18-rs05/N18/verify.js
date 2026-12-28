function planar(an){
let P=10n**24n,S=10n**30n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),r=(a,b=1n)=>b<0n?[-a,-b]:[a,b],cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],add=(a,b)=>r(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),div=(a,b)=>r(a[0]*b[1],a[1]*b[0]),ext=a=>[a.reduce((x,y)=>cmp(x,y)<0n?x:y),a.reduce((x,y)=>cmp(x,y)>0n?x:y)],ticks=a=>ext(a).map((x,i)=>String((i?ce:fl)(x[0]*S,x[1]))),root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m}return l},out=[];
let orb=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)orb.push([x,y]);let K=2*orb.reduce((s,[x,y])=>s+x*x+y*y,0),cnt={};for(let i=0;i<orb.length;i++)for(let j=0;j<i;j++){let d=(orb[i][0]-orb[j][0])**2+(orb[i][1]-orb[j][1])**2;cnt[d]=(cnt[d]||0)+2}
let hxL=0n,hxU=0n;
for(let [d,c]of Object.entries(cnt)){let z=root(BigInt(d)*P*P),zu=z*z===BigInt(d)*P*P?z:z+1n;hxL+=fl(BigInt(c)*BigInt(an.vl)*P,zu);hxU+=ce(BigInt(c)*BigInt(an.vu)*P,z)}
let hfL=fl(BigInt(K)*BigInt(an.kap[0])+5n*(BigInt(an.self[0])-hxU),25n),hfU=ce(BigInt(K)*BigInt(an.kap[1])+5n*(BigInt(an.self[1])-hxL),25n);
let th=[fl(BigInt(K)*BigInt(an.kap[0]),100n),ce(BigInt(K)*BigInt(an.kap[1]),100n)],fh=[fl(hfL,4n),ce(hfU,4n)],f1=72169n*P/10000n,f9=-8042544n*P/1000000n;
for(let U of [9114238202352n,9128678535902n]){let fL=2582766n*P/4000000n,fU=U*P/(4n*10n**12n),c=[[-1n,0n,-fL],[1n,0n,fU],[-1n,-4n,-5n*f1],[-2n,1n,-f9],[0n,-1n,-th[0]]],vs=[];
for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++){let[a,b,h]=c[i],[x,y,k]=c[j],d=a*y-b*x;if(!d)continue;let F=h*y-b*k,t=a*k-h*x;if(d<0n){F=-F;t=-t;d=-d}if(c.some(([a,b,h])=>a*F+b*t>h*d))continue;vs.push([r(F,d*P),r(t,d*P)])}
let Ts=[],Vs=[],As=[],Ds=[],Bs=[],Cs=[],Fs=[];
for(let [F,t] of vs){Fs.push(F);Ts.push(t);Vs.push(mul(sub(F,t),r(2n)));for(let h of th)for(let f of fh){let A=sub(t,r(h,P)),d=sub(r(f,P),F);if(A[0]<=0n||d[0]<=0n)throw Error("positivity");let B=add(A,d);As.push(A);Ds.push(d);Bs.push(B);Cs.push(div(A,B))}}
let [al,au]=ext(As),[dl,du]=ext(Ds),ind=[div(al,add(al,du)),div(au,add(au,dl))],gain=sub(ext(Cs)[0],ind[0]),phys=(a,k)=>ticks(a.map(x=>mul(x,k)));
out.push({U:String(U),vs:vs.map(v=>v.map(x=>x.map(String))),F:ticks(Fs),t:ticks(Ts),v:ticks(Vs),A:ticks(As),delta:ticks(Ds),B:ticks(Bs),ratio:ticks(Cs),ind:ticks(ind),gain:ticks([gain]),physical:{T:phys(Ts,r(4n)),V:phys(Vs,r(2n)),A:phys(As,r(4n)),delta:phys(Ds,r(4n)),B:phys(Bs,r(4n))}})}
return {K,cnt,hx:[hxL,hxU].map(String),hf:[hfL,hfU].map(String),th:th.map(String),fh:fh.map(String),out}
}