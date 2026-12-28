function states(P){
 const K=8n*10n**11n,G=172336879396n,D=2n*K*K,sh=D*6117n/1000n,L=30,z=p=>p.map((x,i)=>BigInt(x-(i===0?16:0))),rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]),zero=()=>Array(L).fill(0n);
 function next(A){let M=new Map;function add(p,c,u,v){let k=p.join();if(!M.has(k))M.set(k,{p,c:0n,u:zero(),v:0n});let o=M.get(k);o.c+=c;o.v+=v;for(let i=0;i<L;i++)o.u[i]+=u[i]}
 for(let x of A){if(x.v)throw Error("higher");let h=z(x.p),E=G*G*BigInt(x.p.reduce((s,v)=>s+v*v,0)-32*x.p[0])+sh,c=E*x.c,u=x.u.map(y=>E*y+K*K*y);for(let i=0;i<L;i++){c+=K*K*G*h[i]*x.u[i];u[i]+=G*h[i]*x.c}let v=0n;if(x.u.some(Boolean)){let i=h.findIndex(Boolean),r=x.u[i]/h[i];if(x.u.some((v,j)=>v!==r*h[j]))throw Error('alignment');v=G*r}add(x.p,c,u,v);for(let d of [-1,1])add(rot(x.p,d),-D*x.c,rot(x.u,d).map(t=>-D*t),0n)}
 return [...M.values()].filter(x=>x.c||x.v||x.u.some(Boolean))}
 let S0=P.p.map((p,i)=>({p,c:BigInt(P.q[i]),u:zero(),v:0n})),S1=next(S0),S2=next(S1);return{S:[S0,S1,S2],D,G,K,sh}}
function moment(st,idx,ref){
const {K,G,D,sh}=st,K2=K*K,K4=K2*K2,L=30,z=p=>p.map((x,i)=>x-(i===0?16n:0n)),sp=v=>v.flatMap((x,i)=>x?[[i,x]]:[]),dot=(a,b)=>{let t=0n;for(let [i,v]of a)t+=v*b[i];return t},rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]);
function prep(a,d=0){let p=rot(a.p,d).map(BigInt),h=rot(z(a.p.map(BigInt)),d),u=rot(a.u,d),zz=z(p),pp=sp(p),hh=sp(h),uu=sp(u),zs=sp(zz);return{p,h,u,z:zz,pp,hh,uu,zs,c:a.c,v:a.v,norm:dot(pp,p),hp:dot(hh,p),up:dot(uu,p),E:G*G*(dot(pp,p)-32n*p[0])+sh}}
function pair(a,b,ham){let ab=dot(a.pp,b.p),d=Number(a.norm+b.norm-2n*ab),fa=G*(dot(a.hh,b.p)-a.hp),fb=G*(dot(b.hh,a.p)-b.hp),A=a.c+G*(dot(a.uu,b.p)-a.up)+a.v*fa*fa,B=b.c+G*(dot(b.uu,a.p)-b.up)+b.v*fb*fb,ca=2n*a.v*fa,cb=2n*b.v*fb,hh=dot(a.hh,b.h),au=dot(a.hh,b.u),bu=dot(b.hh,a.u),gg=dot(a.uu,b.u)+ca*au+cb*bu+ca*cb*hh,vv=a.v*b.v*hh*hh,W=A*B+K2*gg+2n*K4*vv;if(!ham)return[d,W];
 // ACTUAL ket DR polynomial differentiated at f_b; then overlap via 0/1/2 contractions.
 let zBf=G*(dot(b.zs,a.p)-dot(b.zs,b.p)),t=b.E+G*zBf,
 zB1=dot(b.zs,b.u)+cb*dot(b.zs,b.h),
 fB1=G*(dot(b.uu,a.p)-b.up)+cb*fb,
 C0=t*B+K2*(G*zB1+fB1),
 Az=dot(b.zs,a.u)+ca*dot(b.zs,a.h),Ah=bu+ca*hh,haZ=dot(b.zs,a.h),haB1=au+cb*hh,
 C1=(t+K2)*gg+G*Az*B+2n*K2*b.v*Ah*(G*dot(b.zs,b.h)+fb),
 C2=a.v*(2n*b.v*(t+2n*K2)*hh*hh+2n*G*haZ*haB1),
 V=A*C0+K2*C1+K4*C2;return[d,W,V]}
let [i,j,ham]=idx,A=st.S[i].map(x=>prep(x)),B=st.S[j].map(x=>prep(x)),Bp=ham?st.S[j].map(x=>prep(x,1)):[],Bm=ham?st.S[j].map(x=>prep(x,-1)):[],sg=new Map,hg=new Map,add=(M,d,x)=>M.set(d,(M.get(d)||0n)+x),pairs=0;
for(let x=0;x<A.length;x++)for(let y=0;y<(i===j?x+1:B.length);y++){let w=i===j&&x!==y?2n:1n,[d,s,h]=pair(A[x],B[y],ham);add(sg,d,w*s);if(ham){add(hg,d,w*h);for(let v of [Bp[y],Bm[y]]){let [d,s]=pair(A[x],v,false);add(hg,d,-w*D*s)}}pairs++}
let pack=M=>[...M].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)]),out={index:idx,shape:[A.length,B.length],pairs,sg:pack(sg),hg:pack(hg)};if(JSON.stringify(out)!==JSON.stringify(ref))throw Error("group mismatch "+JSON.stringify(idx));return out}

function ctl(P,st,rows){let cv={S:st.S.map(x=>x.map(a=>({p:a.p,c:BigInt(a.c),u:a.u.map(BigInt),v:BigInt(a.v)}))),D:BigInt(st.D),G:BigInt(st.G),K:BigInt(st.K),sh:BigInt(st.shift)},out=rows.map(r=>moment(cv,r.index,r));let pool=new Map,key=x=>x.join(),old=P.base.p,base=P.arms[0],keys=new Set(base.p.map(key));for(let p of old)for(let i=0;i<30;i++)if(p[i])for(let j=-4;j<=4;j++){let k=(j+30)%30;if(i===k)continue;let v=p.slice();v[i]--;v[k]++;if(!keys.has(key(v)))pool.set(key(v),v)}let score=[],r=1.72336879396/8,g=1.72336879396;function ker(a,b){let dist=d=>a.reduce((s,x,i)=>s+(x-b[(i+d+30)%30])**2,0),s=Math.exp(-r*r*dist(0)/2),h=(.5*r*r*a.reduce((v,x,i)=>v+x*b[i],0)-g*r*(a[0]+b[0]))*s-Math.exp(-r*r*dist(1)/2)-Math.exp(-r*r*dist(-1)/2);return[s,h]}for(let [k,p]of pool){let v=0;for(let i=0;i<base.p.length;i++){let [s,h]=ker(p,base.p[i]);v+=base.q[i]/1e12*(h-st.E*s)/Math.sqrt(st.N)}score.push([k,Math.abs(v)])}score.sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));if(pool.size!==st.pool||score.slice(0,2).some(x=>!st.selected.some(y=>y.key===x[0])))throw Error("pool");return {out,pool:pool.size,selected:score.slice(0,3)}}
