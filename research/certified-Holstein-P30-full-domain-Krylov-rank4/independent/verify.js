function alt3(st){
 const {K,G,D,sh}=st,L=30,rot=(x,d)=>x.map((_,i)=>x[(i+d+L)%L]),z=p=>p.map((x,i)=>BigInt(x-(i===0?16:0))),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),map=new Map;
 function term(p,c,vs){if(!c)return;let k=p.join();if(!map.has(k))map.set(k,{p,terms:[]});map.get(k).terms.push([c,vs])}
 for(let a of st.S[2]){let h=z(a.p),E=G*G*(dot(a.p.map(BigInt),a.p.map(BigInt))-32n*BigInt(a.p[0]))+sh,terms=[[a.c,[]],[1n,[a.u]],[a.v,[h,h]]].filter(([c,vs])=>c&&vs.every(u=>u.some(Boolean)));
 for(let [c,vs] of terms){term(a.p,c*(E+BigInt(vs.length)*K*K),vs);term(a.p,G*c,[h,...vs]);for(let j=0;j<vs.length;j++)term(a.p,K*K*G*c*dot(h,vs[j]),vs.filter((_,i)=>i!==j));for(let d of [-1,1])term(rot(a.p,d),-D*c,vs.map(u=>rot(u,d)))}
 }
 // consolidate constants and linear factors; normalize repeated cubic/quadratic terms only via exact sum
 return [...map.values()].map(a=>{let c=0n,u=Array(L).fill(0n),quad=[],v=0n,h=z(a.p);for(let [q,vs]of a.terms){if(vs.length===0)c+=q;else if(vs.length===1)for(let j=0;j<L;j++)u[j]+=q*vs[0][j];else if(vs.length===2)quad.push([q,...vs]);else{if(vs.some(x=>x.join()!==h.join()))throw Error('cube');v+=q}}
 return {p:a.p,c,u,quad,v,h}}).filter(a=>a.c||a.u.some(Boolean)||a.quad.length||a.v)}
function altMom(st,idx,range){
const {K,G,D,sh}=st,K2=K*K,K4=K2*K2,K6=K4*K2,L=30,sp=a=>a.flatMap((x,i)=>x?[[i,x]]:[]),dot=(a,b)=>{let t=0n;for(let [i,x]of a)t+=x*b[i];return t},rot=(a,d)=>a.map((_,i)=>a[(i+d+L)%L]);
function prep(a,ds=0){let p=rot(a.p,ds).map(BigInt),z=p.map((x,i)=>x-(i===0?16n:0n)),h=rot(a.h??a.p.map((x,i)=>BigInt(x-(i===0?16:0))),ds),u=rot(a.u,ds),vectors=[],m=new Map;function put(v){let key=v.join();if(m.has(key))return m.get(key);let i=vectors.length;m.set(key,i);vectors.push({v,sp:sp(v)});return i}let pi=put(p),zi=put(z),hi=put(h),ui=put(u),quad=[],cube=0n;if(a.quad){for(let [c,u,v]of a.quad)if(c)quad.push([c,put(rot(u,ds)),put(rot(v,ds))]);cube=a.v}else if(a.v)quad.push([a.v,hi,hi]);let self=vectors.map(v=>dot(v.sp,p));return {vectors,pi,zi,hi,ui,quad,c:a.c,v:cube,self,norm:self[pi],p,uEmpty:!u.some(Boolean)}}
let [i,j,ham]=idx,A=st.S[i].map(x=>prep(x)),B=st.S[j].map(x=>prep(x)),Bp=ham?st.S[j].map(x=>prep(x,1)):[],Bm=ham?st.S[j].map(x=>prep(x,-1)):[],sg=new Map,hg=new Map,add=(M,d,x)=>M.set(d,(M.get(d)||0n)+x),pairs=0;
function pair(a,b,H){let cm=Array(a.vectors.length*b.vectors.length),nb=b.vectors.length,cross=(i,j)=>{let k=i*nb+j,x=cm[k];if(x===undefined){x=dot(a.vectors[i].sp,b.vectors[j].v);cm[k]=x}return x},ab=cross(a.pi,b.pi),d0=Number(a.norm+b.norm-2n*ab);
function jet(x,isA){let f=x.self.map((s,i)=>G*((isA?cross(i,b.pi):cross(a.pi,i))-s)),value=x.c,grad=[],hess=[];if(!x.uEmpty){value+=f[x.ui];grad.push([1n,x.ui])}for(let [c,i,j]of x.quad){value+=c*f[i]*f[j];grad.push([c*f[j],i],[c*f[i],j]);hess.push([c,i,j])}if(x.v){let v=f[x.hi];value+=x.v*v*v*v;grad.push([3n*x.v*v*v,x.hi]);hess.push([3n*x.v*v,x.hi,x.hi])}return{value,grad:grad.filter(x=>x[0]),hess:hess.filter(x=>x[0]),f}}
let aa=jet(a,true),bb=jet(b,false),gg=0n,h2=0n;for(let [c,i]of aa.grad)for(let [d,j]of bb.grad)gg+=c*d*cross(i,j);for(let [c,i,j]of aa.hess)for(let [d,k,l]of bb.hess)h2+=c*d*(cross(i,k)*cross(j,l)+cross(i,l)*cross(j,k));let hh=cross(a.hi,b.hi),h3=a.v*b.v*hh**3n,W=aa.value*bb.value+K2*gg+K4*h2+6n*K6*h3;if(!H)return[d0,W];
// direct differentiate ket DR = (E+G z.w)P + K² (Gz+w).grad P.
let E=G*G*(b.norm-32n*b.p[0])+sh,t=E+G*bb.f[b.zi],direction=i=>G*dot(b.vectors[b.zi].sp,b.vectors[i].v)+bb.f[i];
let j0=t*bb.value;for(let [c,i]of bb.grad)j0+=K2*c*direction(i);
let az=0n;for(let [c,i]of aa.grad)az+=c*cross(i,b.zi);
let j1=(t+K2)*gg+G*az*bb.value;
for(let [c,i,j]of bb.hess)for(let [d,k]of aa.grad)j1+=K2*c*d*(cross(k,i)*direction(j)+cross(k,j)*direction(i));
let j2=(t+2n*K2)*h2;
for(let [c,i,j]of aa.hess){for(let [d,k]of bb.grad)j2+=G*c*d*(cross(i,b.zi)*cross(j,k)+cross(j,b.zi)*cross(i,k));if(b.v)j2+=6n*K2*c*b.v*cross(i,b.hi)*cross(j,b.hi)*direction(b.hi)}
let j3=6n*(t+3n*K2)*h3;if(a.v)for(let [c,i,j]of bb.hess)j3+=6n*G*a.v*c*cross(a.hi,b.zi)*cross(a.hi,i)*cross(a.hi,j);
return[d0,W,aa.value*j0+K2*j1+K4*j2+K6*j3]}
for(let x=range?.[0]??0;x<(range?.[1]??A.length);x++)for(let y=0;y<(i===j?x+1:B.length);y++){let mult=i===j&&x!==y?2n:1n,[d,s,h]=pair(A[x],B[y],ham);add(sg,d,mult*s);if(ham){add(hg,d,mult*h);for(let v of [Bp[y],Bm[y]]){let[d,s]=pair(A[x],v,false);add(hg,d,-D*mult*s)}}pairs++}
return{index:idx,shape:[A.length,B.length],pairs,sg:[...sg].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)]),hg:[...hg].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)])}}
