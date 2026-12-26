function trial(e,q,coeff){
 const rd=(a,b)=>{if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||b<=0)throw Error('div');let s=a<0?-1:1;let t=Math.abs(a),k=Math.floor(t/b),r=t-k*b;if(r<0||r>=b||!Number.isSafeInteger(r))throw Error('remainder');return s*(k+(2*r>=b?1:0))};
 const memo=new WeakMap;const maxabs=v=>{if(memo.has(v))return memo.get(v);let m=0;for(let i=0;i<v.length;i++){let x=v[i];if(!Number.isSafeInteger(x))throw Error('integer');m=Math.max(m,Math.abs(x))}memo.set(v,m);return m};
 const rescale=v=>{let m=maxabs(v);if(!m)throw Error('zero');if(m*1e6>2**53-1)throw Error('rescale bound');return v.map(x=>rd(x*1e6,m))};
 let p=e.Z(),v=q.v.map(BigInt);for(let i=0;i<q.states.length;i++)for(let j=0;j<q.states.length;j++){let a=v[i]*v[j],s=a<0n?-1n:1n;if(a<0n)a=-a;p[e.sectorIndex(q.states[i],q.states[j])]=Number(s*((a+500000000000n)/1000000000000n))}
 let w=p.map(x=>coeff[0]*x);for(let i=0;i<6;i++){let a=e.apply(p,'seam',i);for(let j=0;j<w.length;j++)w[j]-=coeff[i+1]*a[j]}
 w=w.map(x=>rd(x,coeff[0]));w=rescale(w);let S=e.apply(w,'seam'),H0=e.apply(w,'internal'),H=e.apply(w,'full');
 for(let i=0;i<H.length;i++)if(H[i]!==S[i]+H0[i])throw Error('decomposition');
 function dot(a,b){let m=maxabs(a)*maxabs(b);if(m===0)return 0n;if(m>2**52)throw Error('dot product');let chunk=Math.max(1,Math.floor((2**52-1)/m)),s=0n,x=0,k=0;for(let i=0;i<a.length;i++){x+=a[i]*b[i];if(++k===chunk){if(!Number.isSafeInteger(x))throw Error('dot sum');s+=BigInt(x);x=0;k=0}}if(!Number.isSafeInteger(x))throw Error('last dot');return s+BigInt(x)}
 const norm=dot(w,w),energy=dot(w,H),U=Number(energy)/Number(norm)/8;
 const rratio=(a,b)=>{let s=a<0n?-1n:1n;if(a<0n)a=-a;return Number(s*((2n*a+b)/(2n*b)))};let ss=rratio(dot(w,S),norm),hh=rratio(dot(w,H0),norm),ff=rratio(energy,norm);
 let s=rescale(S.map((x,i)=>x-ss*w[i])),h=rescale(H0.map((x,i)=>x-hh*w[i]));
 let f=rescale(H.map((x,i)=>x-ff*w[i]));
 let s2=rescale(e.apply(s,'seam').map((x,i)=>x-ss*s[i])),f2=rescale(e.apply(f,'full').map((x,i)=>x-ff*f[i])),f3=rescale(e.apply(f2,'full').map((x,i)=>x-ff*f2[i]));
 let vec=[w,s,h,s2,f2,f3],labels=['first','seam2','internal','seam3','fullKrylov2','fullKrylov3'],hs=vec.map(v=>e.apply(v,'full')),G=[],M=[];
 for(let i=0;i<vec.length;i++){let gr=[],hr=[];for(let j=0;j<vec.length;j++){gr.push(dot(vec[i],vec[j]));hr.push(dot(vec[i],hs[j]));}G.push(gr);M.push(hr)}
 if(!G.every((r,i)=>r.every((x,j)=>x===G[j][i]))||!M.every((r,i)=>r.every((x,j)=>x===M[j][i])))throw Error('Hamiltonian symmetry');
 return {G:G.map(r=>r.map(String)),H:M.map(r=>r.map(String)),labels,U,shifts:{seam:ss,internal:hh,full:ff},norm:String(norm),num:String(energy),max:vec.map(maxabs),nonzero:vec.map(v=>{let n=0;for(let x of v)if(x)n++;return n})};}
module.exports=trial;
