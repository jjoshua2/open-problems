function altCover(cx,cut,cap,table){
 const S=1e6,C=32000,R=128000,cy=38400;
 const assert=(ok,m)=>{if(!ok)throw Error(m)},floor=(a,b)=>{assert(Number.isSafeInteger(a)&&Number.isSafeInteger(b)&&b>0,'division domain');const v=Math.floor(a/b);assert(v*b<=a&&(v+1)*b>a,'floor product');return v},ceil=(a,b)=>-floor(-a,b);
 const rt=x=>{assert(Number.isSafeInteger(x)&&x>=0,'root domain');let t=Math.floor(Math.sqrt(x));if(t*t>x)t--;if((t+1)**2<=x)t++;assert(t*t<=x&&(t+1)**2>x,'root bracket');return t},ru=x=>rt(x)+(rt(x)**2!==x?1:0);
 let nuc=[[-cx,-cy,0],[-cx,cy,0],[cx,-cy,0],[cx,cy,0]],dist=(a,b)=>a.reduce((z,v,i)=>z+(v-b[i])**2,0),dd=nuc.map(a=>nuc.map(b=>dist(a,b)));
 // Independent range query: precomputed sparse range table over all dyadic intervals.
 const ranges={};
 for(let name of ['W','D']){
  let lev=[table[name]];for(let m=1;m<=10;m++){let z=1<<(m-1);lev.push(lev[m-1].slice(0,1025-2*z).map((a,i)=>[Math.min(a[0],lev[m-1][i+z][0]),Math.max(a[1],lev[m-1][i+z][1])]))}
  ranges[name]=lev;
 }
 function range(a,b,key){
  if(a>=R)return [0,0];
  const i=floor(a*1024,R),j=Math.min(1023,floor(b*1024,R)),m=31-Math.clz32(j-i+1),u=ranges[key][m][i],v=ranges[key][m][j+1-(1<<m)];
  return [Math.min(b>=R?0:Infinity,u[0],v[0]),Math.max(b>=R?0:-Infinity,u[1],v[1])];
 }
 function dir(x,p,isUpper){
  let a=x*x+p;if(a===0)return isUpper?S:-S;
  const l=rt(a),h=ru(a);
  if(isUpper){if(x<0)return ceil(x*S,h);return l?Math.min(S,ceil(x*S,l)):S;}
  if(x>=0)return floor(x*S,h);return l?Math.max(-S,floor(x*S,l)):-S;
 }
 function evalQ(lo,hi){
  let W=[],D=0,r=[],V=[];
  for(let P of nuc){
   let a=lo.map((x,i)=>x-P[i]),b=hi.map((x,i)=>x-P[i]),mn=a.map((x,i)=>x>0?x*x:b[i]<0?b[i]*b[i]:0),mx=a.map((x,i)=>Math.max(x*x,b[i]*b[i])),d0=mn.reduce((p,q)=>p+q,0),d1=mx.reduce((p,q)=>p+q,0),r0=rt(d0),r1=rt(d1)+1;
   r.push({d0,d1,r0,r1});const w=range(r0,r1,'W').map(x=>Math.max(x,0));W.push(w);D+=range(r0,r1,'D')[1];
   V.push(a.map((x,k)=>{const y=b[k],L=dir(x,x<0?d0-mn[k]:d1-mx[k],false),U=dir(y,y>0?d0-mn[k]:d1-mx[k],true),p=[L*w[0],L*w[1],U*w[0],U*w[1]];return [floor(Math.min(...p),S),ceil(Math.max(...p),S)];}));
  }
  let sumSquares=W.reduce((z,x)=>z+x[1]**2,0);
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   const n=r[i].d1+r[j].d1-dd[i][j],den=n>=0?2*r[i].r0*r[j].r0:2*r[i].r1*r[j].r1;
   let co=S;if(den){const a=BigInt(n)*BigInt(S),b=BigInt(den);co=Math.max(-S,Math.min(S,Number(a<0n?a/b:(a+b-1n)/b)));}
   const p=co>=0?ceil(W[i][1]*W[j][1],S):floor(W[i][0]*W[j][0],S);
   sumSquares+=2*p*co;
  }
  const vmax=ids=>rt(Array.from({length:3},(_,k)=>{let L=0,U=0;for(let i of ids){L+=V[i][k][0];U+=V[i][k][1]}return Math.max(L*L,U*U)}).reduce((a,b)=>a+b,0))+1;
  const m=W.reduce((best,w,i)=>w[1]>W[best][1]?i:best,0),tri=W.reduce((z,w)=>z+w[1],0);
  // Ties in the largest W can change omitted-component estimate; use identical nucleus index ordering for tie.
  return D+ceil(Math.min(Math.max(0,sumSquares),vmax([0,1,2,3])**2,(vmax([0,1,2,3].filter(i=>i!==m))+W[m][1])**2,tri*tri),2*S);
 }
 // Breadth-first independent coverage and grouping
 const nx=ceil(cx+R,8000),ny=ceil(cy+R,8000),nz=16,level=[[]],out=new Map,counts=Array(9).fill(0);let maxQ=0,fail=0,terminal=0,split=0;
 for(let i=0;i<nx;i++)for(let j=0;j<ny;j++)for(let k=0;k<nz;k++)level[0].push([8000*i,8000*j,8000*k]);
 for(let d=0;d<level.length;d++){const side=8000/(1<<d);assert(Number.isSafeInteger(side),'dyadic side');for(let l of level[d]){counts[d]++;let h=l.map(x=>x+side),Q=evalQ(l,h);
   if(Q>cut&&(Q>cap||d<3)&&d<6){split++;if(!level[d+1])level[d+1]=[];for(let dx of [0,side/2])for(let dy of [0,side/2])for(let dz of [0,side/2])level[d+1].push([l[0]+dx,l[1]+dy,l[2]+dz]);continue;}
   terminal++;maxQ=Math.max(maxQ,Q);if(Q<=cut)continue;if(d===6&&Q>cap)fail++;
   let key=l.map(x=>floor(x,16000)).join(','),g=out.get(key);if(!g)out.set(key,{l:l.slice(),h,Q});else{g.l=g.l.map((x,i)=>Math.min(x,l[i]));g.h=g.h.map((x,i)=>Math.max(x,h[i]));g.Q=Math.max(g.Q,Q);}
 }}
 return {counts,maxQ,fail,terminal,split,nRoots:nx*ny*nz,groups:[...out.values()]};
}