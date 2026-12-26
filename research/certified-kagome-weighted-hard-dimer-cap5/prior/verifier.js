function verify(A){
const fail=(msg)=>{throw Error(msg)},need=(x,msg)=>{if(!x)fail(msg)};
const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);need(b!==0n,'zero denominator');if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>{let r=F(1n);for(let i=0;i<n;i++)r=mul(r,a);return r},s=a=>a.join('/'),ceil=(a,d)=>{let v=a[0]*d,q=v/a[1];return v>0n&&v%a[1]?q+1n:q},lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const G=BigInt(A.G),E=BigInt(A.E),q=A.outs[0],coef=[146417n,110152n,97400n,81663n,89179n],D0=1000000n;
const pattern=[[10,0],[13,2],[13,3],[16,5],[16,6]],norm=edges=>edges.map(x=>x.slice().sort((a,b)=>a-b).join(',')).sort().join(';'),sort=edges=>edges.slice().sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
need(G>0n&&q.key===JSON.stringify(pattern),'prior pattern G');
let B=0n,Q=0n,D=0n;
for(let i=0;i<5;i++)for(let j=0;j<5;j++){const b=BigInt(q.Bm[i][j]),h=BigInt(q.Qm0[i][j])+BigInt(q.Qm1[i][j]);need(b===BigInt(q.Bm[j][i])&&h===BigInt(q.Qm0[j][i])+BigInt(q.Qm1[j][i]),'prior symmetric');B+=coef[i]*coef[j]*b;Q+=coef[i]*coef[j]*h;D-=coef[i]*b;}
need(B>0n&&D<0n,'reduced');const b=F(B,G*G*D0*D0),h=F(Q,B),d=F(D,G*G*D0),e=F(E,G);
const pop=m=>{let k=0;while(m){k+=m&1;m>>>=1;}return k};
function geometry(L){
  const N=3*L*L,n=L/2,ny=L/3,wrap=(x,L)=>(x%L+L)%L,id=(x,y,a)=>3*(wrap(x,L)*L+wrap(y,L))+a,loc=t=>{let v=Math.floor(t/3),x=Math.floor(v/L),y=v%L;return [Math.floor(x/2),Math.floor(y/3),3*((x%2)*3+y%3)+t%3]},set=new Set,deg=Array(N).fill(0),tiles=new Map,seams=new Map;
  let outer=0,closing=0,selected=0,internal=0;
  const put=(m,k,x)=>{if(!m.has(k))m.set(k,[]);m.get(k).push(x)};
  for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let [a,c,dx,dy]of [[0,1,0,0],[0,2,0,0],[1,2,0,0],[0,1,-1,0],[0,2,0,-1],[1,2,1,-1]]){
    const u=id(x,y,a),v=id(x+dx,y+dy,c),key=[u,v].sort((a,b)=>a-b).join(',');need(u!==v&&!set.has(key),'edge duplicate');set.add(key);deg[u]++;deg[v]++;
    let [i,j,k]=loc(u),[p,r,l]=loc(v);
    if(i===p&&j===r){internal++;put(tiles,[i,j].join(','),[k,l]);}
    else if(j===r){if(wrap(p-i,n)!==1){[i,p]=[p,i];[k,l]=[l,k]}need(wrap(p-i,n)===1,'not adjacent tiles');selected++;if(i===n-1)closing++;put(seams,[i,j].join(','),[k,l]);}
    else outer++;
  }
  need(set.size===2*N&&deg.every(x=>x===4),'physical degree');
  need(tiles.size===n*ny&&[...tiles.values()].every(x=>norm(x)===norm(A.g.tileEdges)),'tile shape');
  need(seams.size===n*ny&&[...seams.values()].every(x=>JSON.stringify(sort(x))===JSON.stringify(pattern)),'seam including wrap');
  need(internal===27*n*ny&&selected===5*n*ny&&closing===5*ny&&outer+selected+internal===2*N,'census');
  return {L,N,n,ny,internal,selected,closing,outer};
}
function census(n,cyclic,cap){
  let M=[];for(let m=0;m<1<<(cyclic?n:n-1);m++){if(m&(m<<1))continue;if(cyclic&&(m&1)&&(m&(1<<(n-1))))continue;let k=pop(m);if(k<=cap)M.push([m,k])}
  const C=Array(cap+1).fill(0),T=Array(cap+1).fill(0),ix=new Set(M.map(x=>x[0]));let pairChecks=0,near=0;
  for(let [m,k]of M){C[k]++;for(let j=0;j<(cyclic?n:n-1);j++)if(m&(1<<j)){need(ix.has(m^(1<<j)),'removal absent');T[k]++;}}
  for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
    const z=M[i][0]^M[j][0],deg=Array(n).fill(0),ed=pop(z);for(let e=0;e<n;e++)if(z&(1<<e)){deg[e]++;deg[(e+1)%n]++;}
    const ends=deg.map((d,i)=>d===1?i:-1).filter(i=>i>=0);need(ends.length>=2,'cycle overlap');const adj=ends.length===2&&(Math.abs(ends[0]-ends[1])===1||Math.abs(ends[0]-ends[1])===n-1);need(adj===(ed===1),'unsupported path closure');if(adj)near++;pairChecks++;
  }
  need(T.every((v,k)=>v===k*C[k])&&near===T.reduce((x,y)=>x+y,0),'transition census');
  return {C,T,dim:M.length,pairChecks,near};
}
function ray(g,cyclic,scale){
  const n=g.n,cap=n/3;need(Number.isInteger(cap)&&2*cap<n-1,'danger long path');
  const C=census(n,cyclic,cap),b1=mul(b,pow(scale,2)),d1=mul(d,scale);
  let Z=F(0),H=F(0);
  for(let k=0;k<=cap;k++){const w=mul(F(C.C[k]),pow(b1,k)),diag=add(mul(F(n-2*k),e),mul(F(k),h));Z=add(Z,w);H=add(H,mul(w,diag));if(k)H=add(H,mul(F(2*C.T[k]),mul(d1,pow(b1,k-1))));}
  need(Z[0]>0n,'norm');const U=div(H,mul(Z,F(72*n))),S=ceil(U,1000000000000n),R=ceil(mul(U,F(4*g.N)),1000000000000n);
  return {cyclic,scale:s(scale),census:C,norm:s(Z),rawStripEnergyNumerator:s(H),site:s(U),siteUpper:S.toString()+'/1000000000000',rawTotalUpper:R.toString()+'/1000000000000',decimal:Number(S)/1e12};
}
let results=[];
for(let L of [12,18,24]){const g=geometry(L),old=F(-411360184147n,1000000000000n),open=ray(g,false,F(1)),frozen=ray(g,true,F(1)),selected=ray(g,true,F(932,1000));need(lt(F(...frozen.site.split('/')),old)&&lt(F(...selected.site.split('/')),F(...frozen.site.split('/'))),'strict');results.push({g,prior:s(old),open,frozen,selected});}
let failures=[];for(let [n,cap] of [[3,1],[6,3]])try{census(n,true,cap);fail('bad control passed')}catch(err){need(err.message!=='bad control passed','bad control');failures.push({n,cap,rejected:err.message})}
return {reduced:{G:G.toString(),E:E.toString(),B:B.toString(),Q:Q.toString(),D:D.toString(),norm:s(b),dimerEnergy:s(h),cross:s(d),monomerEnergy:s(e)},results,failures};
}
if(typeof module!=='undefined')module.exports=verify;