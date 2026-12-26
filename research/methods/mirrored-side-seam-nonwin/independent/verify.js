// Independent alternate exact geometry and arithmetic
function audit(){
const abs=x=>x<0n?-x:x,G=(x,y)=>y?G(y,x%y):abs(x);
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=G(a,b);return [a/g,b/g]};
const plus=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), prod=(a,b)=>q(a[0]*b[0],a[1]*b[1]), ratio=(a,b)=>q(a[0]*b[1],a[1]*b[0]), cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],parse=s=>q(...s.split('/'));
return [[8,4,'-16875532787/25000000000','-312745059651/500000000000'],[12,2,'-673614403/1000000000','-642182010487/1000000000000'],[16,2,'-16875532787/25000000000','-162614973977/250000000000']].map(([n,k,d,o])=>{
const L=n*k,gcount=k*k/2,m=n*(k===2?2:1)/2;
const id=(x,y)=>((y+L)%L)*L+(x+L)%L,edge=(x,y)=>x<y?x+':'+y:y+':'+x;
let all=new Set,internal=new Set,seams=new Set,sel=new Set,covered=new Set,mirror=new Map;
for(let ty=0;ty<k;++ty)for(let tx=0;tx<k;tx+=2){let x0=tx*n,y0=ty*n;for(let j=0;j<n;j++)for(let i=0;i<n;i++){let a=id(x0+i,y0+j),b=id(x0+2*n-1-i,y0+j);mirror.set(a,b);mirror.set(b,a)}
for(let j=0;j<n;j++){let pairs=[[id(x0+n-1,y0+j),id(x0+n,y0+j)]];if(k===2)pairs.push([id(x0,y0+j),id(x0+2*n-1,y0+j)]);for(let [a,b] of pairs){if(mirror.get(a)!==b)throw Error('mirror');let e=edge(a,b);seams.add(e);if(j%2===0){sel.add(e);for(let t of [a,b]){if(covered.has(t))throw Error('duplicate');covered.add(t)}}}}}
for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(let [dx,dy] of [[1,0],[0,1]]){let a=id(x,y),b=id(x+dx,y+dy),e=edge(a,b);all.add(e);if(Math.floor(x/n)===Math.floor(((x+dx)%L)/n)&&Math.floor(y/n)===Math.floor(((y+dy)%L)/n)){internal.add(e);if(covered.has(a)&&covered.has(b))throw Error('mixed commutator');}}
if(sel.size!==m*gcount||all.size!==2*L*L||seams.size!==2*m*gcount)throw Error('count');
let best=q(0),arg=0;
for(let a=1;a<=2000;a++){// use algebraically simplified gain: (6maD-18ma²)/(16D²+3ma²)
let A=BigInt(a),M=BigInt(m),D=12000n;let t=q(6n*M*A*D-18n*M*A*A,16n*D*D+3n*M*A*A);if(cmp(t,best)>0n){best=t;arg=a}}
let bound=plus(parse(d),ratio(best,q(2*n*n))),old=parse(o);
if(cmp(bound,old)>=0n)throw Error('unexpected win');
return {n,k,m,edges:all.size,seams:seams.size,selected:sel.size,epsilon:q(arg,12000).join('/'),delta:best.join('/'),lower:bound.join('/'),old:o,donor:d,strict:false,gap:Number(old[0])/Number(old[1])-Number(bound[0])/Number(bound[1])};
})}
return audit();