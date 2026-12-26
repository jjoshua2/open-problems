const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

function negativeRows(src,registry){
const cc=(x,m)=>{if(!x)throw Error(m)},dec=x=>{let m=x.match(/^(-?)(\d+)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/);cc(m,"decimal");let n=BigInt(m[1]+m[2]+(m[3]||"")),e=Number(m[4]||0)-(m[3]||"").length;return e<0?q(n,10n**BigInt(-e)):q(n*10n**BigInt(e))},Zmap={H:1,C:6,F:9,Cl:17},out=[];
for(let r of src){let p=r.params,Z=p.geometry.reduce((s,x)=>s+Zmap[x.el],0),R=r.rawCoords.map(v=>v.map(dec)),count=p.geometry.length,dist=[];cc(r.match&&r.pin===r.live&&p.basis==="none"&&p.charge===-1&&p.N_up===p.N_dn&&p.N_up+p.N_dn===Z+1,"source");
for(let i=0;i<count;i++)for(let j=i+1;j<count;j++)dist.push(sum(R[i].map((v,k)=>pow(S(v,R[j][k]),2))));let ds=dist.reduce(min);cc(cmp(ds,q(1,4))>0n,"disjoint 1/4 balls");
let up=p.N_up,dn=p.N_dn-1,left=up,alloc=[];for(let a of p.geometry){let z=Zmap[a.el],u=Math.min(z,left);left-=u;alloc.push([u,z-u])}cc(left===0&&alloc.reduce((s,a)=>s+a[1],0)===dn,"spin");
let nuc=[0,1,2].map(i=>sum(R.map((r,j)=>M(r[i],q(Zmap[p.geometry[j].el]))))),elec=[0,1,2].map(i=>sum(R.map((r,j)=>M(r[i],q(alloc[j][0]+alloc[j][1])))));
cc(nuc.every((v,i)=>cmp(v,elec[i])===0n),"dipole cancel");
function fill(N){let val=q(0),n=1;while(N){let k=Math.min(N,n*n);val=A(val,q(k,n*n));N-=k;n++}return val}
let united=M(q(-Z*Z,2),A(fill(up),fill(dn))),old=registry.find(x=>x[0]===r.id);cc(old&&cmp(united,P(old[2]))<0n,"primitive weaker");out.push({id:r.id,sha:r.pin,Z,neutralSpecies:[up,dn],minNuclearDistance2:str(ds),ballRadius:"1/4",allocation:alloc,nuclearDipole:nuc.map(str),electronDipole:elec.map(str),unitedElectronOnlyLower:str(united),anionLower:old[2],delta:0,exactStaticPotentialOutsideBalls:"0",staticExteriorAddition:"strict positive kinetic only"});}
return out;}

// Call negativeRows(source records, parsed lower-registry CSV rows).
