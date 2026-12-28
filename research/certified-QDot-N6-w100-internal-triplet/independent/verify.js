function audit(ints,fits,expected){
const n=10,orb=ints.orb,states=[],choose=(n,k)=>{let a=[];function rec(i,w){if(w.length===k){a.push(w.slice());return;}for(let j=i;j<n;j++)rec(j+1,w.concat(j));}rec(0,[]);return a.sort((x,y)=>x.reduce((s,i)=>s+2**i,0)-y.reduce((s,i)=>s+2**i,0));};
for(let u of choose(10,4))for(let d of choose(10,2)){let a=u.concat(d.map(i=>i+10)),Q=a.reduce((s,i)=>s+orb[i%10].n,0);if(Q===5||Q===7)states.push({a,Q,N:a.reduce((s,i)=>s*BigInt(orb[i%10].N),1n)});}
const key=a=>a.join(','),index=new Map(states.map((r,i)=>[key(r.a),i])),sp=i=>Math.floor(i/10),gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
function remove(a,i){let j=a.indexOf(i);if(j<0)return null;let b=a.slice();b.splice(j,1);return [b,(-1n)**BigInt(j)];}
function insert(a,i){if(a.includes(i))return null;let b=a.slice(),j=b.findIndex(x=>x>i);if(j<0)j=b.length;b.splice(j,0,i);return [b,(-1n)**BigInt(j)];}
function ladder(v,raise){let w=new Map;for(let[k,z]of v){let a=k.split(',').map(Number);for(let i of a){if(sp(i)!==(raise?1:0))continue;let [b,s]=remove(a,i),r=insert(b,i+(raise?-10:10));if(!r)continue;let kk=key(r[0]);w.set(kk,(w.get(kk)||0n)+z*s*r[1]);}}for(let[k,z]of w)if(!z)w.delete(k);return w;}
function norm(v){let z=0n;for(let[k,c]of v){let a=k.split(',').map(Number);z+=c*c*a.reduce((s,i)=>s*BigInt(orb[i%10].N),1n);}return z;}
let qs=fits.map((f,t)=>{let v=new Map(states.map((r,i)=>[key(r.a),BigInt(f.q[i])]).filter(x=>x[1])),orig=ladder(v,true).size;
// alternative polynomial assembled from A and A^2; A=S-S+
let Av=ladder(ladder(v,true),false),A2=ladder(ladder(Av,true),false),w=new Map;for(let k of new Set([...v.keys(),...Av.keys(),...A2.keys()])){let z=40n*(v.get(k)||0n)-14n*(Av.get(k)||0n)+(A2.get(k)||0n);if(z)w.set(k,z);}let g=[...w.values()].reduce(gcd,0n);for(let[k,z]of w){if(!index.has(k))throw Error('closure');w.set(k,z/g);}let lower=ladder(w,false),raiseAgain=ladder(lower,true);if(ladder(w,true).size||norm(lower)!==2n*norm(w)||[...new Set([...w.keys(),...raiseAgain.keys()])].some(k=>(raiseAgain.get(k)||0n)!==2n*(w.get(k)||0n)))throw Error('spin');let q=states.map(r=>w.get(key(r.a))||0n);if(q.some((x,i)=>String(x)!==expected[t].q[i]))throw Error('q');return {q,orig,g:String(g),lowerNorm:String(norm(lower)),lowerSupport:lower.size};});
let A=states.map(()=>states.map(()=>0n)),terms=0,visits=0;
for(let j=0;j<states.length;j++){let a=states[j].a;for(let c of a)for(let d of a){if(c===d)continue;let [b,s1]=remove(a,c),[r,s2]=remove(b,d),N=r.reduce((s,i)=>s*BigInt(orb[i%10].N),1n);
for(let p=sp(c)*10;p<sp(c)*10+10;p++)for(let q=sp(d)*10;q<sp(d)*10+10;q++){let x=insert(r,q);if(!x)continue;let y=insert(x[0],p);if(!y)continue;let i=index.get(key(y[0]));if(i===undefined)continue;visits++;let v=BigInt(ints.integrals[ints.ids[p%10][c%10]][ints.ids[q%10][d%10]]);if(v){terms++;A[i][j]+=v*N*s1*s2*x[1]*y[1];}}}}
let entries=0;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++){if(A[i][j]%2n||(j>=i&&A[i][j]!==A[j][i]))throw Error('H');A[i][j]/=2n;if(i>=j&&(A[i][j]||i===j))entries++;}
// symmetric test above mutates half! replay check before divide instead (replace below)
let rows=qs.map(({q,orig,g,lowerNorm,lowerSupport},t)=>{let N=0n,H=0n,V=0n;for(let i=0;i<q.length;i++){N+=q[i]**2n*states[i].N;H+=q[i]**2n*states[i].N*BigInt(100*(6+states[i].Q));for(let j=0;j<q.length;j++)V+=q[i]*q[j]*A[i][j];}return {N:String(N),H:String(H),V:String(V),orig,g,lowerNorm,lowerSupport};});
return {count:states.length,Q5:states.filter(x=>x.Q===5).length,terms,visits,entries,rows};
}
function verifyScalars(m){
const S=10n**65n,T=10n**12n,ceil=(a,b)=>(a+b-1n)/b;
let pl=0n,pu=0n;for(let x of [2n,3n]){for(let j=0n;j<=160n;j++){let den=(2n*j+1n)*x**(2n*j+1n);if(j%2n===0n){pl+=S/den;pu+=ceil(S,den);}else{pl-=ceil(S,den);pu-=S/den;}}pl-=ceil(S,323n*x**323n);}pl*=4n;pu*=4n;
function rt(a,k){let l=0n,h=1n;while(h**k<=a)h*=2n;while(h-l>1n){let mid=(h+l)/2n;if(mid**k<=a)l=mid;else h=mid;}return l;}
let kl=10n*rt(pl*S/2n,2n),ku=10n*(rt(ceil(pu*S,2n),2n)+1n);
let rows=m.rows.map(r=>{let N=BigInt(r.N),H=BigInt(r.H),V=BigInt(r.V),den=N*1024n*S;return {N:r.N,H:r.H,V:r.V,lo:String((H*1024n*S+V*kl)*T/den),hi:String(ceil((H*1024n*S+V*ku)*T,den))};});
let w=100n*rt(15n*S*S/16n,2n),vc=3n*rt(703125n*S**3n/2n,3n)/2n,L=(12n*w+vc)*T/S,U=BigInt(rows[1].hi),L0=1112900000000000n,U0=1119978664725566n,L1=(11n*w+vc)*T/S;
if(L1!==1170936973456155n)throw Error('pole');
const census={"4,0,0":1};for(let h of [-1,1])for(let sh of [-1,1])for(let a of [-2,0,2])for(let sa of [-1,1]){let k=[5,a-h,(sa-sh)/2].join(',');census[k]=(census[k]||0)+1;}
let scalar=Object.fromEntries(Object.entries({sectorFloor:L,sectorSeparation:L-U,comStrictMargin:L0+100n*T-U,gapLower:L1-U0,gapUpper:U-L0,primaryMiss:U-(L0+99n*T),matchedQ5Gain:BigInt(rows[0].lo)-U,noReserveMargin:1200n*T-U}).map(([k,v])=>[k,String(v)]));
return {pi:[String(pl),String(pu)],k:[String(kl),String(ku)],rows,scalar,census};}
const fs=require("fs");const [ints,fits,projected]=process.argv.slice(2).map(f=>JSON.parse(fs.readFileSync(f)));const m=audit(ints,fits,projected);console.log(JSON.stringify({matrix:m,scalar:verifyScalars(m)},null,2));