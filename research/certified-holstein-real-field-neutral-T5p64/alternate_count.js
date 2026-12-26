// Exact integer rooted multiset and weighted walk kernels. Node.js.
'use strict';
const dirs=[ [1,0],[-1,0],[0,1],[0,-1] ];
const max=14,side=40,root=20*side+20,delta=[side,-side,1,-1],edges=new Uint8Array(side*side*4),taken=new Uint8Array(edges.length),vert=new Uint8Array(side*side),word=new Int16Array(max+1),stack=new Int16Array(max+1),tkeys=new Int16Array(max),fact=[1];
for(let i=1;i<=max;i++) {fact.push(fact[i-1]*i);if(!Number.isSafeInteger(fact[i]))throw Error('unsafe factorial');}
const low={};
for(let m of [2,4,6,8,10,12,14]){
 let counts=new Map(),degreeCounts=new Map(),num=0,accepted=0;
 // Canonical Euler traversal: choose least available directed edge, pop
 // completed vertices, reverse output. Accept only the unique tour.
 function canonical(){let sp=0,nt=0,pos=m,ok=true;stack[0]=root;
  while(sp>=0){let v=stack[sp],d=0;for(d=3;d>=0;d--){let k=v*4+d;if(taken[k]<edges[k])break;}
   if(d===-1){if(word[pos--]!==v){ok=false;break;}sp--;}
   else{let k=v*4+d;taken[k]++;tkeys[nt++]=k;stack[++sp]=v+delta[d];}}
  for(let i=0;i<nt;i++)taken[tkeys[i]]--;return ok&&pos===-1;}
 function go(v,k,den,n){let x=Math.floor(v/side)-20,y=v%side-20;if(Math.abs(x)+Math.abs(y)>m-k)return;
  if(k===m){if(v!==root)throw Error('not return');num++;if(!canonical())return;accepted++;
   if(!Number.isSafeInteger(den)||fact[m]%den!==0)throw Error('unsafe denominator');let w=fact[m]/den;
   if(!Number.isSafeInteger(w)||w*den!==fact[m])throw Error('unsafe weight');
   counts.set(n,(counts.get(n)||0n)+BigInt(w));let used=0;for(let d=0;d<4;d++)if(vert[root+delta[d]])used++;if(used<1||used>4)throw Error('root neighbor');let key=n+','+used;degreeCounts.set(key,(degreeCounts.get(key)||0n)+BigInt(w));return;}
  for(let d=0;d<4;d++){let ki=v*4+d,w=v+delta[d],c=++edges[ki],cv=vert[w]++;word[k+1]=w;go(w,k+1,den*c,n+(cv===0?1:0));vert[w]--;edges[ki]--;}}
 word[0]=root;vert[root]=1;go(root,0,1,1);vert[root]=0;
 // square plane closed-return count binom(m,m/2)^2
 let choose=fact[m]/fact[m/2]**2;if(num!==choose**2)throw Error('return census');
 low[m]={count:accepted,walks:num,den:String(fact[m]),byN:Array.from(counts.entries()).sort((a,b)=>a[0]-b[0]).map(([n,x])=>[n,String(x)]),byNK:Array.from(degreeCounts.entries()).sort((a,b)=>a[0].localeCompare(b[0])).map(([nk,x])=>[nk,String(x)])};
 console.error('rooted',m,num,accepted);
}


const kernels={}; 
for(const l of [2,4,6,8,10,12]){
 const side=32,o=16*32+16,ds=[32,-32,1,-1],E=new Uint8Array(side*side*4),V=new Uint8Array(side*side),vertices=new Int16Array(l+1),dirs=new Uint8Array(l),seen=new Uint8Array(side*side),rev=new Int8Array(side*side),touch=new Int16Array(l);
 const maps=[new Map(),new Map(),new Map()];let accepted=0,n=1;V[o]=1;vertices[0]=o;
 function leaf(v,den){
  let nt=0,ok=true;
  // Inspect complete departure subsequences backwards. The first reversed departure
  // is the unrestricted original last. Remaining departures must be nonincreasing.
  for(let j=l-1;j>=0;j--){let x=vertices[j],d=dirs[j];if(!seen[x]){touch[nt++]=x;seen[x]=1;rev[x]=-1;}else if(seen[x]===1){seen[x]=2;rev[x]=d;}else {if(d>rev[x]){ok=false;break;}rev[x]=d;}}
  for(let k=0;k<nt;k++)seen[touch[k]]=0;
  if(!ok)return;
  accepted++;
  function sorted(x){let z=-1;for(let j=0;j<l;j++)if(vertices[j]===x){let d=dirs[j];if(d<z)return false;z=d;}return true;}
  let key=(Math.floor(v/side)-16)+','+(v%side-16)+','+(n-1),w=fact[l]/den;
  if(!Number.isSafeInteger(w)||w*den!==fact[l])throw Error('weight');
  function add(i){maps[i].set(key,(maps[i].get(key)||0)+w);}
  add(0);if(!V[o+ds[0]]&&sorted(o))add(1);if(!V[v+ds[0]]&&sorted(v))add(2);
 }
 function go(v,j,den){if(j===l){leaf(v,den);return;}for(let d=0;d<4;d++){let e=v*4+d,u=v+ds[d],c=++E[e];if(!V[u]++)n++;vertices[j+1]=u;dirs[j]=d;go(u,j+1,c*den);if(!--V[u])n--;E[e]--;}}
 go(o,0,1); kernels[l]={den:fact[l],accepted,all:[...maps[0]],first:[...maps[1]],last:[...maps[2]],weight:maps.map(m=>[...m.values()].reduce((a,b)=>a+b,0))};console.error('alternate complete words',l,accepted,kernels[l].weight);
}
const source=JSON.parse(require('fs').readFileSync(0,'utf8'));
function eq(x,y){return JSON.stringify(x)===JSON.stringify(y)}
for(const [m,z]of Object.entries(low)){let s=source.low[m];for(let k of ['count','walks','den','byN','byNK'])if(!eq(z[k],s[k]))throw Error('low '+m+' '+k);}
for(const [l,z]of Object.entries(kernels)){let s=source.kernels[l];for(let k of ['den','accepted','weight'])if(!eq(z[k],s[k]))throw Error('kernel '+l+' '+k);for(let k of ['all','first','last']){let a=z[k].sort((a,b)=>a[0].localeCompare(b[0])),b=s[k].sort((a,b)=>a[0].localeCompare(b[0]));if(!eq(a,b))throw Error('kernel '+l+' '+k);}}
console.log('All seven low histograms and all six complete-word kernel histograms exact');
